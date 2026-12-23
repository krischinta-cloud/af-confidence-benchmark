#!/usr/bin/env python3
"""
Held-out validation of the pose-convergence criterion.

Point it at the folder holding the AlphaFold Server result zips (your
Downloads).  It unpacks them, scores every B2_ job, applies the thresholds
frozen on the original 28-pair benchmark WITHOUT refitting them, and reports
how each metric does out of sample.

  python3 run_holdout.py --zips ~/Downloads
  python3 run_holdout.py --zips ~/Downloads --work ./holdout --out holdout

Needs bench_score.py, metrics.py and frozen_thresholds.json in the same
folder as this script.  numpy, pandas and biopython must be installed:

  python3 -m pip install numpy pandas biopython

Writes:
  <out>_jobs.csv      every job with every metric
  <out>_summary.csv   each metric's out-of-sample precision and recall
and prints the summary.

The thresholds are read from frozen_thresholds.json and never refitted here.
That is the point of the exercise: they were fixed on 28 pairs before these
jobs were scored.  If you change them, say so in the write-up.
"""
import argparse, glob, json, os, sys, zipfile
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import bench_score                      # pose convergence + ipSAE
import metrics                          # ipTM, pDockQ, pDockQ2, iPAE, ...

# Pairs that are NOT held out: 7DDM appears in both the original benchmark
# and in part 1, so it was seen when the thresholds were chosen.
CONTAMINATED = {"7DDM"}

# Only these jobs are the held-out benchmark. The archives also hold every
# other job in the account, including single-chain ones that have no
# interface at all, so the set is narrowed by name before anything is scored.
PREFIX = "B2_"


def job_name(folder):
    """The job's name from its request file, or None."""
    jr = glob.glob(os.path.join(folder, "*_job_request.json"))
    if not jr:
        return None
    try:
        j = json.load(open(jr[0]))
        return (j[0] if isinstance(j, list) else j).get("name")
    except Exception:
        return None


def benchmark_folders(work):
    """Folders whose job name starts with PREFIX, one per job name."""
    hits, seen = [], set()
    for req in sorted(glob.glob(os.path.join(work, "**", "*_job_request.json"),
                                recursive=True)):
        folder = os.path.dirname(req)
        name = job_name(folder)
        if not name or not name.startswith(PREFIX) or name in seen:
            continue
        seen.add(name)
        hits.append(folder)
    return hits


def unpack(zip_dir, work):
    os.makedirs(work, exist_ok=True)
    already = len(glob.glob(os.path.join(work, "*", "*_job_request.json")))
    zips = sorted(glob.glob(os.path.join(os.path.expanduser(zip_dir), "folds_*.zip")))
    if not zips:
        if already:
            print(f"no folds_*.zip in {zip_dir}; using the "
                  f"{already} job folder(s) already in {work}")
            return work
        sys.exit(f"no folds_*.zip found in {zip_dir}, and {work} is empty")
    print(f"unpacking {len(zips)} archive(s) into {work}")
    for z in zips:
        try:
            with zipfile.ZipFile(z) as zf:
                zf.extractall(work)
        except zipfile.BadZipFile:
            print(f"  skipped (not a zip): {os.path.basename(z)}")
    n = len(glob.glob(os.path.join(work, "*", "*_job_request.json")))
    print(f"  {n} job folder(s) on disk")
    return work


def score_pose_and_ipsae(folders):
    rows = []
    for folder in folders:
        try:
            r = bench_score.score_folder(folder)
        except Exception as e:
            print(f"  skipped {os.path.basename(folder)}: {type(e).__name__}: {e}")
            continue
        if r:
            r.pop("_core", None)
            rows.append(r)
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--zips", default="~/Downloads", help="folder holding folds_*.zip")
    ap.add_argument("--work", default="./holdout_jobs", help="where to unpack them")
    ap.add_argument("--out", default="holdout", help="prefix for the output csv files")
    ap.add_argument("--keep-contaminated", action="store_true",
                    help="keep 7DDM, which was seen during threshold fitting")
    a = ap.parse_args()

    frozen = json.load(open(os.path.join(HERE, "frozen_thresholds.json")))

    work = unpack(a.zips, a.work)

    folders = benchmark_folders(work)
    print(f"{len(folders)} {PREFIX} job(s) to score "
          f"(the archives also hold other jobs, which are ignored)")
    if not folders:
        sys.exit(f"no {PREFIX} jobs found - are these the right archives?")

    print("scoring pose convergence and ipSAE ...")
    pose = score_pose_and_ipsae(folders)
    print(f"  {len(pose)} jobs")

    print("scoring the competing metrics ...")
    comp = pd.DataFrame(metrics.score_tree(work, folders=folders))
    print(f"  {len(comp)} jobs")

    df = pose.merge(comp.drop(columns=[c for c in ("n_models",) if c in comp]),
                    on="job", how="inner", suffixes=("", "_m"))
    df = df.rename(columns={"ipsae_mean": "ipsae", "pose_rmsd_mean": "pose"}).copy()
    if df.empty:
        sys.exit("pose and metric scoring produced no overlapping jobs")

    df["pdb"] = df.job.str.split("_").str[1]
    df["kind"] = df.job.str.split("_").str[2]

    # keep only pairs with both halves present
    both = df.groupby("pdb")["kind"].agg(set)
    complete = {p for p, s in both.items() if s == {"real", "decoy"}}
    incomplete = sorted(set(both.index) - complete)
    if incomplete:
        print(f"  dropping {len(incomplete)} incomplete pair(s): {' '.join(incomplete)}")
    df = df[df.pdb.isin(complete)]

    if not a.keep_contaminated:
        drop = sorted(set(df.pdb) & CONTAMINATED)
        if drop:
            print(f"  excluding {' '.join(drop)} (seen while thresholds were fitted)")
            df = df[~df.pdb.isin(CONTAMINATED)]

    df.to_csv(f"{a.out}_jobs.csv", index=False)
    y = (df.kind == "real").values.astype(int)
    n_pairs = df.pdb.nunique()
    print(f"\nheld-out set: {len(df)} jobs, {n_pairs} pairs\n")

    out = []
    for name, spec in frozen.items():
        if name.startswith("_"):
            continue
        if name == "GATE":
            if not {"ipsae", "pose"} <= set(df.columns):
                continue
            pred = (df.ipsae >= spec["ipsae_min"]) & (df.pose <= spec["pose_max"])
            label, rule = "ipSAE + pose gate", spec["rule"]
        else:
            if name not in df.columns:
                continue
            v = pd.to_numeric(df[name], errors="coerce")
            pred = v >= spec["threshold"] if spec["higher_is_better"] \
                   else v <= spec["threshold"]
            pred = pred.fillna(False)
            op = ">=" if spec["higher_is_better"] else "<="
            label, rule = name, f"{name} {op} {spec['threshold']:.4g}"
        pred = pred.values
        tp = int((pred & (y == 1)).sum()); fp = int((pred & (y == 0)).sum())
        fn = int((~pred & (y == 1)).sum())
        out.append({"metric": label, "frozen rule": rule,
                    "train recall": spec["train_recall"],
                    "held-out recall": round(tp / (tp + fn), 3) if tp + fn else 0.0,
                    "decoys admitted": fp,
                    "precision": round(tp / (tp + fp), 3) if tp + fp else float("nan"),
                    "real admitted": tp, "of": int(y.sum())})

    res = pd.DataFrame(out).sort_values("held-out recall", ascending=False)
    res.to_csv(f"{a.out}_summary.csv", index=False)
    print(res.to_string(index=False))
    print(f"\n-> {a.out}_jobs.csv  and  {a.out}_summary.csv")
    print("\nSend me both files.")


if __name__ == "__main__":
    main()
