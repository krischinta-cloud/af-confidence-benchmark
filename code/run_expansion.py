#!/usr/bin/env python3
"""
Score the expansion set (86 complexes, 172 jobs, prefix B3_).

Same procedure as run_holdout.py, pointed at the new jobs.  The thresholds in
frozen_thresholds.json are applied unchanged: they were fitted on the original
28 complexes in December and frozen before any held-out job was scored, and
nothing since has refitted them.  The expansion is more out-of-sample data, not
a reason to move them.

  python3 code/run_expansion.py --zips ~/Downloads
  python3 code/run_expansion.py --zips /mnt/c/Users/krisc/Downloads

Needs bench_score.py and metrics.py beside this script, and
frozen_thresholds.json in benchmark/ (or beside this script).  numpy, pandas
and biopython must be installed.

Writes:
  expansion_jobs.csv      every job with every metric
  expansion_summary.csv   each metric at its frozen threshold
and prints the summary.

Unlike the held-out round there is no contamination exclusion here.  Every
complex in this set was screened against all 101 earlier complexes by 4-mer
containment before it was submitted, so none of them was seen when the
thresholds were chosen.  The script re-checks that the set matches
expansion_complexes.csv and says so.
"""
import argparse, glob, json, os, sys, zipfile
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)

import bench_score
import metrics

PREFIX = "B3_"


def find_file(name, extra=()):
    for p in [os.path.join(HERE, name),
              os.path.join(REPO, "benchmark", name),
              os.path.join(REPO, name), *extra]:
        if os.path.exists(p):
            return p
    sys.exit(f"could not find {name} (looked in {HERE} and {REPO}/benchmark)")


def job_name(folder):
    jr = glob.glob(os.path.join(folder, "*_job_request.json"))
    if not jr:
        return None
    try:
        j = json.load(open(jr[0]))
        return (j[0] if isinstance(j, list) else j).get("name")
    except Exception:
        return None


def benchmark_folders(work):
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
    ap.add_argument("--zips", default="~/Downloads")
    ap.add_argument("--work", default="./expansion_jobs_raw")
    ap.add_argument("--out", default="expansion")
    a = ap.parse_args()

    frozen = json.load(open(find_file("frozen_thresholds.json")))
    print(f"thresholds: {find_file('frozen_thresholds.json')} "
          f"(fitted on {frozen.get('_meta', {}).get('fitted_on', '?')}, not refitted)")

    work = unpack(a.zips, a.work)
    folders = benchmark_folders(work)
    print(f"{len(folders)} {PREFIX} job(s) to score")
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

    both = df.groupby("pdb")["kind"].agg(set)
    complete = {p for p, s in both.items() if s == {"real", "decoy"}}
    incomplete = sorted(set(both.index) - complete)
    if incomplete:
        print(f"  dropping {len(incomplete)} incomplete pair(s): {' '.join(incomplete)}")
    df = df[df.pdb.isin(complete)]

    # cross-check against the committed design
    try:
        design = pd.read_csv(find_file("expansion_complexes.csv"))
        want = set(design.pdb.str.upper())
        got = set(df.pdb.str.upper())
        print(f"\ndesign lists {len(want)} complexes; scored {len(got)}")
        if want - got:
            print(f"  MISSING from the scored set: {' '.join(sorted(want - got))}")
        if got - want:
            print(f"  scored but NOT in the design: {' '.join(sorted(got - want))}")
    except SystemExit:
        print("\nexpansion_complexes.csv not found; skipping the design cross-check")

    df.to_csv(f"{a.out}_jobs.csv", index=False)
    y = (df.kind == "real").values.astype(int)
    print(f"\nexpansion set: {len(df)} jobs, {df.pdb.nunique()} pairs\n")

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
                    "expansion recall": round(tp / (tp + fn), 3) if tp + fn else 0.0,
                    "decoys admitted": fp,
                    "precision": round(tp / (tp + fp), 3) if tp + fp else float("nan"),
                    "real admitted": tp, "of": int(y.sum())})

    res = pd.DataFrame(out).sort_values("expansion recall", ascending=False)
    res.to_csv(f"{a.out}_summary.csv", index=False)
    print(res.to_string(index=False))
    print(f"\n-> {a.out}_jobs.csv  and  {a.out}_summary.csv")
    print("\nSend me expansion_jobs.csv - the pooled analysis needs the per-job values.")


if __name__ == "__main__":
    main()
