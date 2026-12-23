#!/usr/bin/env python3
"""
Score the pose-convergence benchmark.

Point it at a folder of AlphaFold Server result zips (or already-extracted
folders).  For each job it computes:

  ipsae       interface score using only inter-chain pairs passing a PAE
              cutoff, with d0 recomputed from the number passing
  iptm        the server's own interface score, for comparison
  n_iface     residues in the passing set
  pose_rmsd   mean peptide CA RMSD between the five models, after
              superposing on the receptor -- the convergence measure
  pose_max    worst pair

Writes bench_results.csv.  Send me that file; it is a few kilobytes.

  python3 bench_score.py                 # looks in ./bench_zips
  python3 bench_score.py --dir somewhere
"""
import argparse, json, glob, os, zipfile, csv, sys, tempfile, itertools
import numpy as np

# ---------- ipSAE ----------
def d0_of(n):
    n = max(float(n), 19.0)
    return max(1.0, 1.24 * (n - 15.0) ** (1.0 / 3.0) - 1.8)

def ipsae_from_full_data(path, cutoff=10.0):
    with open(path) as f:
        d = json.load(f)
    pae = np.asarray(d["pae"], dtype=float)
    chains = np.asarray(d["token_chain_ids"])
    uniq = list(dict.fromkeys(chains.tolist()))
    if len(uniq) < 2:
        return np.nan, 0
    # receptor = chain with most tokens, peptide = fewest
    counts = {c: int((chains == c).sum()) for c in uniq}
    rec = max(counts, key=counts.get); lig = min(counts, key=counts.get)
    A = np.where(chains == rec)[0]; B = np.where(chains == lig)[0]
    best, n_if = 0.0, 0
    for src, dst in ((A, B), (B, A)):
        for i in src:
            sel = dst[pae[i, dst] < cutoff]
            if len(sel) == 0: continue
            dd = d0_of(len(sel))
            s = float(np.mean(1.0 / (1.0 + (pae[i, sel] / dd) ** 2)))
            if s > best:
                best, n_if = s, len(sel)
    return best, n_if

def iptm_from_summary(path):
    try:
        with open(path) as f: d = json.load(f)
        v = d.get("iptm")
        return float(v) if v is not None else np.nan
    except Exception:
        return np.nan

# ---------- pose convergence ----------
def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, qc - R @ pc

def ca_by_chain(cif_path):
    from Bio.PDB import MMCIFParser
    m = MMCIFParser(QUIET=True).get_structure("x", cif_path)[0]
    chains = sorted(m, key=lambda c: -len([r for r in c if r.id[0] == " "]))
    rec = np.array([r["CA"].coord for r in chains[0]
                    if r.id[0] == " " and "CA" in r])
    lig = np.array([r["CA"].coord for r in chains[-1]
                    if r.id[0] == " " and "CA" in r])
    return rec, lig

def convergence(folder, stem):
    files = sorted(glob.glob(os.path.join(folder, f"{stem}_model_*.cif")))
    if len(files) < 2: return np.nan, np.nan, 0
    X = []
    for f in files:
        try: X.append(ca_by_chain(f))
        except Exception: pass
    X = [x for x in X if len(x[0]) and len(x[1])]
    if len(X) < 2: return np.nan, np.nan, len(X)
    rms = []
    for i, j in itertools.combinations(range(len(X)), 2):
        if X[i][0].shape != X[j][0].shape or X[i][1].shape != X[j][1].shape:
            continue
        R, t = kabsch(X[j][0], X[i][0])
        moved = (R @ X[j][1].T).T + t
        rms.append(float(np.sqrt(np.mean(np.sum((moved - X[i][1]) ** 2, axis=1)))))
    if not rms: return np.nan, np.nan, len(X)
    return float(np.mean(rms)), float(np.max(rms)), len(X)

# ---------- interface residue identity ----------
def iface_residues(cif_path, cutoff=5.0):
    """Receptor residue numbers with any heavy atom within `cutoff` of the peptide.

    Chains are picked exactly as ca_by_chain does: most residues = receptor,
    fewest = peptide.  Numbering is the cif's own, which for AlphaFold Server
    output runs 1..N per chain, so it matches a local construct numbering.
    """
    from Bio.PDB import MMCIFParser
    m = MMCIFParser(QUIET=True).get_structure("x", cif_path)[0]
    chains = sorted(m, key=lambda c: -len([r for r in c if r.id[0] == " "]))
    rec, lig = chains[0], chains[-1]
    L = np.array([a.coord for r in lig if r.id[0] == " "
                  for a in r if a.element != "H"])
    if not len(L):
        return set()
    out = set()
    for r in rec:
        if r.id[0] != " ":
            continue
        P = np.array([a.coord for a in r if a.element != "H"])
        if len(P) and np.linalg.norm(P[:, None, :] - L[None, :, :],
                                     axis=-1).min() < cutoff:
            out.add(int(r.id[1]))
    return out

def interface_profile(folder, stem, cutoff=5.0):
    """Consensus interface across the models of one job.

    core        residues at the interface in EVERY model
    union       residues at the interface in at least one model
    consistency |core| / |union|  -- 1.0 means every model picked the same set
    """
    files = sorted(glob.glob(os.path.join(folder, f"{stem}_model_*.cif")))
    sets = []
    for f in files:
        try:
            s = iface_residues(f, cutoff)
            if s: sets.append(s)
        except Exception:
            pass
    if not sets:
        return set(), set(), np.nan
    core = set.intersection(*sets); union = set.union(*sets)
    return core, union, (len(core) / len(union) if union else np.nan)

def jaccard(a, b):
    a, b = set(a), set(b)
    return len(a & b) / len(a | b) if (a | b) else float("nan")

# ---------- driver ----------
def score_folder(folder):
    jr = glob.glob(os.path.join(folder, "*_job_request.json"))
    if not jr: return None
    stem = os.path.basename(jr[0]).replace("_job_request.json", "")
    with open(jr[0]) as f:
        j = json.load(f); j = j[0] if isinstance(j, list) else j
    name = j.get("name", stem)
    fd = sorted(glob.glob(os.path.join(folder, f"{stem}_full_data_*.json")))
    sc = sorted(glob.glob(os.path.join(folder, f"{stem}_summary_confidences_*.json")))
    vals = [ipsae_from_full_data(p) for p in fd]
    ips = [v[0] for v in vals if not np.isnan(v[0])]
    nif = [v[1] for v in vals if not np.isnan(v[0])]
    ipt = [iptm_from_summary(p) for p in sc]
    ipt = [v for v in ipt if not np.isnan(v)]
    mu, mx, nmod = convergence(folder, stem)
    core, union, cons = interface_profile(folder, stem)
    return {
        "job": name,
        "_core": sorted(core),
        "pdb": name.split("_")[1] if "_" in name else "",
        "kind": "decoy" if name.endswith("_decoy") else
                ("real" if name.endswith("_real") else "?"),
        "n_models": nmod,
        "ipsae_mean": round(float(np.mean(ips)), 4) if ips else "",
        "ipsae_sd":   round(float(np.std(ips)), 4) if ips else "",
        "iptm_mean":  round(float(np.mean(ipt)), 4) if ipt else "",
        "n_iface":    int(np.mean(nif)) if nif else "",
        "pose_rmsd_mean": round(mu, 2) if mu == mu else "",
        "pose_rmsd_max":  round(mx, 2) if mx == mx else "",
        "iface_core_n":   len(core),
        "iface_union_n":  len(union),
        "iface_consistency": round(cons, 3) if cons == cons else "",
    }

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="bench_zips")
    ap.add_argument("--out", default="bench_results.csv")
    a = ap.parse_args()
    if not os.path.isdir(a.dir):
        print(f"no such folder: {a.dir}"); sys.exit(1)

    rows = []
    zips = sorted(glob.glob(os.path.join(a.dir, "*.zip")))
    subs = [d for d in sorted(glob.glob(os.path.join(a.dir, "*")))
            if os.path.isdir(d)]
    print(f"{len(zips)} zips, {len(subs)} folders in {a.dir}")

    with tempfile.TemporaryDirectory() as tmp:
        for z in zips:
            out = os.path.join(tmp, os.path.basename(z)[:-4])
            os.makedirs(out, exist_ok=True)
            try:
                zipfile.ZipFile(z).extractall(out)
            except Exception as e:
                print(f"  {os.path.basename(z)}: bad zip ({e})"); continue
            cands = [out] + [d for d in glob.glob(os.path.join(out, "*"))
                             if os.path.isdir(d)]
            n_before = len(rows)
            for c in cands:
                r = score_folder(c)
                if r: rows.append(r)
            if len(rows) == n_before:
                print(f"  {os.path.basename(z)}: no job_request found")
            else:
                print(f"  {os.path.basename(z)}: {len(rows)-n_before} jobs")
        for s in subs:
            r = score_folder(s)
            if r: rows.append(r)

    if not rows:
        print("nothing scored"); sys.exit(1)
    seen, uniq = set(), []
    for r in rows:
        if r["job"] in seen: continue
        seen.add(r["job"]); uniq.append(r)
    if len(uniq) != len(rows):
        print(f"dropped {len(rows)-len(uniq)} duplicate job(s)")
    rows = uniq
    print(f"scored {len(rows)} unique jobs")
    rows.sort(key=lambda r: (r["pdb"], r["kind"]))

    # the consensus residue list goes in its own file; it is too long for a cell
    iface_path = os.path.splitext(a.out)[0] + "_interface.csv"
    with open(iface_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["job", "n_core", "core_residues"])
        for r in rows:
            w.writerow([r["job"], len(r["_core"]),
                        " ".join(str(x) for x in r["_core"])])

    cores = {r["job"]: set(r["_core"]) for r in rows}
    for r in rows: r.pop("_core")
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)

    print(f"\n{'job':22s} {'kind':6s} {'ipSAE':>7s} {'ipTM':>6s} {'nif':>4s} "
          f"{'pose':>6s} {'ifcons':>7s}")
    for r in rows:
        print(f"{r['job'][:22]:22s} {r['kind']:6s} {str(r['ipsae_mean']):>7s} "
              f"{str(r['iptm_mean']):>6s} {str(r['n_iface']):>4s} "
              f"{str(r['pose_rmsd_mean']):>6s} {str(r['iface_consistency']):>7s}")

    # replicates: any jobs whose names differ only by a trailing _r<N>
    import re, collections
    groups = collections.defaultdict(list)
    for j in cores:
        groups[re.sub(r"_r\d+$", "", j)].append(j)
    reps = {k: sorted(v) for k, v in groups.items() if len(v) > 1}
    if reps:
        print("\nreplicate agreement (Jaccard of consensus interface residues)")
        for base, js in sorted(reps.items()):
            for x, y in itertools.combinations(js, 2):
                print(f"  {x} vs {y}: {jaccard(cores[x], cores[y]):.3f}  "
                      f"({len(cores[x] & cores[y])} shared, "
                      f"{len(cores[x] | cores[y])} total)")

    print(f"\n{len(rows)} jobs -> {a.out}")
    print(f"consensus interface residues -> {iface_path}")

if __name__ == "__main__":
    main()
