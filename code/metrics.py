#!/usr/bin/env python3
"""
Competing interface-confidence metrics for AlphaFold Server output.

Computes, for one AlphaFold Server job folder (the folder holding
*_job_request.json, *_summary_confidences_N.json, *_full_data_N.json and
*_model_N.cif), the metrics other groups use to tell real complexes from
decoys, so pose convergence and ipSAE can be benchmarked against them:

  iptm            AlphaFold's own interface pTM                (summary file)
  ranking_score   AlphaFold's own ranking score                (summary file)
  pair_iptm       the receptor-peptide entry of chain_pair_iptm (summary file)
  pae_min         the receptor-peptide entry of chain_pair_pae_min (summary)
  ipae            mean inter-chain PAE over contacting residue pairs
  pdockq          Bryant et al. 2022, sigmoid on (contacts x mean pLDDT)
  pdockq2         Zhu et al. 2023, PAE-weighted variant
  n_contacts      receptor-peptide residue pairs within 8 A (CB, CA for Gly)

All of these come out of files already on disk, so no new prediction jobs
are needed.  Every metric is reported per model and averaged over the five
models AlphaFold returns, matching how ipSAE was scored.
"""
import json, os, glob, re
import numpy as np

# ---------------------------------------------------------------- structure

def _load_cif(path):
    """Minimal mmCIF atom_site reader: returns per-atom records.

    Avoids a Biopython dependency for the fields we need and keeps the
    chain/residue numbering exactly as AlphaFold wrote it.
    """
    rows, in_loop, cols = [], False, []
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("_atom_site."):
                in_loop = True
                cols.append(s.split(".", 1)[1])
                continue
            if in_loop:
                if s.startswith("#") or s.startswith("loop_") or not s:
                    if rows:
                        break
                    in_loop = False
                    cols = []
                    continue
                parts = s.split()
                if len(parts) != len(cols):
                    continue
                rows.append(dict(zip(cols, parts)))
    if not rows:
        raise ValueError(f"no atom_site records in {path}")
    return rows


def residue_frame(cif_path):
    """One representative atom per residue: CB, or CA for glycine.

    Returns (chain_ids, res_numbers, coords Nx3, plddt N) in file order,
    which is the order AlphaFold's PAE matrix uses.
    """
    rows = _load_cif(cif_path)
    best = {}
    order = []
    for r in rows:
        if r.get("group_PDB") != "ATOM":
            continue
        ch = r["label_asym_id"]
        num = int(r["label_seq_id"])
        key = (ch, num)
        if key not in best:
            best[key] = {}
            order.append(key)
        best[key][r["label_atom_id"]] = r
    chains, nums, xyz, plddt = [], [], [], []
    for key in order:
        atoms = best[key]
        a = atoms.get("CB") or atoms.get("CA")
        if a is None:
            a = next(iter(atoms.values()))
        chains.append(key[0])
        nums.append(key[1])
        xyz.append([float(a["Cartn_x"]), float(a["Cartn_y"]), float(a["Cartn_z"])])
        plddt.append(float(a["B_iso_or_equiv"]))
    return np.array(chains), np.array(nums), np.array(xyz), np.array(plddt)


# ------------------------------------------------------------------ metrics

def _sigmoid_fit(x, L, x0, k, b):
    # clip the exponent so a saturated interface doesn't overflow
    return L / (1 + np.exp(-np.clip(k * (x - x0), -500, 500))) + b


# Bryant, Pozzati & Elofsson, Nat Commun 2022 -- fitted constants from the paper
PDOCKQ_PARAMS = (0.724, 152.611, 0.052, 0.018)
# Zhu et al., Bioinformatics 2023 -- pDockQ2 constants
PDOCKQ2_PARAMS = (1.31, 84.733, 0.075, 0.005)


def interface_metrics(cif_path, pae, cutoff=8.0, d0=10.0):
    """pDockQ, pDockQ2, iPAE and the contact count for one model.

    `pae` is the full residue-by-residue predicted aligned error matrix in
    the same residue order as the cif.  The two chains are taken to be the
    largest (receptor) and smallest (peptide) by residue count.
    """
    chains, nums, xyz, plddt = residue_frame(cif_path)
    uniq, counts = np.unique(chains, return_counts=True)
    if len(uniq) < 2:
        # single-chain job: no interface to score, so report it as missing
        # rather than failing the whole run
        return {"n_contacts": 0, "pdockq": float("nan"), "pdockq2": float("nan"),
                "ipae": float("nan"), "iface_plddt": float("nan")}
    rec_id = uniq[np.argmax(counts)]
    lig_id = uniq[np.argmin(counts)]
    R = np.where(chains == rec_id)[0]
    L = np.where(chains == lig_id)[0]

    if pae.shape[0] != len(chains):
        raise ValueError(f"PAE is {pae.shape} but cif has {len(chains)} residues")

    D = np.linalg.norm(xyz[R][:, None, :] - xyz[L][None, :, :], axis=-1)
    contact = D < cutoff
    n_contacts = int(contact.sum())

    out = {"n_contacts": n_contacts}
    if n_contacts == 0:
        out.update(pdockq=0.0, pdockq2=0.0, ipae=float("nan"), iface_plddt=float("nan"))
        return out

    ri, li = np.where(contact)
    iface = np.unique(np.concatenate([R[np.unique(ri)], L[np.unique(li)]]))
    mean_plddt = float(plddt[iface].mean())
    out["iface_plddt"] = mean_plddt

    # symmetric inter-chain PAE over contacting pairs
    pae_pairs = np.concatenate([pae[R[ri], L[li]], pae[L[li], R[ri]]])
    out["ipae"] = float(pae_pairs.mean())

    # pDockQ: sigmoid of (mean interface pLDDT x log(number of contacts))
    x = mean_plddt * np.log10(n_contacts)
    out["pdockq"] = float(_sigmoid_fit(x, *PDOCKQ_PARAMS))

    # pDockQ2: contacts weighted by a TM-style transform of their PAE
    w = 1.0 / (1.0 + (pae[R[ri], L[li]] / d0) ** 2)
    x2 = mean_plddt * float(w.mean())
    out["pdockq2"] = float(_sigmoid_fit(x2, *PDOCKQ2_PARAMS))
    return out


def summary_metrics(summary_path):
    """ipTM, ranking score and the receptor-peptide pair entries."""
    j = json.load(open(summary_path))
    out = {"iptm": j.get("iptm"), "ranking_score": j.get("ranking_score"),
           "ptm": j.get("ptm"), "has_clash": j.get("has_clash"),
           "fraction_disordered": j.get("fraction_disordered")}
    cp = j.get("chain_pair_iptm")
    cpp = j.get("chain_pair_pae_min")
    if cp is not None:
        a = np.array(cp, dtype=float)
        # off-diagonal max = the receptor/peptide pair in a two-chain job
        off = a.copy()
        np.fill_diagonal(off, np.nan)
        out["pair_iptm"] = float(np.nanmax(off))
    if cpp is not None:
        a = np.array(cpp, dtype=float)
        off = a.copy()
        np.fill_diagonal(off, np.nan)
        out["pae_min"] = float(np.nanmin(off))
    return out


def score_job(folder):
    """All metrics for one job folder, averaged over its models."""
    req = glob.glob(os.path.join(folder, "*job_request.json"))
    if not req:
        return None
    name = json.load(open(req[0]))[0]["name"]
    stem = os.path.basename(req[0]).replace("_job_request.json", "")

    per_model = []
    for i in range(5):
        cif = os.path.join(folder, f"{stem}_model_{i}.cif")
        full = os.path.join(folder, f"{stem}_full_data_{i}.json")
        summ = os.path.join(folder, f"{stem}_summary_confidences_{i}.json")
        if not (os.path.exists(cif) and os.path.exists(full) and os.path.exists(summ)):
            continue
        pae = np.array(json.load(open(full))["pae"], dtype=float)
        m = interface_metrics(cif, pae)
        m.update(summary_metrics(summ))
        per_model.append(m)

    if not per_model:
        return None

    keys = [k for k in per_model[0]
            if isinstance(per_model[0][k], (int, float)) and per_model[0][k] is not None]
    row = {"job": name, "n_models": len(per_model)}
    for k in keys:
        vals = [m[k] for m in per_model if m.get(k) is not None]
        if vals:
            row[k] = float(np.nanmean(vals))
            row[k + "_best"] = float(np.nanmax(vals)) if k not in ("ipae", "pae_min") \
                               else float(np.nanmin(vals))
    return row


def score_tree(root, folders=None):
    """Every job folder below `root`, or just the folders given."""
    if folders is None:
        folders = [os.path.dirname(p) for p in
                   sorted(glob.glob(os.path.join(root, "**", "*job_request.json"),
                                    recursive=True))]
    rows = []
    for folder in folders:
        try:
            r = score_job(folder)
        except Exception as e:
            print(f"  skipped {os.path.basename(folder)}: {type(e).__name__}: {e}")
            continue
        if r:
            rows.append(r)
    seen, uniq = set(), []
    for r in rows:
        if r["job"] in seen:
            continue
        seen.add(r["job"])
        uniq.append(r)
    return uniq


if __name__ == "__main__":
    import sys, csv
    root = sys.argv[1] if len(sys.argv) > 1 else "."
    out = sys.argv[2] if len(sys.argv) > 2 else "metrics.csv"
    rows = score_tree(root)
    print(f"scored {len(rows)} unique jobs")
    if rows:
        cols = sorted({k for r in rows for k in r})
        cols = ["job", "n_models"] + [c for c in cols if c not in ("job", "n_models")]
        with open(out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols)
            w.writeheader()
            w.writerows(rows)
        print(f"-> {out}")
