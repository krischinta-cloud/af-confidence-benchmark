#!/usr/bin/env python3
"""
Expand the held-out benchmark -- round 4.

Round 3 kept 6 complexes from 1,449 candidates.  1,219 of those were discarded
because the shorter chain was not 8-30 residues, which means almost all of the
fetching was wasted.  This round asks RCSB for entries that already contain a
chain of 8-30 residues, so the candidates that arrive are mostly peptide
complexes.  It also drops two filters that were never justified:

  * "exactly two chains deposited" threw out every crystal with two copies of
    the complex in the asymmetric unit.  That is the same complex, so the
    filter only cost us candidates.  Dropping it nearly doubles the pool.
  * selenomethionine (MSE) was treated as a non-standard residue and the entry
    discarded.  MSE is methionine with selenium in place of sulphur, used
    routinely for phasing; the canonical sequence already reads it as M.
    Other modifications are still excluded.

Resolution is relaxed from 3.0 to 3.5 A.  That is a real change to the
benchmark definition between rounds, so the per-complex resolution is recorded
and the expansion set must be reported separately as well as pooled.

The redundancy screen is unchanged and is not negotiable: a candidate is
rejected if its receptor shares 4-mers with any receptor already in the
benchmark or kept this round, and likewise for peptides at the 3-mer level.

  python3 code/find_complexes4.py                   # aim for 80
  python3 code/find_complexes4.py --n 40 --scan 800
  python3 code/find_complexes4.py --max-resolution 3.0   # keep the old cutoff

Reads   benchmark/complexes_fitting28.csv
        benchmark/expansion_complexes.csv   (round 3's 6, if present)
        jobs/holdout_part*.json
Writes  benchmark/expansion_complexes.csv   (round 3's, plus this round's)
        jobs/expansion_part1.json ...
"""
import argparse, csv, glob, json, os, random, re, sys, time
import urllib.parse, urllib.request
from collections import Counter

SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
DATA   = "https://data.rcsb.org/rest/v1/core"
CUTOFF = "2021-09-30"
SEED   = 2026
MAX_IDENTITY = 0.34
REC_CONTAINMENT = 0.05
PEP_CONTAINMENT = 0.60
ALLOWED_MODS = {"MSE"}          # selenomethionine reads as M in the canonical sequence

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)


def get(url, tries=3):
    for a in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=30) as r:
                return json.load(r)
        except Exception:
            if a == tries - 1:
                raise
            time.sleep(2)


def kmers(s, k):
    return {s[i:i + k] for i in range(len(s) - k + 1)}


def containment(a, b):
    return len(a & b) / min(len(a), len(b)) if a and b else 0.0


def identity(a, b):
    return sum(x == y for x, y in zip(a, b)) / len(a)


def scramble(seq, pdb):
    rng = random.Random(f"{SEED}:{pdb}")
    chars = list(seq)
    for _ in range(10000):
        rng.shuffle(chars)
        cand = "".join(chars)
        if cand != seq and identity(cand, seq) <= MAX_IDENTITY:
            assert Counter(cand) == Counter(seq)
            return cand
    return None


def disallowed_mods(raw):
    """Non-standard residue codes in the raw sequence, minus the ones we allow."""
    return set(re.findall(r"\(([^)]+)\)", raw)) - ALLOWED_MODS


# ------------------------------------------------------- what we already have
def existing():
    recs, peps, ids = [], [], set()

    p = os.path.join(REPO, "benchmark", "complexes_fitting28.csv")
    for r in csv.DictReader(open(p)):
        recs.append(r["rec_seq"]); peps.append(r["pep_seq"]); ids.add(r["pdb"].upper())

    files = sorted(glob.glob(os.path.join(REPO, "jobs", "holdout_part*.json")))
    if not files:
        sys.exit("no jobs/holdout_part*.json found -- run this inside the repo")
    for f in files:
        for j in json.load(open(f)):
            if not j["name"].endswith("_real"):
                continue
            ids.add(j["name"].split("_")[1].upper())
            ch = sorted((c["proteinChain"]["sequence"] for c in j["sequences"]), key=len)
            peps.append(ch[0]); recs.append(ch[1])

    prev = []
    p = os.path.join(REPO, "benchmark", "expansion_complexes.csv")
    if os.path.exists(p):
        prev = list(csv.DictReader(open(p)))
        for r in prev:
            recs.append(r["rec_seq"]); peps.append(r["pep_seq"]); ids.add(r["pdb"].upper())
        print(f"carrying forward {len(prev)} complexes from the previous round")

    print(f"already in the benchmark: {len(ids)} complexes")
    return [kmers(s, 4) for s in recs], [kmers(s, 3) for s in peps], ids, prev


# ------------------------------------------------------------------ RCSB
def search(scan, max_res, min_pep, max_pep):
    def term(attr, op, val):
        return {"type": "terminal", "service": "text",
                "parameters": {"attribute": attr, "operator": op, "value": val}}
    nodes = [
        term("rcsb_accession_info.initial_release_date", "greater", CUTOFF),
        term("rcsb_entry_info.polymer_entity_count_protein", "equals", 2),
        term("rcsb_entry_info.polymer_entity_count_nucleic_acid", "equals", 0),
        term("rcsb_entry_info.resolution_combined", "less_or_equal", max_res),
        # the entry must contain a chain in the peptide range
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "entity_poly.rcsb_sample_sequence_length",
            "operator": "range",
            "value": {"from": min_pep, "to": max_pep,
                      "include_lower": True, "include_upper": True}}},
    ]
    q = {"query": {"type": "group", "logical_operator": "and", "nodes": nodes},
         "return_type": "entry",
         "request_options": {"paginate": {"start": 0, "rows": scan},
                             "results_content_type": ["experimental"]}}
    d = get(SEARCH + "?json=" + urllib.parse.quote(json.dumps(q)))
    total = d.get("total_count", 0)
    got = [r["identifier"] for r in d.get("result_set", [])]
    print(f"RCSB reports {total:,} entries with a {min_pep}-{max_pep} residue chain "
          f"at <= {max_res} A; fetched {len(got):,}")
    return got


def entities(pdb):
    e = get(f"{DATA}/entry/{pdb}")
    info = e.get("rcsb_entry_info", {})
    rel = e.get("rcsb_accession_info", {}).get("initial_release_date", "")[:10]
    resolutions = info.get("resolution_combined") or []
    resolution = min(resolutions) if resolutions else None
    out = []
    for eid in e.get("rcsb_entry_container_identifiers", {}).get("polymer_entity_ids", []):
        pe = get(f"{DATA}/polymer_entity/{pdb}/{eid}")
        poly = pe.get("entity_poly", {})
        if poly.get("rcsb_entity_polymer_type") != "Protein":
            continue
        seq = poly.get("pdbx_seq_one_letter_code_can", "").replace("\n", "")
        raw = poly.get("pdbx_seq_one_letter_code", "").replace("\n", "")
        idc = pe.get("rcsb_polymer_entity_container_identifiers", {})
        fams = sorted({f"{(x.get('type') or '').upper()}:{x.get('annotation_id')}"
                       for x in (pe.get("rcsb_polymer_entity_annotation") or [])
                       if (x.get("type") or "").upper() in ("PFAM", "INTERPRO")
                       and x.get("annotation_id")})
        out.append({"len": len(seq), "seq": seq, "raw": raw,
                    "unp": (idc.get("uniprot_ids") or [None])[0] or "",
                    "name": pe.get("rcsb_polymer_entity", {}).get("pdbx_description", ""),
                    "fams": fams, "bad_mods": disallowed_mods(raw)})
    return rel, resolution, out


# ------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=80)
    ap.add_argument("--scan", type=int, default=2500)
    ap.add_argument("--per-part", type=int, default=28)
    ap.add_argument("--max-resolution", type=float, default=3.5)
    ap.add_argument("--min-pep", type=int, default=8)
    ap.add_argument("--max-pep", type=int, default=30)
    ap.add_argument("--max-rec", type=int, default=450)
    a = ap.parse_args()

    old_rec, old_pep, old_ids, prev = existing()
    ids = search(a.scan, a.max_resolution, a.min_pep, a.max_pep)
    random.Random(SEED).shuffle(ids)
    ids = [i for i in ids if i.upper() not in old_ids]
    print(f"{len(ids):,} candidates after dropping ones already in the benchmark\n")

    kept, rec_sets, pep_sets = [], list(old_rec), list(old_pep)
    seen_unp, why, mod_codes = set(), Counter(), Counter()
    examined = 0

    for pdb in ids:
        if len(kept) >= a.n:
            break
        examined += 1
        try:
            rel, resolution, ents = entities(pdb)
        except Exception:
            why["fetch failed"] += 1; continue
        if rel and rel <= CUTOFF:          why["before cutoff"] += 1; continue
        if len(ents) != 2:                 why["not two protein chains"] += 1; continue
        ents.sort(key=lambda x: x["len"])
        pep, rec = ents
        if not (a.min_pep <= pep["len"] <= a.max_pep):
            why["peptide length"] += 1; continue
        if not (50 <= rec["len"] <= a.max_rec):
            why["receptor length"] += 1; continue
        if "X" in pep["seq"] or "X" in rec["seq"]:
            why["unknown residue"] += 1; continue
        if pep["bad_mods"] or rec["bad_mods"]:
            why["modified residue"] += 1
            mod_codes.update(pep["bad_mods"] | rec["bad_mods"]); continue
        if rec["unp"] and rec["unp"] in seen_unp:
            why["repeat UniProt"] += 1; continue

        rk, pk = kmers(rec["seq"], 4), kmers(pep["seq"], 3)
        if any(containment(rk, o) >= REC_CONTAINMENT for o in rec_sets):
            why["receptor redundant"] += 1; continue
        if any(containment(pk, o) >= PEP_CONTAINMENT for o in pep_sets):
            why["peptide redundant"] += 1; continue

        dec = scramble(pep["seq"], pdb)
        if dec is None:
            why["cannot scramble"] += 1; continue

        if rec["unp"]:
            seen_unp.add(rec["unp"])
        rec_sets.append(rk); pep_sets.append(pk)
        kept.append({"pdb": pdb, "release": rel,
                     "resolution": resolution if resolution is not None else "",
                     "pep_len": pep["len"], "pep_seq": pep["seq"],
                     "decoy_seq": dec,
                     "decoy_identity": round(identity(dec, pep["seq"]), 3),
                     "rec_len": rec["len"], "rec_seq": rec["seq"],
                     "rec_uniprot": rec["unp"], "rec_name": rec["name"][:60],
                     "pep_name": pep["name"][:60],
                     "rec_families": ";".join(rec["fams"])})
        res_s = f"{resolution:.2f}" if resolution is not None else "  NMR"
        print(f"  [{len(kept):3d}] {pdb}  pep {pep['len']:2d}  rec {rec['len']:3d}  "
              f"{res_s} A  {rec['name'][:40]}")
        if examined % 25 == 0:
            time.sleep(1)

    print(f"\nkept {len(kept)} new, from {examined:,} candidates examined")
    for k, v in why.most_common():
        print(f"  rejected, {k}: {v}")
    if mod_codes:
        print(f"  most common disallowed modifications: "
              f"{', '.join(f'{c}({n})' for c, n in mod_codes.most_common(8))}")
    if len(kept) < a.n:
        print(f"\nWANTED {a.n}, GOT {len(kept)} -- rerun with a larger --scan, "
              f"or accept this as the ceiling")

    allrows = prev + kept
    if not allrows:
        sys.exit("nothing to write")
    for r in allrows:
        r.setdefault("resolution", "")
    dst = os.path.join(REPO, "benchmark", "expansion_complexes.csv")
    cols = ["pdb","release","resolution","pep_len","pep_seq","decoy_seq","decoy_identity",
            "rec_len","rec_seq","rec_uniprot","rec_name","pep_name","rec_families"]
    with open(dst, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader(); w.writerows(allrows)
    print(f"\nwrote {dst}  ({len(allrows)} complexes: {len(prev)} carried forward "
          f"+ {len(kept)} new)")

    for old in glob.glob(os.path.join(REPO, "jobs", "expansion_part*.json")):
        os.remove(old)
    jobs = []
    for r in allrows:
        for kind, seq in (("real", r["pep_seq"]), ("decoy", r["decoy_seq"])):
            jobs.append({"name": f"B3_{r['pdb']}_{kind}", "modelSeeds": ["2026"],
                         "sequences": [
                             {"proteinChain": {"sequence": r["rec_seq"], "count": 1,
                                               "useStructureTemplate": False}},
                             {"proteinChain": {"sequence": seq, "count": 1,
                                               "useStructureTemplate": False}}]})
    for p in range(0, len(jobs), a.per_part):
        part = p // a.per_part + 1
        path = os.path.join(REPO, "jobs", f"expansion_part{part}.json")
        json.dump(jobs[p:p + a.per_part], open(path, "w"), indent=1)
        print(f"wrote {path}  ({len(jobs[p:p+a.per_part])} jobs)")

    print(f"\n{len(jobs)} jobs -> about {(len(jobs)+29)//30} days of quota")
    ident = [float(r["decoy_identity"]) for r in allrows]
    print(f"decoy identity to wild type: max {max(ident):.3f}, "
          f"mean {sum(ident)/len(ident):.3f}")
    res = [float(r["resolution"]) for r in allrows if r.get("resolution") not in ("", None)]
    if res:
        print(f"resolution: {min(res):.2f}-{max(res):.2f} A, "
              f"{sum(1 for x in res if x > 3.0)} above the old 3.0 A cutoff")


if __name__ == "__main__":
    main()
