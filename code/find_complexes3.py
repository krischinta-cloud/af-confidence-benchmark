#!/usr/bin/env python3
"""
Expand the held-out benchmark with complexes that are non-redundant against
everything already in it.

The first two rounds deduplicated on the receptor's UniProt accession alone.
That let near-identical receptors through whenever the accession was missing or
differed between orthologs, and it put six receptors in the held-out set that
also appear in the 28 used to fit the thresholds.  This round screens on
sequence instead: a candidate is rejected if its receptor shares even a small
fraction of its 4-mers with any receptor already in the benchmark, or with any
candidate kept so far, and likewise for peptides at the 3-mer level.

Run this on a machine that can reach RCSB PDB:

  python3 code/find_complexes3.py              # 80 new complexes
  python3 code/find_complexes3.py --n 40       # fewer
  python3 code/find_complexes3.py --scan 2000  # look at more candidates

Reads   benchmark/complexes_fitting28.csv
        jobs/holdout_part*.json
Writes  benchmark/expansion_complexes.csv
        jobs/expansion_part1.json ...  (real + decoy, 28 jobs per file)
"""
import argparse, csv, glob, json, os, random, sys, time
import urllib.parse, urllib.request
from collections import Counter

SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
DATA   = "https://data.rcsb.org/rest/v1/core"
CUTOFF = "2021-09-30"           # AlphaFold 3 training cutoff
SEED   = 2026
MAX_IDENTITY = 0.34             # decoy vs wild type, same bar as earlier rounds
REC_CONTAINMENT = 0.05          # receptor 4-mer containment that counts as redundant
PEP_CONTAINMENT = 0.60          # peptide 3-mer containment that counts as redundant

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)


# ---------------------------------------------------------------- utilities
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
    """Shared k-mers as a fraction of the smaller set."""
    if not a or not b:
        return 0.0
    return len(a & b) / min(len(a), len(b))


def identity(a, b):
    return sum(x == y for x, y in zip(a, b)) / len(a)


def scramble(seq, pdb):
    """Composition-matched decoy: a shuffle of the peptide's own residues,
    redrawn until it differs enough from the wild type.  Seeded on the PDB ID
    so the same input always gives the same decoy."""
    rng = random.Random(f"{SEED}:{pdb}")
    chars = list(seq)
    for _ in range(10000):
        rng.shuffle(chars)
        cand = "".join(chars)
        if cand != seq and identity(cand, seq) <= MAX_IDENTITY:
            assert Counter(cand) == Counter(seq)
            return cand
    return None            # a peptide too repetitive to scramble (e.g. polyA)


# ------------------------------------------------------- what we already have
def existing():
    """Receptor and peptide sequences of every complex already in the benchmark."""
    recs, peps, ids = [], [], set()

    path = os.path.join(REPO, "benchmark", "complexes_fitting28.csv")
    for r in csv.DictReader(open(path)):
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

    print(f"already in the benchmark: {len(ids)} complexes "
          f"({len(recs)} receptors, {len(peps)} peptides)")
    return ([kmers(s, 4) for s in recs], [kmers(s, 3) for s in peps], ids)


# ------------------------------------------------------------------ RCSB
def search(scan):
    q = {
      "query": {"type": "group", "logical_operator": "and", "nodes": [
        {"type": "terminal", "service": "text", "parameters": {
          "attribute": "rcsb_accession_info.initial_release_date",
          "operator": "greater", "value": CUTOFF}},
        {"type": "terminal", "service": "text", "parameters": {
          "attribute": "rcsb_entry_info.polymer_entity_count_protein",
          "operator": "equals", "value": 2}},
        {"type": "terminal", "service": "text", "parameters": {
          "attribute": "rcsb_entry_info.polymer_entity_count_nucleic_acid",
          "operator": "equals", "value": 0}},
        {"type": "terminal", "service": "text", "parameters": {
          "attribute": "rcsb_entry_info.resolution_combined",
          "operator": "less_or_equal", "value": 3.0}},
        {"type": "terminal", "service": "text", "parameters": {
          "attribute": "rcsb_entry_info.deposited_polymer_entity_instance_count",
          "operator": "equals", "value": 2}},
      ]},
      "return_type": "entry",
      "request_options": {"paginate": {"start": 0, "rows": scan},
                          "results_content_type": ["experimental"]}
    }
    d = get(SEARCH + "?json=" + urllib.parse.quote(json.dumps(q)))
    print(f"RCSB reports {d.get('total_count', '?')} matching entries; "
          f"fetched {len(d.get('result_set', []))}")
    return [r["identifier"] for r in d.get("result_set", [])]


def entities(pdb):
    e = get(f"{DATA}/entry/{pdb}")
    rel = e.get("rcsb_accession_info", {}).get("initial_release_date", "")[:10]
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
        out.append({"len": len(seq), "seq": seq,
                    "unp": (idc.get("uniprot_ids") or [None])[0] or "",
                    "name": pe.get("rcsb_polymer_entity", {}).get("pdbx_description", ""),
                    "fams": fams, "modified": "(" in raw})
    return rel, out


# ------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=80, help="how many new complexes to keep")
    ap.add_argument("--scan", type=int, default=1500, help="how many entries to consider")
    ap.add_argument("--per-part", type=int, default=28, help="jobs per output file")
    a = ap.parse_args()

    old_rec, old_pep, old_ids = existing()
    ids = search(a.scan)
    random.Random(SEED).shuffle(ids)
    ids = [i for i in ids if i.upper() not in old_ids]
    print(f"{len(ids)} candidates after dropping ones already in the benchmark\n")

    kept, rec_sets, pep_sets = [], list(old_rec), list(old_pep)
    seen_unp = set()
    why = Counter()

    for i, pdb in enumerate(ids, 1):
        if len(kept) >= a.n:
            break
        try:
            rel, ents = entities(pdb)
        except Exception as ex:
            why["fetch failed"] += 1
            continue
        if rel and rel <= CUTOFF:            why["before cutoff"] += 1; continue
        if len(ents) != 2:                   why["not two chains"] += 1; continue
        ents.sort(key=lambda x: x["len"])
        pep, rec = ents
        if not (8 <= pep["len"] <= 30):      why["peptide length"] += 1; continue
        if not (50 <= rec["len"] <= 450):    why["receptor length"] += 1; continue
        if "X" in pep["seq"] or "X" in rec["seq"]: why["unknown residue"] += 1; continue
        if pep["modified"] or rec["modified"]:     why["modified residue"] += 1; continue
        if rec["unp"] and rec["unp"] in seen_unp:  why["repeat UniProt"] += 1; continue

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
                     "pep_len": pep["len"], "pep_seq": pep["seq"],
                     "decoy_seq": dec,
                     "decoy_identity": round(identity(dec, pep["seq"]), 3),
                     "rec_len": rec["len"], "rec_seq": rec["seq"],
                     "rec_uniprot": rec["unp"], "rec_name": rec["name"][:60],
                     "pep_name": pep["name"][:60],
                     "rec_families": ";".join(rec["fams"])})
        print(f"  [{len(kept):3d}] {pdb}  peptide {pep['len']:2d}  "
              f"receptor {rec['len']:3d}  {rec['name'][:44]}")
        if i % 25 == 0:
            time.sleep(1)

    print(f"\nkept {len(kept)} of {i} candidates examined")
    for k, v in why.most_common():
        print(f"  rejected, {k}: {v}")
    if not kept:
        sys.exit("nothing kept")
    if len(kept) < a.n:
        print(f"\nWANTED {a.n}, GOT {len(kept)} -- rerun with a larger --scan")

    dst = os.path.join(REPO, "benchmark", "expansion_complexes.csv")
    with open(dst, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(kept[0].keys()))
        w.writeheader(); w.writerows(kept)
    print(f"\nwrote {dst}")

    jobs = []
    for r in kept:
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
        print(f"wrote {path}  ({len(jobs[p:p + a.per_part])} jobs)")

    print(f"\n{len(jobs)} jobs over {(len(jobs)+a.per_part-1)//a.per_part} files "
          f"-- about {(len(jobs)+29)//30} days of quota")
    print(f"decoy identity to wild type: max "
          f"{max(r['decoy_identity'] for r in kept):.3f}, "
          f"mean {sum(r['decoy_identity'] for r in kept)/len(kept):.3f}")


if __name__ == "__main__":
    main()
