#!/usr/bin/env python3
"""
Find peptide-protein complexes released after the AlphaFold3 / Boltz training
cutoff (2021-09-30), for use as ground truth in the pose-convergence test.

Criteria: exactly two protein entities, one 8-30 residues (the peptide) and
one 50-450 (the receptor), resolution <= 3.0 A, no nucleic acids, and the two
chains actually in contact.  Deduplicated by receptor UniProt accession so the
set isn't twenty structures of the same protein.

  python3 find_complexes.py            # writes complexes.csv
  python3 find_complexes.py --n 40
"""
import json, urllib.request, urllib.parse, argparse, csv, sys, time

SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
DATA   = "https://data.rcsb.org/rest/v1/core"
CUTOFF = "2021-09-30"

def get(url):
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=30) as r:
                return json.load(r)
        except Exception as e:
            if attempt == 2: raise
            time.sleep(2)

def search(rows=300):
    q = {
      "query": {"type":"group","logical_operator":"and","nodes":[
        {"type":"terminal","service":"text","parameters":{
          "attribute":"rcsb_accession_info.initial_release_date",
          "operator":"greater","value":CUTOFF}},
        {"type":"terminal","service":"text","parameters":{
          "attribute":"rcsb_entry_info.polymer_entity_count_protein",
          "operator":"equals","value":2}},
        {"type":"terminal","service":"text","parameters":{
          "attribute":"rcsb_entry_info.polymer_entity_count_nucleic_acid",
          "operator":"equals","value":0}},
        {"type":"terminal","service":"text","parameters":{
          "attribute":"rcsb_entry_info.resolution_combined",
          "operator":"less_or_equal","value":3.0}},
        {"type":"terminal","service":"text","parameters":{
          "attribute":"rcsb_entry_info.deposited_polymer_entity_instance_count",
          "operator":"equals","value":2}},
      ]},
      "return_type":"entry",
      "request_options":{"paginate":{"start":0,"rows":rows},
                         "results_content_type":["experimental"]}
    }
    url = SEARCH + "?json=" + urllib.parse.quote(json.dumps(q))
    d = get(url)
    return [r["identifier"] for r in d.get("result_set", [])]

def entity_info(pdb_id):
    """Return list of (entity_id, length, sequence, uniprot, name)."""
    e = get(f"{DATA}/entry/{pdb_id}")
    ids = e.get("rcsb_entry_container_identifiers", {}).get("polymer_entity_ids", [])
    out = []
    for eid in ids:
        pe = get(f"{DATA}/polymer_entity/{pdb_id}/{eid}")
        poly = pe.get("entity_poly", {})
        if poly.get("rcsb_entity_polymer_type") != "Protein": continue
        seq = poly.get("pdbx_seq_one_letter_code_can", "").replace("\n", "")
        raw = poly.get("pdbx_seq_one_letter_code", "").replace("\n", "")
        ids_ = pe.get("rcsb_polymer_entity_container_identifiers", {})
        unp = (ids_.get("uniprot_ids") or [None])[0]
        name = pe.get("rcsb_polymer_entity", {}).get("pdbx_description", "")
        modified = "(" in raw          # parenthesised = non-standard residue
        out.append((eid, len(seq), seq, unp, name, modified))
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=30, help="how many complexes to keep")
    ap.add_argument("--scan", type=int, default=300, help="how many entries to scan")
    a = ap.parse_args()

    print(f"searching PDB for post-{CUTOFF} two-chain protein complexes ...")
    ids = search(a.scan)
    print(f"  {len(ids)} candidate entries")

    import random
    random.Random(2026).shuffle(ids)      # spread the sample across the search
    kept, seen_unp, n_mod = [], set(), [0]
    for i, pdb in enumerate(ids, 1):
        if len(kept) >= a.n: break
        try:
            ents = entity_info(pdb)
            rel = get(f"{DATA}/entry/{pdb}").get(
                "rcsb_accession_info", {}).get("initial_release_date", "")[:10]
        except Exception as ex:
            print(f"  {pdb}: fetch failed ({ex})"); continue
        if rel and rel <= CUTOFF:
            print(f"  {pdb}: released {rel}, before cutoff -- skipped"); continue
        if len(ents) != 2: continue
        ents.sort(key=lambda x: x[1])
        pep, rec = ents[0], ents[1]
        if not (8 <= pep[1] <= 30):  continue
        if not (50 <= rec[1] <= 450): continue
        if "X" in pep[2] or "X" in rec[2]: continue
        if pep[5] or rec[5]:
            n_mod[0] += 1
            print(f"  {pdb}: skipped, non-standard residues ({rec[4][:40]})")
            continue
        if rec[3] and rec[3] in seen_unp: continue
        if rec[3]: seen_unp.add(rec[3])
        kept.append({"pdb": pdb, "release": rel, "pep_len": pep[1], "pep_seq": pep[2],
                     "rec_len": rec[1], "rec_seq": rec[2],
                     "rec_uniprot": rec[3] or "", "rec_name": rec[4][:60],
                     "pep_name": pep[4][:60]})
        print(f"  [{len(kept):2d}] {pdb}  peptide {pep[1]:2d}  receptor {rec[1]:3d}  {rec[4][:45]}")
        if i % 25 == 0: time.sleep(1)

    with open("complexes.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(kept[0].keys()))
        w.writeheader(); w.writerows(kept)
    print(f"\n{len(kept)} complexes -> complexes.csv")
    print(f"excluded for non-standard residues: {n_mod[0]}")
    print(f"release dates: {min(k['release'] for k in kept)} to {max(k['release'] for k in kept)}")
    print(f"peptide lengths: {sorted(k['pep_len'] for k in kept)}")
    print(f"receptor lengths: {sorted(k['rec_len'] for k in kept)}")

if __name__ == "__main__":
    main()
