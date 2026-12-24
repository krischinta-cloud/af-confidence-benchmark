#!/usr/bin/env python3
"""
How many PDB entries would each relaxation of the search admit?

The round-3 search kept only 6 new complexes from 1,449 candidates, almost all
of them rejected because the shorter chain was not 8-30 residues.  That points
at the query rather than the screen.  This script asks RCSB for the match count
under each variant.  It fetches no entries, so it costs one request per row and
runs in seconds.

  python3 code/count_candidates.py
"""
import json, urllib.parse, urllib.request, time

SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
CUTOFF = "2021-09-30"


def term(attr, op, val):
    return {"type": "terminal", "service": "text",
            "parameters": {"attribute": attr, "operator": op, "value": val}}


def count(nodes):
    q = {"query": {"type": "group", "logical_operator": "and", "nodes": nodes},
         "return_type": "entry",
         "request_options": {"paginate": {"start": 0, "rows": 1},
                             "results_content_type": ["experimental"]}}
    url = SEARCH + "?json=" + urllib.parse.quote(json.dumps(q))
    with urllib.request.urlopen(url, timeout=30) as r:
        return json.load(r).get("total_count", 0)


released = term("rcsb_accession_info.initial_release_date", "greater", CUTOFF)
two_prot = term("rcsb_entry_info.polymer_entity_count_protein", "equals", 2)
no_na    = term("rcsb_entry_info.polymer_entity_count_nucleic_acid", "equals", 0)
two_inst = term("rcsb_entry_info.deposited_polymer_entity_instance_count", "equals", 2)


def res(x):
    return term("rcsb_entry_info.resolution_combined", "less_or_equal", x)


variants = [
    ("current (2 chains deposited, <=3.0 A)",      [released, two_prot, no_na, res(3.0), two_inst]),
    ("allow more than one copy deposited",         [released, two_prot, no_na, res(3.0)]),
    ("  + resolution <=3.5 A",                     [released, two_prot, no_na, res(3.5)]),
    ("  + resolution <=4.0 A",                     [released, two_prot, no_na, res(4.0)]),
    ("allow nucleic acid present, <=3.5 A",        [released, two_prot, res(3.5)]),
]

print(f"entries released after {CUTOFF}, two protein entities\n")
for label, nodes in variants:
    try:
        n = count(nodes)
        print(f"  {label:42s} {n:7,d}")
    except Exception as e:
        print(f"  {label:42s} FAILED {type(e).__name__}")
    time.sleep(0.4)

print("\nThe round-3 run kept 6 complexes from 1,449 examined (0.41%).")
print("Multiply a count by that rate for a rough yield, but note the rate")
print("should rise once multi-copy crystals are allowed in, because those")
print("were being discarded for a reason unrelated to peptide length.")
