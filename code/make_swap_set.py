#!/usr/bin/env python3
"""
Build the swapped-receptor decoy arm.

Each held-out receptor is paired with a peptide from a *different* complex,
chosen so that the two complexes' receptors share no UniProt accession and no
Pfam/InterPro family, and so that the two peptides are of similar length.  The
result is a decoy that is much harder than a composition-matched shuffle: the
peptide is a real peptide that binds something, just not this receptor.

The assignment is a perfect matching on the bipartite graph of allowed
(receptor, donor peptide) pairs, found with Kuhn's algorithm over a seeded
shuffle of each receptor's candidate list.  A perfect matching is guaranteed to
be a derangement because self-pairs are excluded from the graph.

  python3 make_swap_set.py                  # writes swap_pairs.csv + job JSONs
  python3 make_swap_set.py --max-delta 8    # looser length matching

Reads   benchmark/holdout_entities.csv
Writes  benchmark/swap_pairs.csv
        jobs/swap_part1.json ... (at most --per-part jobs each)
"""
import argparse, csv, json, os, random, sys

SEED = 2026
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
MAX_IDENTITY = 0.34          # same bar the scrambled decoys had to clear


def identity(a, b):
    """Best ungapped overlap identity, as a fraction of the shorter peptide."""
    if len(a) > len(b):
        a, b = b, a
    best = 0
    for off in range(len(b) - len(a) + 1):
        m = sum(1 for x, y in zip(a, b[off:]) if x == y)
        best = max(best, m)
    return best / len(a) if a else 0.0


def families(row):
    f = row.get("rec_families", "")
    return set(x for x in f.split(";") if x)


def allowed(rec, donor, max_delta):
    """May `donor`'s peptide be given to `rec`'s receptor?"""
    if rec["pdb"] == donor["pdb"]:
        return False, "self"
    if rec["rec_uniprot"] and rec["rec_uniprot"] == donor["rec_uniprot"]:
        return False, "same UniProt"
    fa, fb = families(rec), families(donor)
    if fa & fb:
        return False, "shared family"
    if abs(int(rec["pep_len"]) - int(donor["pep_len"])) > max_delta:
        return False, "length"
    if identity(rec["pep_seq"], donor["pep_seq"]) > MAX_IDENTITY:
        return False, "identity"
    return True, ""


def match(adj, n):
    """Kuhn's algorithm. adj[i] = list of donor indices allowed for receptor i."""
    donor_of = [-1] * n        # donor index -> receptor index
    def try_assign(i, seen):
        for j in adj[i]:
            if seen[j]:
                continue
            seen[j] = True
            if donor_of[j] == -1 or try_assign(donor_of[j], seen):
                donor_of[j] = i
                return True
        return False
    paired = 0
    for i in range(n):
        if try_assign(i, [False] * n):
            paired += 1
    if paired < n:
        return None
    out = [-1] * n
    for j, i in enumerate(donor_of):
        out[i] = j
    return out


def build(rows, max_delta, rng):
    n = len(rows)
    adj, reasons = [], {}
    for i, rec in enumerate(rows):
        cand = []
        for j, donor in enumerate(rows):
            ok, why = allowed(rec, donor, max_delta)
            if ok:
                cand.append(j)
            else:
                reasons[why] = reasons.get(why, 0) + 1
        rng.shuffle(cand)
        adj.append(cand)
    empties = [rows[i]["pdb"] for i, c in enumerate(adj) if not c]
    return match(adj, n), adj, empties, reasons


def job(name, rec_seq, pep_seq):
    return {
        "name": name,
        "modelSeeds": ["2026"],
        "sequences": [
            {"proteinChain": {"sequence": rec_seq, "count": 1,
                              "useStructureTemplate": False}},
            {"proteinChain": {"sequence": pep_seq, "count": 1,
                              "useStructureTemplate": False}},
        ],
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-delta", type=int, default=5,
                    help="largest allowed peptide length difference within a pair")
    ap.add_argument("--per-part", type=int, default=28,
                    help="jobs per output file (AlphaFold Server daily quota is 30)")
    a = ap.parse_args()

    src = os.path.join(REPO, "benchmark", "holdout_entities.csv")
    rows = list(csv.DictReader(open(src)))
    print(f"{len(rows)} held-out complexes from {os.path.basename(src)}")

    rng = random.Random(SEED)
    delta = a.max_delta
    while True:
        assign, adj, empties, reasons = build(rows, delta, rng)
        sizes = [len(c) for c in adj]
        print(f"max length delta {delta}: candidates per receptor "
              f"min {min(sizes)} median {sorted(sizes)[len(sizes)//2]} max {max(sizes)}")
        if assign is not None:
            break
        if empties:
            print(f"  no candidate at all for: {', '.join(empties)}")
        print("  no perfect matching; relaxing length constraint")
        delta += 3
        if delta > 30:
            sys.exit("no assignment possible even with the length constraint removed")

    print(f"\nassignment found at max length delta {delta}")

    out, idents = [], []
    for i, rec in enumerate(rows):
        donor = rows[assign[i]]
        idn = identity(rec["pep_seq"], donor["pep_seq"])
        idents.append(idn)
        out.append({
            "pdb": rec["pdb"],
            "job": f"B4_{rec['pdb']}_swap",
            "rec_name": rec["rec_name"],
            "rec_uniprot": rec["rec_uniprot"],
            "rec_len": rec["rec_len"],
            "real_pep_seq": rec["pep_seq"],
            "real_pep_len": rec["pep_len"],
            "donor_pdb": donor["pdb"],
            "donor_pep_seq": donor["pep_seq"],
            "donor_pep_len": donor["pep_len"],
            "donor_pep_name": donor["pep_name"],
            "donor_rec_name": donor["rec_name"],
            "len_delta": abs(int(rec["pep_len"]) - int(donor["pep_len"])),
            "identity_to_real": round(idn, 3),
        })

    dst = os.path.join(REPO, "benchmark", "swap_pairs.csv")
    with open(dst, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0].keys()))
        w.writeheader(); w.writerows(out)
    print(f"wrote {dst}")

    # checks that must hold before any job is submitted
    assert len(set(r["donor_pdb"] for r in out)) == len(out), "a peptide was reused"
    assert all(r["pdb"] != r["donor_pdb"] for r in out), "a receptor kept its own peptide"
    assert max(idents) <= MAX_IDENTITY, "a swapped peptide is too similar to the real one"
    print(f"checks passed: derangement, every peptide used once, "
          f"max identity to real {max(idents):.3f}")
    print(f"length deltas: max {max(r['len_delta'] for r in out)}, "
          f"mean {sum(r['len_delta'] for r in out)/len(out):.1f}")

    jobs = [job(r["job"], rows[i]["rec_seq"], r["donor_pep_seq"])
            for i, r in enumerate(out)]
    os.makedirs(os.path.join(REPO, "jobs"), exist_ok=True)
    for p in range(0, len(jobs), a.per_part):
        part = p // a.per_part + 1
        path = os.path.join(REPO, "jobs", f"swap_part{part}.json")
        with open(path, "w") as f:
            json.dump(jobs[p:p + a.per_part], f, indent=1)
        print(f"wrote {path}  ({len(jobs[p:p + a.per_part])} jobs)")


if __name__ == "__main__":
    main()
