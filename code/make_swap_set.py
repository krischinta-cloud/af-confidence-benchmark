#!/usr/bin/env python3
"""
Build the swapped-receptor decoy arm over the 136 non-redundant complexes.

Each receptor is paired with a peptide from a *different* complex: a real
peptide that binds something, just not this receptor.  That is a much harder
negative than a composition-matched shuffle, which usually binds nothing at
all.  See benchmark/PREREGISTRATION_swap_arm.md, written before any swap job
was scored.

The pool is the 50 held-out complexes that survive the redundancy audit plus
the 86 of the expansion set.  All 136 receptors are mutually non-redundant at
a 4-mer containment below 0.05, which is how they were selected, so the
"different protein family" constraint holds for every possible pairing.

The assignment is a perfect matching found by Kuhn's algorithm over a seeded
shuffle of each receptor's candidate list.  A perfect matching is a derangement
because self-pairs are excluded from the graph.

  python3 code/make_swap_set.py
  python3 code/make_swap_set.py --max-delta 8

Reads   benchmark/redundancy.json
        benchmark/holdout_sequences.json
        benchmark/expansion_complexes.csv
Writes  benchmark/swap_pairs.csv
        jobs/swap_part1.json ...
"""
import argparse, csv, itertools, json, os, random, sys

SEED = 2026
MAX_IDENTITY = 0.34          # same bound the scrambled decoys had to clear
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)


def kmers(s, k):
    return {s[i:i + k] for i in range(len(s) - k + 1)}


def containment(a, b):
    return len(a & b) / min(len(a), len(b)) if a and b else 0.0


def identity(a, b):
    """Best ungapped overlap identity, as a fraction of the shorter peptide."""
    if len(a) > len(b):
        a, b = b, a
    if not a:
        return 0.0
    return max((sum(x == y for x, y in zip(a, b[o:]))
                for o in range(len(b) - len(a) + 1)), default=0) / len(a)


def load():
    red = json.load(open(os.path.join(REPO, "benchmark", "redundancy.json")))
    strict = sorted(set(red["representatives"]) - set(red["leaked"]))
    hseq = json.load(open(os.path.join(REPO, "benchmark", "holdout_sequences.json")))
    exp = list(csv.DictReader(open(os.path.join(REPO, "benchmark",
                                                "expansion_complexes.csv"))))
    C = {}
    for p in strict:
        if p in hseq:
            C[p] = {"pdb": p, "src": "holdout", "pep_seq": hseq[p]["pep_seq"],
                    "rec_seq": hseq[p]["rec_seq"], "rec_name": "",
                    "rec_uniprot": "", "rec_families": ""}
    for r in exp:
        C[r["pdb"]] = {"pdb": r["pdb"], "src": "expansion", "pep_seq": r["pep_seq"],
                       "rec_seq": r["rec_seq"], "rec_name": r["rec_name"],
                       "rec_uniprot": r["rec_uniprot"],
                       "rec_families": r.get("rec_families", "")}
    return C


def match(adj, n):
    """Kuhn's algorithm. adj[i] = donor indices permitted for receptor i."""
    donor = [-1] * n
    def go(i, seen):
        for j in adj[i]:
            if seen[j]:
                continue
            seen[j] = True
            if donor[j] == -1 or go(donor[j], seen):
                donor[j] = i
                return True
        return False
    for i in range(n):
        if not go(i, [False] * n):
            return None
    out = [-1] * n
    for j, i in enumerate(donor):
        out[i] = j
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-delta", type=int, default=5,
                    help="largest allowed peptide length difference within a pair")
    ap.add_argument("--per-part", type=int, default=28)
    a = ap.parse_args()
    sys.setrecursionlimit(5000)

    C = load()
    ids = sorted(C)
    print(f"pooled complexes: {len(ids)}")

    rk = {p: kmers(C[p]["rec_seq"], 4) for p in ids}
    worst = max(containment(rk[x], rk[y]) for x, y in itertools.combinations(ids, 2))
    print(f"worst receptor containment among them: {worst:.4f}")
    if worst >= 0.05:
        print("  WARNING: a receptor pair is above the redundancy limit")

    fam = {p: set(f for f in C[p]["rec_families"].split(";") if f) for p in ids}

    def allowed(i, j, delta):
        if i == j:
            return False
        if C[i]["rec_uniprot"] and C[i]["rec_uniprot"] == C[j]["rec_uniprot"]:
            return False
        if fam[i] & fam[j]:
            return False
        if abs(len(C[i]["pep_seq"]) - len(C[j]["pep_seq"])) > delta:
            return False
        if identity(C[i]["pep_seq"], C[j]["pep_seq"]) > MAX_IDENTITY:
            return False
        return True

    rng = random.Random(SEED)
    delta = a.max_delta
    while True:
        adj = []
        for i in ids:
            cand = [k for k, j in enumerate(ids) if allowed(i, j, delta)]
            rng.shuffle(cand)
            adj.append(cand)
        sizes = [len(c) for c in adj]
        print(f"delta {delta}: candidates per receptor min {min(sizes)} "
              f"median {sorted(sizes)[len(sizes)//2]}")
        assign = match(adj, len(ids))
        if assign:
            break
        print("  no perfect matching; relaxing the length constraint")
        delta += 3
        if delta > 30:
            sys.exit("no assignment possible")

    print(f"\nassignment found at max length delta {delta}")
    out = []
    for i, p in enumerate(ids):
        d = ids[assign[i]]
        out.append({"pdb": p, "job": f"B4_{p}_swap", "source_set": C[p]["src"],
                    "rec_name": C[p]["rec_name"], "rec_len": len(C[p]["rec_seq"]),
                    "real_pep_seq": C[p]["pep_seq"],
                    "real_pep_len": len(C[p]["pep_seq"]),
                    "donor_pdb": d, "donor_pep_seq": C[d]["pep_seq"],
                    "donor_pep_len": len(C[d]["pep_seq"]),
                    "len_delta": abs(len(C[p]["pep_seq"]) - len(C[d]["pep_seq"])),
                    "identity_to_real": round(identity(C[p]["pep_seq"],
                                                       C[d]["pep_seq"]), 3)})

    assert len({r["donor_pdb"] for r in out}) == len(out), "a peptide was reused"
    assert all(r["pdb"] != r["donor_pdb"] for r in out), "a receptor kept its peptide"
    assert max(r["identity_to_real"] for r in out) <= MAX_IDENTITY
    print(f"checks passed: derangement, each peptide used once, "
          f"max identity {max(r['identity_to_real'] for r in out):.3f}, "
          f"max length delta {max(r['len_delta'] for r in out)}")
    print(f"sources: {sum(1 for r in out if r['source_set']=='holdout')} held-out, "
          f"{sum(1 for r in out if r['source_set']=='expansion')} expansion")

    dst = os.path.join(REPO, "benchmark", "swap_pairs.csv")
    with open(dst, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0].keys()))
        w.writeheader(); w.writerows(out)
    print(f"wrote {dst}")

    jobs = [{"name": r["job"], "modelSeeds": ["2026"], "sequences": [
               {"proteinChain": {"sequence": C[r["pdb"]]["rec_seq"], "count": 1,
                                 "useStructureTemplate": False}},
               {"proteinChain": {"sequence": r["donor_pep_seq"], "count": 1,
                                 "useStructureTemplate": False}}]}
            for r in out]
    os.makedirs(os.path.join(REPO, "jobs"), exist_ok=True)
    for p in range(0, len(jobs), a.per_part):
        part = p // a.per_part + 1
        path = os.path.join(REPO, "jobs", f"swap_part{part}.json")
        json.dump(jobs[p:p + a.per_part], open(path, "w"), indent=1)
        print(f"  {path}  ({len(jobs[p:p+a.per_part])} jobs)")
    print(f"\n{len(jobs)} jobs -> about {(len(jobs)+29)//30} days of quota")


if __name__ == "__main__":
    main()
