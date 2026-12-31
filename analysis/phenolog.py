"""Test enrichment of mouse phenotypes among orthologs of ranked human genes."""

import argparse
import csv
import gzip
import json
import math
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

METHODS = ("SIGHT", "MAGMA", "H1", "H2")
OBESITY = ("E66", "MP:0002739")
# Reported checkpoints only. Never consulted in selection or enrichment scoring.
# (human ID, MP) -> overlap, mapped orthologs, adjusted P, restricted P, runs
PAPER = {
    ("20002_1452", "MP:0003009"): (18, 92, 5.38e-13, 4.68e-13, 10),
    ("K80", "MP:0001547"): (10, 101, 3.35e-5, 3.82e-5, 8),
    ("J33", "MP:0002144"): (10, 99, 4.53e-5, 4.26e-5, 4),
    ("G43", "MP:0001473"): (10, 86, 2.21e-4, 2.41e-4, 3),
    ("20002_1111", "MP:0008721"): (7, 92, 2.22e-4, 2.63e-4, 6),
    ("20002_1309", "MP:0008395"): (6, 100, 5.95e-4, 5.44e-4, 4),
    ("K50", "MP:0000220"): (11, 93, 9.00e-4, 9.78e-4, 4),
    OBESITY: (4, 60, 0.0191, 0.0170, 1),
}


@lru_cache(maxsize=100_000)
def upper_tail(N, M, n, k):
    """P(X >= k). Use exact integer counts until the final division."""
    if not (0 <= M <= N and 0 <= n <= N):
        raise ValueError("Invalid sizes for the hypergeometric distribution")
    lo, hi = max(0, n + M - N), min(n, M)
    if k <= lo:
        return 1.0
    if k > hi:
        return 0.0
    total = math.comb(N, n)
    # Shorter summation with no floating-point cancellation.
    lower = k - lo < hi - k + 1
    terms = range(lo, k) if lower else range(k, hi + 1)
    count = sum(math.comb(M, i) * math.comb(N - M, n - i) for i in terms)
    return (total - count if lower else count) / total


def aggregate(runs, magma_position, cutoff):
    """Vote at a fixed cutoff, breaking ties by increasing MAGMA rank."""
    if not runs or cutoff < 1 or len(magma_position) < cutoff:
        raise ValueError("Missing runs or invalid cutoff")
    votes = Counter()
    for run in runs:
        genes = run[:cutoff]
        if len(genes) != cutoff or len(set(genes)) != cutoff:
            raise ValueError("Each run must supply K distinct leading genes")
        if any(g not in magma_position for g in genes):
            raise ValueError("A ranked gene is absent from the MAGMA universe")
        votes.update(genes)
    return sorted(votes, key=lambda g: (-votes[g], magma_position[g]))[:cutoff]


def read_graph(folder):
    mouse = set((folder / "mouse_genes.txt").read_text(encoding="utf-8").splitlines())
    if not mouse or "" in mouse:
        raise ValueError("Invalid background genes")
    links, terms = defaultdict(set), {}
    with (folder / "ortholog.tsv").open(encoding="utf-8") as f:
        for line in f:
            human, gene = line.rstrip("\n").split("\t")
            if gene not in mouse or not human:
                raise ValueError("Invalid ortholog pair")
            links[human].add(gene)
    with (folder / "annotations.tsv").open(encoding="utf-8") as f:
        for line in f:
            mp, *genes = line.rstrip("\n").split("\t")
            if not mp or mp in terms or not set(genes) <= mouse:
                raise ValueError(f"Duplicate or invalid annotation row for {mp}")
            terms[mp] = set(genes)
    if not terms or not links:
        raise ValueError("Missing annotations or orthologs")
    return mouse, links, terms


def map_genes(genes, links):
    return {gene for human in genes for gene in links.get(human, ())}


def contributor_ranks(rankings, magma_position, links, annotation):
    """Return one-based SIGHT, H1, H2 and full MAGMA ranks in SIGHT order."""
    ranks = {
        m: {gene: rank for rank, gene in enumerate(rankings[m], 1)} for m in ("SIGHT", "H1", "H2")
    }
    return {
        gene: (rank, ranks["H1"].get(gene), ranks["H2"].get(gene), magma_position[gene] + 1)
        for gene, rank in ranks["SIGHT"].items()
        if links.get(gene, set()) & annotation
    }


def score(genes, links, annotation, background_size, ntests):
    """Score one term and report the contributing human symbols in rank order."""
    chosen = map_genes(genes, links)
    overlap = chosen & annotation
    human = [g for g in genes if links.get(g)]
    contributors = [g for g in human if links[g] & overlap]
    p = upper_tail(background_size, len(annotation), len(chosen), len(overlap))
    return {
        "N": background_size,
        "M": len(annotation),
        "n": len(chosen),
        "k": len(overlap),
        "p": p,
        "adjusted_p": min(1.0, p * ntests),
        "mapped_humans": len(human),
        "contributors": " ".join(contributors),
    }


def significant_terms(genes, links, reverse, terms, N):
    """Zero-hit terms have P=1 and remain in the Bonferroni denominator."""
    chosen = map_genes(genes, links)
    counts = Counter(mp for g in chosen for mp in reverse.get(g, ()))
    return {
        mp
        for mp, k in counts.items()
        if upper_tail(N, len(terms[mp]), len(chosen), k) * len(terms) < 0.05
    }


def paper_check(summary, examples):
    if summary["traits"] != 58 or summary["runs"] != 10 or summary["cutoff"] != 100:
        raise ValueError("Expected 58 traits, ten runs and a cutoff of 100")
    if (
        summary["human_genes"],
        summary["mouse_genes"],
        summary["eligible_mouse_genes"],
        summary["terms"],
    ) != (18936, 13012, 12692, 10221):
        raise ValueError("Human or mouse background differs from the manuscript")
    if summary["significant_pairs"] != dict(SIGHT=2007, MAGMA=23, H1=1180, H2=1529):
        raise ValueError("Unexpected number of significant phenotype pairs")
    if summary["sight_only"] != 754:
        raise ValueError("Unexpected number of pairs exclusive to SIGHT")
    if set(examples) != set(PAPER):
        raise ValueError("Missing example trait or MP identifier")
    for key, (k, n, p, q, runs) in PAPER.items():
        row = examples[key]
        if (row["k"], row["n"], row["passing_runs"]) != (k, n, runs):
            raise ValueError(f"Unexpected overlap or individual-run count for {key}")
        for raw, expected in [(row["adjusted_p"], p), (row["restricted_p"], q)]:
            if float(f"{raw:.3g}") != expected:
                raise ValueError(f"Adjusted P differs from the table for {key}")
        if not row["controls_above_threshold"]:
            raise ValueError(f"A comparator passes or ties the threshold for {key}")
    obesity = examples[OBESITY]
    if (obesity["mapped_humans"], obesity["M"], obesity["restricted_M"]) != (58, 20, 19):
        raise ValueError("Obesity background counts differ from the manuscript")
    if (obesity["RTP1_rank"], obesity["PTEN_rank"], obesity["PTEN_in_H1_or_H2"]) != (33, 85, False):
        raise ValueError("Obesity gene rankings differ from the manuscript")
    if set(obesity["contributors"].split()) != {"RTP1", "OR8A1", "OR51E2", "PTEN"}:
        raise ValueError("Obesity contributors differ from the manuscript")


def analyze(folder, out, cutoff=100, check_paper=False):
    mouse, links, terms = read_graph(folder)
    reverse = defaultdict(list)
    for mp, genes in terms.items():
        for g in genes:
            reverse[g].append(mp)
    out.mkdir(parents=True, exist_ok=True)
    totals = dict.fromkeys(METHODS, 0)
    traits, examples = set(), {}
    obesity_ranks = None
    universe, eligible, nruns = None, None, None
    exclusive = 0
    fields = [
        "trait",
        "mp",
        "method",
        "N",
        "M",
        "n",
        "k",
        "p",
        "adjusted_p",
        "mapped_humans",
        "contributors",
        "sight_only",
    ]
    with (
        gzip.open(folder / "rankings.jsonl.gz", "rt", encoding="utf-8") as data,
        (out / "pairs.tsv").open("w", newline="", encoding="utf-8") as f,
    ):
        writer = csv.DictWriter(f, fields, dialect="excel-tab", lineterminator="\n")
        writer.writeheader()
        for line in data:
            row = json.loads(line)
            trait = row["trait"]
            if not trait or trait in traits:
                raise ValueError(f"Duplicate or missing trait ID {trait}")
            traits.add(trait)
            pos = {gene: j for j, gene in enumerate(row["MAGMA"])}
            if universe is None:
                universe = set(pos)
                eligible = map_genes(universe, links)
                nruns = len(row["SIGHT"])
            if len(pos) != len(row["MAGMA"]) or pos.keys() != universe:
                raise ValueError(f"Missing or repeated MAGMA gene for {trait}")
            rankings = {"MAGMA": row["MAGMA"][:cutoff]}
            for method in ("SIGHT", "H1", "H2"):
                if len(row[method]) != nruns:
                    raise ValueError(f"Inconsistent run counts for {trait}")
                rankings[method] = aggregate(row[method], pos, cutoff)
            if trait == OBESITY[0] and OBESITY[1] in terms:
                obesity_ranks = contributor_ranks(rankings, pos, links, terms[OBESITY[1]])
            hits = {}
            for method in METHODS:
                hits[method] = significant_terms(
                    rankings[method], links, reverse, terms, len(mouse)
                )
                totals[method] += len(hits[method])
            only = hits["SIGHT"].difference(hits["MAGMA"], hits["H1"], hits["H2"])
            exclusive += len(only)
            selected = {mp for t, mp in PAPER if t == trait and mp in terms}
            for mp in sorted(set.union(*hits.values()) | selected):
                scores = {}
                for method in METHODS:
                    scores[method] = score(
                        rankings[method], links, terms[mp], len(mouse), len(terms)
                    )
                    writer.writerow(
                        dict(
                            trait=trait,
                            mp=mp,
                            method=method,
                            sight_only=int(mp in only),
                            **scores[method],
                        )
                    )
                if mp in selected:
                    restricted = {
                        m: score(
                            rankings[m], links, terms[mp] & eligible, len(eligible), len(terms)
                        )
                        for m in METHODS
                    }
                    runs = sum(
                        score(run[:cutoff], links, terms[mp], len(mouse), len(terms))["adjusted_p"]
                        < 0.05
                        for run in row["SIGHT"]
                    )
                    entry = dict(
                        trait=trait,
                        mp=mp,
                        **scores["SIGHT"],
                        restricted_M=restricted["SIGHT"]["M"],
                        restricted_p=restricted["SIGHT"]["adjusted_p"],
                        passing_runs=runs,
                    )
                    for method in METHODS[1:]:
                        entry[method + "_p"] = scores[method]["adjusted_p"]
                        entry[method + "_restricted_p"] = restricted[method]["adjusted_p"]
                    entry["controls_above_threshold"] = all(
                        group[m]["adjusted_p"] > 0.05
                        for group in (scores, restricted)
                        for m in METHODS[1:]
                    )
                    for gene in ("RTP1", "PTEN"):
                        top = rankings["SIGHT"]
                        entry[gene + "_rank"] = top.index(gene) + 1 if gene in top else ""
                    entry["PTEN_in_H1_or_H2"] = any(
                        "PTEN" in rankings[method] for method in ("H1", "H2")
                    )
                    examples[trait, mp] = entry
    if not traits:
        raise ValueError("No ranked traits")
    if examples:
        with (out / "examples.tsv").open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(
                f, next(iter(examples.values())).keys(), dialect="excel-tab", lineterminator="\n"
            )
            writer.writeheader()
            writer.writerows(examples[key] for key in PAPER if key in examples)
    summary = dict(
        traits=len(traits),
        cutoff=cutoff,
        runs=nruns,
        human_genes=len(universe),
        mouse_genes=len(mouse),
        eligible_mouse_genes=len(eligible),
        terms=len(terms),
        significant_pairs=totals,
        sight_only=exclusive,
    )
    if check_paper:
        paper_check(summary, examples)
        if obesity_ranks != {
            "RTP1": (33, 33, 11, 10231),
            "OR8A1": (62, 66, None, 13529),
            "OR51E2": (83, 53, 41, 15798),
            "PTEN": (85, None, None, 18218),
        }:
            raise ValueError("Contributor ranks differ from Supplementary Table S7")
    if obesity_ranks is not None:
        with (out / "supplementary_table_s7.tsv").open("w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f, dialect="excel-tab", lineterminator="\n")
            writer.writerow(["gene", "SIGHT_rank", "H1_rank", "H2_rank", "MAGMA_rank"])
            writer.writerows((gene, *ranks) for gene, ranks in obesity_ranks.items())
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--cutoff", type=int, default=100)
    p.add_argument(
        "--check-paper",
        action="store_true",
        help="Check summary counts and the eight examples against the paper",
    )
    args = p.parse_args()
    print(json.dumps(analyze(args.input, args.out, args.cutoff, args.check_paper), indent=2))


if __name__ == "__main__":
    main()
