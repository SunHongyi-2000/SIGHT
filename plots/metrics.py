"""Reconstruct plot statistics from de-identified, phenotype-level hit counts."""

import csv
from collections import defaultdict
from statistics import median, mean

DATABASES = ("CTD", "DisGeNET")
BENCHMARK_K = (10, 25, 50, 100, 200, 500)
ABLATION_K = (50, 100, 200)
ABLATION_LABELS = (
    "Single-phenotype model",
    "Human-only model 1",
    "Human-only model 2",
    "node2vec + RWR",
    "PPI only in ranking",
    "No PPI at either stage",
)
METHODS = ("MAGMA", "GWAB", "REGENT", "HerGePred", "HumanNet", "ToppGene", "RWRH", "SIGHT")
ECZEMA = "20002_1452"


def records(directory, name):
    with (directory / (name + ".csv")).open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            for field in ("hits", "nref", "run", "k"):
                if field in row:
                    row[field] = int(row[field])
            assert row["db"] in DATABASES and 0 <= row["hits"] <= row["k"]
            yield row


def write(directory, name, rows):
    with (directory / (name + ".csv")).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def pair_counts(pairs):
    """Numbers of wins, ties and losses, relative to the first member of each pair."""
    diff = [a - b for a, b in pairs]
    assert len(diff) == 58
    return sum(x > 0 for x in diff), diff.count(0), sum(x < 0 for x in diff)


def benchmark(source, target):
    reference, hits = {}, {}
    recall = defaultdict(dict)
    for r in records(source, "benchmark"):
        db, k, trait, m = r["db"], r["k"], r["trait"], r["method"]
        assert k in BENCHMARK_K and m in METHODS
        n = reference.setdefault((db, trait), r["nref"])
        assert n == r["nref"] and n > 0
        assert (db, k, trait, m) not in hits
        hits[db, k, trait, m] = r["hits"]
        recall[db, k, m][trait] = r["hits"] / n
    traits = {t for _, t in reference}
    assert len(hits) == 5568 and len(traits) == 58 and len(reference) == 116
    medians, pairs = [], []
    for db in DATABASES:
        for k in BENCHMARK_K:
            scores = {m: median(recall[db, k, m].values()) for m in METHODS}
            medians.append(dict(database=db, top_k=k, **scores))
            sight = recall[db, k, "SIGHT"]
            for m in ("RWRH", "ToppGene"):
                w, t, losses = pair_counts((sight[a], recall[db, k, m][a]) for a in traits)
                pairs.append(dict(database=db, top_k=k, other=m, wins=w, ties=t, losses=losses))
    write(target, "benchmark_medians", medians)
    write(target, "benchmark_pairs", pairs)
    return reference, hits, recall, medians, pairs


def ablation_tables(source, target, reference, hits):
    """Use the single original SIGHT baseline in all 36 comparisons."""
    obs, comparison = defaultdict(list), {}
    summary = []
    for row in records(source, "ablations"):
        db, k, trait, panel = row["db"], row["k"], row["trait"], row["panel"]
        assert k in ABLATION_K and panel in tuple("abcdef")
        assert (db, k, trait, panel) not in comparison
        comparison[db, k, trait, panel] = row["hits"]
        original = hits[db, k, trait, "SIGHT"]
        index = ("abcdef".index(panel), DATABASES.index(db), k)
        obs[index].append((trait, reference[db, trait], original, row["hits"]))
    assert len(obs) == 36 and len(comparison) == 2088
    for (j, d, k), rows in sorted(obs.items()):
        rows.sort()
        w, t, losses = pair_counts((x, y) for _, n, x, y in rows)
        summary.append(
            dict(
                panel="abcdef"[j],
                comparator=ABLATION_LABELS[j],
                database=DATABASES[d],
                top_k=k,
                sight_mean_recall_pct=round(mean(100 * x / n for _, n, x, y in rows), 6),
                comparator_mean_recall_pct=round(mean(100 * y / n for _, n, x, y in rows), 6),
                sight_higher=w,
                ties=t,
                comparator_higher=losses,
                n=len(rows),
            )
        )
    write(target, "ablation_summary", summary)
    return comparison, obs, summary


def case_study(source, hits, comparison):
    """Match every shared cutoff with the primary benchmark and human-only counts."""
    series = defaultdict(list)
    for row in records(source, "eczema"):
        db, m, k, n = row["db"], row["method"], row["k"], row["hits"]
        assert m in METHODS + ("ppi1", "ppi2")
        if k in BENCHMARK_K and m in METHODS:
            assert n == hits[db, k, ECZEMA, m]
        if k in ABLATION_K and m in ("ppi1", "ppi2"):
            panel = {"ppi1": "b", "ppi2": "c"}[m]
            assert n == comparison[db, k, ECZEMA, panel]
        series[db, m].append((k, n))
    assert len(series) == 20
    for values in series.values():
        values.sort()
        assert [k for k, _ in values] == list(range(1, 201))
    return series


def sensitivity(source, reference, hits):
    result = defaultdict(list)
    selections = {(b, k, t, "default"): n for (b, k, t, m), n in hits.items() if m == "SIGHT"}
    for row in records(source, "sensitivity"):
        key = (row["db"], row["k"], row["trait"], row["setting"])
        assert row["setting"] in ("p0.001", "p0.00001", "seeds25", "seeds100", "seeds200")
        assert key not in selections and row["k"] in BENCHMARK_K
        selections[key] = row["hits"]
    assert len(selections) == 4176
    for (b, k, t, level), n in selections.items():
        result[b, "precision", k, level].append(n / k)
        result[b, "recall", k, level].append(n / reference[b, t])
    return result


def seed_tables(source, target, hits):
    observations, labels = defaultdict(dict), {}
    for r in records(source, "runs"):
        key = (r["db"], r["k"], r["trait"])
        assert r["k"] in ABLATION_K and r["run"] in range(1, 11)
        assert r["run"] not in observations[key]
        observations[key][r["run"]] = r["hits"]
        assert labels.setdefault(r["trait"], r["label"]) == r["label"]
    assert len(labels) == 58 and len(observations) == 348
    aggregates = {key: hits[key + ("SIGHT",)] for key in observations}
    stats, detail, medians = {}, [], []
    for db in DATABASES:
        for k in ABLATION_K:
            keys = [(db, k, t) for t in labels]
            m = pair_counts((aggregates[u], median(observations[u].values())) for u in keys)
            medians.append(dict(database=db, top_k=k, above=m[0], tied=m[1], below=m[2]))
            for run in range(1, 11):
                w, t, losses = pair_counts((aggregates[u], observations[u][run]) for u in keys)
                stats[db, k, run] = w, t, losses
                detail.append(
                    dict(
                        benchmark=db,
                        top_k=k,
                        run=run,
                        aggregate_higher=w,
                        tied=t,
                        individual_higher=losses,
                        n_phenotypes=58,
                    )
                )
    write(target, "run_comparisons", detail)
    write(target, "run_medians", medians)
    return observations, aggregates, labels, stats, medians


def appendix_table(source, target, reference, hits, comparisons):
    """Equal-weight means across 58 phenotypes for each database, at K = 100."""
    panels = ("single", "ppi1", "ppi2", "node2vec_rwr", "no_walk_ppi_rwr", "no_walk_ppi_dot")
    extra = (
        "unbiased_rwr",
        "unbiased_ht_rwr",
        "no_human_ppi_rwr",
        "no_mouse_ppi_rwr",
        "full_dot",
        "MAGMA_RWR",
    )
    rows = {}
    for (db, trait), n in reference.items():
        for method, key in [("published_SIGHT", "SIGHT"), ("MAGMA", "MAGMA")]:
            rows[method, db, trait] = hits[db, 100, trait, key]
        for letter, model in zip("abcdef", panels):
            rows[model, db, trait] = comparisons[db, 100, trait, letter]
    for r in records(source, "controls"):
        key = r["model"], r["db"], r["trait"]
        assert key not in rows and r["model"] in extra and r["k"] == 100
        rows[key] = r["hits"]
    assert len(rows) == 14 * 2 * 58
    result = []
    for model in ("published_SIGHT", *panels, *extra, "MAGMA"):
        entry = dict(model=model)
        for db in DATABASES:
            pairs = [(rows[model, d, t], n) for (d, t), n in reference.items() if d == db]
            entry[f"{db}_precision_pct"] = f"{mean(x for x, n in pairs):.2f}"
            entry[f"{db}_recall_pct"] = f"{mean(100 * x / n for x, n in pairs):.2f}"
        result.append(entry)
    write(target, "appendix_table_3", result)
    return result
