# SIGHT

**Revisiting the Phenolog Prediction Problem**

SIGHT prioritizes human genes and tests for cross-species phenotype associations. It learns embeddings on a heterogeneous graph of human and mouse genes and phenotypes, refines scores by a random walk with restart (RWR), and aggregates rankings over repeated runs.

## Reproduce the reported statistics

From this directory, run the following with Python 3.11 or 3.12. The first two commands work offline using the standard library. Tests requiring NumPy and SciPy will skip if these packages are unavailable.

~~~sh
python -m unittest discover -s tests -v
python reproduce.py
~~~

This regenerates summary tables from the included counts and fails on a mismatch with the manuscript checks. The default output is **results/**. Use **--out** to select a different location.

To also render the three quantitative main figures and six appendix figures, install the plotting dependency in a clean environment.

~~~sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -r plots/requirements.txt
python reproduce.py --figures
~~~

| Question | Regenerated output under results/ |
| --- | --- |
| Does SIGHT recover more reference genes? | plots/tables/benchmark_medians.csv and benchmark_pairs.csv |
| How do the six comparison models perform? | plots/tables/ablation_summary.csv and appendix_table_3.csv |
| Does aggregation help across runs? | plots/tables/run_medians.csv and run_comparisons.csv |
| Which human and mouse phenotypes meet the enrichment threshold? | phenolog/significant_pairs.csv and summary.json |
| What are the eight example overlaps, adjusted P values and run counts? | phenolog/table_1_and_appendix_4.csv |
| Where are the rendered plots? | plots/pic/ for PDF and plots/svg/ for SVG |

Expected checks include the highest median recall for SIGHT in 11 of 12 database and cutoff combinations, 2,007 enriched SIGHT pairs, and 754 meeting the threshold for SIGHT alone. The 58 traits have equal weight when reporting means. Figures 1 and 2 illustrate the method. Appendix Tables 1 and 2 describe the cohort and method inputs. These are descriptive material.

## What can be repeated?

| Starting point | What this repository provides | Further inputs |
| --- | --- | --- |
| Included counts | Recompute recall, precision, comparisons, hypergeometric tests, multiple-testing adjustment and plots | ReportLab for graphical outputs |
| Normalized rankings | Rebuild the count tables, eczema gene sets, mapping and enrichment from gene lists | Ranked genes from each method, reference lists, orthology and annotations |
| Normalized graph data | Train the full model, both human-only designs, single-phenotype models and CUDA ablations | Study-specific associations and interactions, ordered gene labels, model dependencies |
| Original external sources | [Source links, preprocessing boundaries and open provenance questions](docs/data.md) | Historical releases, mapping settings and external software |

The public tables contain aggregate counts. A successful count replay tests the statistical analysis, not the identity of every predicted gene or the original model fit. The original training random states were not preserved in full. Fresh stochastic training can give different rankings. See [verification](docs/verification.md) for the distinction between the archived and newly trained results.

## Try training without study data

Use a separate Python 3.11 environment. The training dependencies are larger than the optional plotting dependency. For GPU use, install a compatible PyTorch build for the local CUDA environment.

~~~sh
python -m pip install -r training/requirements.txt
python original/smoke.py
python training/build_graph.py --demo --out results/example
python original/train.py --data results/example/data --genes results/example/metadata/gene_names.txt \
  --mode full --epochs 1 --out results/example/fit
~~~

The synthetic example generates two rankings per target, before and after RWR. Use fresh output directories for training.

## Study workflows

1. [Build a typed graph](docs/graph.md) from normalized tables and a gene-level P threshold.
2. [Train and rank](original/README.md) using the portable PyTorch implementation. Use **--top-k 500** for the full model in Figure 3. Run the additional [CUDA experiments](training/README.md) for Figure 4d-f and Appendix Table 3.
3. [Convert runs and comparator lists](docs/inputs.md). Preserve the MAGMA order for tied votes. Score the same MAGMA list against both databases.
4. [Evaluate rankings and recreate the aggregate inputs](docs/replay.md). [Test phenolog enrichment](docs/phenolog.md) using distinct mouse orthologs.
5. [Render plots and tables](plots/README.md) or run **python reproduce.py --figures** with the included counts.

To verify the distributed input tables on Linux, run **sha256sum -c counts.sha256**. No network services, API keys or hard-coded machine paths are required for the aggregate replay.
