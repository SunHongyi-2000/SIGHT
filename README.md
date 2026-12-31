# SIGHT

**Revisiting the Phenolog Prediction Problem**

SIGHT prioritizes human genes and tests for cross-species phenotype associations. It learns embeddings on a heterogeneous graph of human and mouse genes and phenotypes, refines scores by a random walk with restart (RWR), and aggregates rankings over repeated runs.

**Start here.** The repository includes aggregate benchmark counts and enrichment statistics for 58 UK Biobank phenotypes. The commands below reproduce the reported comparisons and nine quantitative figures offline after installation. The [study archives](data/README.md) also support model training and analyses from ranked genes. See [data sources and access](docs/data.md) and the [verification record](docs/verification.md).

## Study data

A normal `git clone` includes all three archives. For individual downloads, use the links below. [Extraction and analysis instructions](data/README.md) cover each package separately.

| Download | Size | Contents |
| --- | ---: | --- |
| [Training graph](https://raw.githubusercontent.com/SunHongyi-2000/SIGHT/main/data/SIGHT-graph-v1.tar.xz) | 68.09 MiB | Typed relations, network matrices, node indices and three MAGMA thresholds |
| [Benchmark rankings](https://raw.githubusercontent.com/SunHongyi-2000/SIGHT/main/data/SIGHT-benchmark-v1.zip) | 11.51 MiB | Rankings for 58 phenotypes, ablation outputs, sensitivity runs and eczema inputs |
| [Phenolog inputs](https://raw.githubusercontent.com/SunHongyi-2000/SIGHT/main/data/SIGHT-phenolog-v1.zip) | 4.61 MiB | Human gene rankings, mouse background, orthology and phenotype annotations |

The phenolog analysis runs with the Python standard library. Re-evaluating benchmark rankings against CTD and DisGeNET requires separate access to those reference lists. The aggregate workflow below runs without those lists or archive extraction.

## Reproduce the reported statistics

From this directory, run the following with Python 3.11 or 3.12. The first two commands work offline using the standard library. Tests requiring NumPy and SciPy will skip if these packages are unavailable.

~~~sh
python -m unittest discover -s tests -v
python reproduce.py
~~~

This regenerates summary tables from the included counts and fails on a mismatch with the manuscript checks. The default output is **results/**. Use **--out** to select a different location.

To also render Figures 3–5 and Supplementary Figures S1–S6, install the plotting dependency in a clean environment.

~~~sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -r plots/requirements.txt
python reproduce.py --figures
~~~

## Find a result in the manuscript

Paths below are relative to `results/`. Use `--figures` for the PDF and SVG files. The [plot guide](plots/README.md) maps each figure to its filename and explains the calculations.

| Manuscript item | What to check | Output or source |
| --- | --- | --- |
| Figure 3 | Recall across eight methods | `plots/tables/benchmark_medians.csv` and `plots/tables/benchmark_pairs.csv` |
| Figure 4 | Six alternatives compared with the same SIGHT ranking | `plots/tables/ablation_summary.csv` |
| Figure 5 | Eczema reference hits at each cutoff | `plots/pic/20002_1452.pdf` and [input counts](plots/data/eczema.csv) |
| Table 1 and Supplementary Table S6 | Eight overlaps, adjusted P values for both backgrounds and individual run counts | `phenolog/table_1_and_s6.csv` |
| Supplementary Tables S1–S3 | Phenotypes, ranking conventions and training schedules | [Trait IDs](counts/traits.csv), [method inputs](docs/inputs.md) and [model settings](original/README.md) |
| Supplementary Table S4 | Mean recall for 14 models at 50, 100 and 200 genes | `plots/tables/supplementary_table_s4.csv` |
| Supplementary Table S5 | Paired recall changes after removing PPI steps and then RWR | `plots/tables/supplementary_table_s5.csv` |
| Supplementary Table S7 | Ranks of the four genes in the obesity example | [Gene-level analysis](docs/phenolog.md) only. MAGMA P values require the original MAGMA output. |
| Supplementary Figures S1–S2 | Sensitivity to the MAGMA threshold and RWR seed count | `plots/pic/hyperth.pdf` and `plots/pic/hyperpara.pdf` |
| Supplementary Figures S3–S6 | Aggregated versus individual runs | `plots/tables/run_medians.csv` and `plots/tables/run_comparisons.csv` |

**Table S4.** The `source` column identifies the 60 mean recalls computed from per-phenotype hit counts. The other 24 come from [archived means](docs/training_comparison.csv) for six controls at 50 and 200 genes. The [ranking-level workflow](docs/replay.md) calculates all 84 from gene lists and reference associations. Table S5 uses the included counts for all comparisons.

Figures 1 and 2 are diagrams of the model. For the complete enrichment results, see `phenolog/significant_pairs.csv` and `phenolog/summary.json`.

## What can be repeated?

| Starting point | What this repository provides | Further inputs |
| --- | --- | --- |
| Included counts | Recompute recall, precision, comparisons, hypergeometric tests, multiple-testing adjustment and plots | ReportLab for graphical outputs |
| Benchmark archive | Rebuild the count tables and eczema gene sets | CTD and DisGeNET reference lists matched to the study |
| Phenolog archive | Compute enrichment and the gene ranks in Table S7 | Original E66 MAGMA output for the separate P value column |
| Training graph | Train the full model, both human-only designs, single-phenotype models and CUDA ablations | Training dependencies and, for CUDA controls, the benchmark archive |
| Original external sources | [Source links, preprocessing boundaries and open provenance questions](docs/data.md) | Historical releases, mapping settings and external software |

The original training random states were not preserved in full. Fresh stochastic training can give different rankings. See [verification](docs/verification.md) for the distinction between the archived and newly trained results.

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

1. [Extract the study graph](data/README.md#training-graph) or [build a typed graph](docs/graph.md) from normalized tables and a gene-level P threshold.
2. [Train and rank](original/README.md) using the portable PyTorch implementation. Use **--top-k 500** for the full model in Figure 3. Run the additional [CUDA experiments](training/README.md) for Figure 4d–f and Supplementary Table S4.
3. [Convert runs and comparator lists](docs/inputs.md). Preserve the MAGMA order for tied votes. Score the same MAGMA list against both databases.
4. [Evaluate rankings and recreate the aggregate inputs](docs/replay.md). [Test phenolog enrichment](docs/phenolog.md) using distinct mouse orthologs.
5. [Render plots and tables](plots/README.md) or run **python reproduce.py --figures** with the included counts.

To verify the distributed input tables on Linux, run **sha256sum -c counts.sha256**. No network services, API keys or hard-coded machine paths are required for the aggregate replay.
