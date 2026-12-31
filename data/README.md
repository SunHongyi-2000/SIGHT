# SIGHT study data

Run these commands from the repository root with Python 3.11 or 3.12. A normal clone includes the three archives. Extract only the packages you need. They use separate directories under `sight-data/`. Use a fresh output directory for each run.

[SHA256SUMS](SHA256SUMS) covers the three archives. On Linux, run `(cd data && sha256sum -c SHA256SUMS)`. On macOS, use `(cd data && shasum -a 256 -c SHA256SUMS)`. Each archive also includes an internal file manifest, source acknowledgments and instructions.

## Phenolog analysis

[SIGHT-phenolog-v1.zip](SIGHT-phenolog-v1.zip) includes all inputs for the enrichment analysis. No GPU, CTD or DisGeNET access is required.

~~~sh
unzip data/SIGHT-phenolog-v1.zip
python analysis/phenolog.py --input sight-data/phenolog --out results/from_genes --check-paper
~~~

The command verifies the enrichment results from ranked genes, including all eight examples in Table 1 and Supplementary Table S6. `supplementary_table_s7.tsv` contains the four contributor ranks for obesity. The archive includes MAGMA rank order. Gene-level P values require the original E66 MAGMA results. See [analysis details](../docs/phenolog.md).

## Benchmark rankings

[SIGHT-benchmark-v1.zip](SIGHT-benchmark-v1.zip) contains rankings, 81 additional experiment tables and the eczema seed and neighborhood inputs. To reproduce the figures and statistics from the included counts, run `python reproduce.py` from the repository root with `--figures` and [ReportLab](../plots/requirements.txt) installed. This route does not require the archive or third-party reference lists.

For a gene-level evaluation, obtain the [CTD and DisGeNET references](../docs/data.md) under the applicable access terms. For each [trait ID](../counts/traits.csv), provide `private/CTD/<ID>.txt` and `private/DisGeNET/<ID>.txt` with one gene symbol per line and no header. Keep these files and the combined reference directory private.

~~~sh
unzip data/SIGHT-benchmark-v1.zip
python sight-data/benchmark/assemble_references.py --references private --out private/combined
python analysis/benchmark.py --inputs private/combined --experiments sight-data/benchmark/experiments --out results/from_rankings
python plots/render.py --data results/from_rankings --out results/from_rankings_plots --tables-only
~~~

Use `--check-paper` on the last two commands only when reproducing the historical reference lists. Changes in releases, disease mappings or filters can affect the results. The last command calculates all 84 mean recalls in Table S4 from hit counts and generates the paired comparisons in Table S5.

## Training graph

[SIGHT-graph-v1.tar.xz](SIGHT-graph-v1.tar.xz) contains the processed heterogeneous graph, node metadata and a script to rebuild the three threshold graphs. To verify construction of the primary graph with NumPy and SciPy installed, run

~~~sh
tar -xJf data/SIGHT-graph-v1.tar.xz
python sight-data/graph/threshold.py --cutoff 1e-4 --out results/graph4
~~~

To check one epoch of single-phenotype training with [training dependencies](../training/requirements.txt) installed, run

~~~sh
python original/train.py --mode single --trait E66 --device cpu --epochs 1 --seed 1 \
  --data sight-data/graph/data --genes sight-data/graph/metadata/gene_names.txt --out results/pilot
~~~

See the extracted `sight-data/graph/README.md` for alternate thresholds and the full model. The [CUDA ablations](../training/README.md) also use the benchmark archive for the MAGMA rankings. Randomness and hardware differences can affect fresh training runs.

## Scope and reuse

The archives contain study outputs and processed inputs. They exclude participant records, raw genotypes, SNP-level GWAS files, model weights and CTD and DisGeNET reference lists. Source-specific terms and attribution are provided in the extracted README files. See the [source list](../docs/data.md) and [verification record](../docs/verification.md) for provenance and limitations.
