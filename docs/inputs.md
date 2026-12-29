# Preparing analysis inputs from ranked symbols

[prepare_inputs.py](../analysis/prepare_inputs.py) uses the Python standard
library. It converts model runs, final baseline rankings and normalized
reference lists. It does not rerun external methods, assign disease labels
to references or download databases. Keep the input and output files private
unless the applicable terms permit redistribution.

## Run folders

Supply ten files per mode under `--runs`, from `full/seed01/rwr.tsv` through
`full/seed10/rwr.tsv` and likewise for the other modes. Each file follows
[original/train.py](../original/README.md), with a header beginning with
`trait`, then one row per trait containing its ID and its ordered gene symbols
in separate tab-delimited columns. Use the same trait IDs across all files.

| Folder | Training mode and setting | Minimum ranked positions |
|---|---|---:|
| full | full, main graph, 50 RWR seeds | 500 |
| human1, human2, single | Corresponding graph design, main threshold | 200 |
| th3, th5 | full with graph rebuilt at gene P thresholds 0.001 and 0.00001 respectively | 500 |
| k25, k100, k200 | full on the main graph with 25, 100 or 200 RWR seeds | 500 |

Use `--top-k 500` for all runs requiring 500 positions. The main graph
threshold is 0.0001. Where possible hold embeddings and the run index fixed
when changing the RWR seed count. A fresh model fit can change rankings.

## External lists

All lists are UTF-8 text with one gene symbol per line, no header or blank
lines. Each filename is the exact trait ID followed by `.txt`.

- Under `--baselines`, supply `MAGMA/<trait>.txt` in increasing gene P order.
  Preserve the order of tied genes. Each list must cover the same complete
  universe of human genes.
- For the full benchmark, also supply ranked lists in folders named
  `HerGePred`, `REGENT`, `GWAB`, `RWRH`, `HumanNet` and `ToppGene`. Provide
  the final evaluation order, including any prepended guide symbols. The
  paper used all genes with MAGMA P below 0.0001 for the ToppGene prefix
  and at most the first 200 for HumanNet, in MAGMA order. The adapter keeps
  repeated positions and reads the first 500 positions per method.
- Under `--references`, supply `CTD/<trait>.txt` and
  `DisGeNET/<trait>.txt`. Use the intended disease mapping and evidence
  filters before conversion. The benchmark divides hits by the number of
  supplied reference rows for recall, so preserve the original row convention.
- Optional `--neighbors` accepts one file listing STAT3 human PPI neighbors.
  This also requires `full/seedNN/dot.tsv` for the ten runs. The adapter takes
  the first 50 embedding-ranked genes for the eczema trait from each file.
  Include this option to check the paper's STAT3 seed and neighbor counts.

## Conversion and evaluation

The full conversion expects the study's 58 traits and 18,936 human genes.
Use a new output directory. Discard partial outputs after a failed conversion.

```sh
python analysis/prepare_inputs.py --runs results/original --baselines data/baselines \
  --references data/references --neighbors data/stat3_neighbors.txt --out data/analysis
python analysis/benchmark.py --inputs data/analysis --experiments results/experiments \
  --out results/benchmark
```

The converter writes `rankings.tsv.gz`, `references.tsv`, optional `eczema.tsv`
and `rankings.jsonl.gz`. Additional ablation rankings under `--experiments`
are read directly by the benchmark. Supply the separate CUDA training outputs
and the no-embedding control there. No experimental scores are derived
from figure coordinates. Reserve `--check-paper` for the archived rankings.

For phenolog analysis alone, only full, human1, human2 and MAGMA are needed.
This mode reads the first 100 model positions and supports other trait sets.
Run this command instead of the full conversion if references and controls
are unavailable.

```sh
python analysis/prepare_inputs.py --phenolog-only --runs results/original \
  --baselines data/baselines --out data/analysis
```

For either conversion, put the three graph files described in
[phenolog.md](phenolog.md) alongside the generated `rankings.jsonl.gz`,
then run `python analysis/phenolog.py --input data/analysis --out results/phenolog`.
