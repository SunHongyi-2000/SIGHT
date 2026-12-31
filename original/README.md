# SIGHT graph models

The [training graph archive](../data/README.md#training-graph) supplies the study matrices, human gene names and commands for a pilot run.

This portable reimplementation covers the four graph designs used in the main analysis. It starts from typed sparse matrices. The model uses PyTorch for the skip-gram loss and sparse updates, NumPy for sampling and SciPy for the graph and human PPI diffusion. It can run on CPU or CUDA without a compiled sampler or PyTorch Geometric.

Run the following from the repository root with NumPy, SciPy and PyTorch installed.

~~~sh
python original/smoke.py
~~~

The smoke test constructs a synthetic graph in temporary storage. It checks every sampled typed transition, zero padding, the loss and gradients against an explicit window loop, one training epoch for each design, and the format of both top-200 rankings. It exercises two independent fits for the single-phenotype case. This is a software check only.

## Input contract

The input directory is compatible with the files produced by [prepare.py](../training/prepare.py). The graph already incorporates the desired GWAS threshold, any gene-ID consolidation and removal of isolated phenotypes. Use the main graph for the main analysis, with MAGMA gene-level P at most 0.0001. Changing this cutoff requires rebuilding the human associations and target indices.

| File | Contents |
| --- | --- |
| graph.json | A list under **counts** in the order human genes (0), human phenotypes (1), mouse genes (2), mouse phenotypes (3). **traits** maps each target name to its zero-based index in block 1. |
| 00.npz, 01.npz, 10.npz | Human PPI with self-loops and both directions of the human association relation. |
| 02.npz, 20.npz | Human to mouse orthology and the reverse relation. |
| 22.npz, 23.npz, 32.npz | Mouse PPI with self-loops and both directions of the mouse association relation. |
| rwr.npz | Human gene adjacency for final ranking, with source genes in columns. The original analysis used a separate ranking matrix. |
| Gene list passed to --genes | One unique symbol per line in the row order of block 0. Supply at least as many genes as the larger of the output depth and the RWR seed count. |

All relation matrices are SciPy NPZ sparse matrices. The first digit is the source block (rows) and the second is the destination (columns). Each nonzero gives one possible transition, with equal probability across distinct neighbors. Both human-only variants only load the three human relations and the human ranking matrix. Include all four block sizes in the input manifest.

## Runs

For a quick pilot using a prepared graph, add **--epochs 1**. Each invocation writes a new output folder. The following examples use Bash and expect the data paths relative to the repository root.

~~~sh
python original/train.py --mode full --seed 1 --device cpu --epochs 1 \
  --data data --genes metadata/gene_names.txt --out results/pilot

for mode in full human1 human2 single; do
  for seed in {1..10}; do
    python original/train.py --mode "$mode" --seed "$seed" --device cuda \
      --data data --genes metadata/gene_names.txt \
      --out "results/original/$mode/seed$(printf '%02d' "$seed")"
  done
done
~~~

The full loop is computationally expensive. Use **--trait ID** to limit the output to one target. In single mode this also limits training to one independent fit. In other modes all human phenotypes still contribute to training. Single mode resets the requested seed at the beginning of each independent fit. Passing the same seed and target reproduces the sampling setup of that fit in the loop.

| Mode | Repeating sequence of node blocks | Width | Walks per start | Negative sequences per walk | Phenotypes per batch | Epochs |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| full | 1 0 0 2 2 3 2 2 0 0 1 | 10 | 5 | 5 | 128 | 79 |
| human1 | 1 0 0 1 | 3 | 5 | 5 | 128 | 79 |
| human2 | 1 0 0 2 2 3 2 2 0 0 1 | 10 | 5 | 5 | 128 | 79 |
| single | 1 0 0 2 2 3 2 2 0 0 1 | 10 | 20 | 20 | 1 | 999 |

In human2, blocks 2 and 3 are distinct copies of human blocks 0 and 1. Each human gene connects to its counterpart. In single, each training graph retains one human phenotype and all genes, mouse phenotypes, orthology and PPI edges. Its sampling and training budget also differ from full.

Every epoch shuffles the human phenotype starts. Each walk takes 120 transitions and contains 121 positions. After a dead end, remaining positions use a zero vector. Each negative sequence begins at the same phenotype. Its subsequent nodes are sampled independently and uniformly within the required type. Each window pairs its first vector with all later vectors. The positive and negative log losses are averaged separately over their pairs before summation, retaining padded positions in the denominator. Embeddings have dimension 128, with SparseAdam at learning rate 0.01.

## Outputs and interpretation

- **scores.npy** holds the unnormalized human phenotype by gene inner products in the order of the traits in **trace.json**.
- **dot.tsv** and **rwr.tsv** contain direct and diffusion rankings, one row per target. Each starts with the trait ID followed by **--top-k** ranked symbols (default 200). Final RWR uses **--seeds-for-rwr** seeds (default 50) and both transition and restart parameters fixed at 0.5. See [rank_sight.py](../training/rank_sight.py).
- **trace.json** records the schedule, seed, model blocks, target names and mean batch loss per epoch. **--save-embeddings** also saves an embedding matrix per fit in block order, excluding the padding row.
- For the main results, aggregate the RWR rankings across ten runs separately at each cutoff. Order genes by decreasing top-K inclusion count and break ties by smaller MAGMA P value. Use **--top-k 500** for Figure 3. For the RWR sensitivity analysis in Supplementary Section S3 (Figure S2), vary **--seeds-for-rwr** over 25, 50, 100 and 200. Preserve all other inputs and the training seed across those comparisons.

The archived scripts used a run index in filenames. The exact random states of those runs are unavailable. This implementation uses explicit seeds, a different sampling engine and a memory-efficient loss calculation. GPU arithmetic and tie order can also vary. Fresh runs estimate performance under the stated design. Recovering exact manuscript counts requires the corresponding archived rankings.
