# CUDA ablation experiments

Use the portable [original model](../original/README.md) for the joint, single-phenotype and two human-only designs. This directory contains the later CUDA implementation used to study the embedding and PPI choices. Its full-model fit supplies a direct-ranking control. All six panels of Figure 4 use the **original** SIGHT ranking as their shared comparator.

## Running the experiments

Use Linux, a CUDA-capable GPU and a compatible CUDA toolkit with nvcc. The study rerun used Python 3.11.12, NumPy 1.26.4, SciPy 1.17.1, PyTorch 2.11.0+cu128 and nvcc 13.2. The tested GPU architecture was sm_120. The CUDA source is compiled on the target system. No compiled libraries are distributed.

To use [the published study inputs](../data/README.md#training-graph), extract the graph and benchmark packages. In the command below, replace `results/main data/analysis` with `sight-data/graph sight-data/benchmark`. Use a fresh destination for training outputs.

For new inputs, create a data project following [graph.md](../docs/graph.md) and convert the external rankings as described in [inputs.md](../docs/inputs.md). Set CUDA_VISIBLE_DEVICES as appropriate. The build script accepts NVCC and CUDA_ARCH overrides. Use an absolute SIGHT_WALK_LIB path for an out-of-tree build.

~~~sh
python -m pip install -r training/requirements.txt
export SIGHT_WALK_LIB="$PWD/results/walk.so"
mkdir -p results
bash training/build_cuda.sh
bash training/run_ablations.sh results/main data/analysis results/experiments
~~~

The last command starts 70 model fits (seven settings, ten runs each), plus two MAGMA controls. Use a new experiment directory. Allow several GB for the graph, weights, scores and rankings. For a one-epoch test with the [synthetic example](../docs/graph.md), first run the build step above, then use

~~~sh
repo="$PWD"
python training/build_graph.py --demo --out results/toy
(
  cd results/toy
  python "$repo/training/ablate.py" --mode node2vec --check --epochs 1 --seeds 1 --dest trial
)
~~~

Each experiment stores scores, embeddings, an epoch trace and the first 200 genes from both raw dot products and the human-PPI RWR. The checks compare sampled edges with the graph and the CUDA loss, gradient and update against PyTorch. Atomic floating-point additions, hardware differences and sampling can change ranks.

## Configuration

| Mode | Walk design | Negative samples |
| --- | --- | --- |
| full | Both PPIs, phenotype links and orthology | Type constrained |
| no_walk_ppi | Remove both PPI steps from embedding | Type constrained |
| no_human_ppi, no_mouse_ppi | Remove one species' PPI steps | Type constrained |
| node2vec | Union graph, p = 1 and q = 2 | Unrestricted |
| unbiased | Union graph, p = q = 1 | Unrestricted |
| unbiased_ht | Unbiased walks starting at human phenotypes only | Unrestricted |

Each setting uses 79 epochs, 128 dimensions, 120 transitions per sequence, ten-position windows, five negative sequences and a learning rate of 0.01. The study uses 57,880 starts per epoch. The two all-node settings first visit each node once and add 4,135 distinct starts. The implementation scales this sampling budget with the number of human phenotypes for custom graphs. Comparing node2vec with metapath2vec also changes the start distribution and negative sampling.

Figure 4e and 4f reuse the same no_walk_ppi embeddings. The RWR version seeds 50 genes, uses restart probability 0.5 and sends half the seed mass to the phenotype before restart. The direct version ranks by embedding inner product. The comparison in [compare_training.py](../analysis/compare_training.py) measures differences between two experiment directories with the same configuration.

~~~sh
python analysis/compare_training.py --inputs data/analysis --archived results/experiments \
  --new results/repeat --out results/replication
~~~

## Archive-specific checks

The historical file layouts are optional. With the original archive and matching metadata, use the following inside a fresh workspace with **archive/** and **metadata/** as input folders. Replace the shell variable with the path to the repository. The main data reconstruction requires substantial memory. For normalized inputs, use [build_graph.py](build_graph.py) instead.

~~~sh
python "$repo/training/check_original.py" --raw archive --meta metadata
python "$repo/training/prepare.py"
python "$repo/training/rank_sight.py" --root .
~~~

The checks read contiguous tensor storage directly from the original PyTorch zip containers. They compare the compact relation sets at all three human edge thresholds with the source tensors, prepare the graph, and check ten historical eczema seed lists and 2,000 ranked positions. The archived **data/rwr.npz** retains five diagonal entries of weight two. The embedding graph uses binary edges. Changing the weighting convention may change the rankings.
