# Build a graph from normalized inputs

For the paper's processed matrices and threshold reconstruction script, see the [training graph archive](../data/README.md#training-graph).

This route accepts gene-level P values, phenotype annotations, gene networks and orthology supplied by the user. It needs NumPy and SciPy. Obtain the inputs under their applicable access terms. Perform SNP-to-gene mapping, gene ID reconciliation, evidence filtering and selection of protein interactions upstream. Changing the input releases, annotation filters, identifier mapping or row order can affect the rankings.

## Synthetic example

Run from the repository root. The second command also needs PyTorch. The example includes duplicate edges, a P value exactly at the cutoff, isolated phenotypes, and two targets.

~~~sh
python training/build_graph.py --demo --out results/example
python original/train.py --mode full --epochs 1 --data results/example/data \
  --genes results/example/metadata/gene_names.txt --out results/example/fit
~~~

The first command writes the synthetic source TSVs under **results/example/metadata** for inspection. Expect 205 human genes, 120 retained human phenotypes, 11 mouse genes and 7 retained mouse phenotypes. The second creates two top-200 lists for each target, before and after diffusion. These example rankings have no biological meaning. Use fresh output folders for subsequent runs.

## Input files

Each file has a header. Use UTF-8 and actual tab delimiters. IDs must match within species and node type. Supply unique, nonempty names in the four node lists and preserve their order. For human phenotypes, use distinct IDs for each available sex stratum and GWAS version. The target table maps short output names to the corresponding retained nodes.

| File | Columns in order | Contents |
| --- | --- | --- |
| human_genes.tsv | id | One human gene per row in the desired ranking order |
| human_traits.tsv | id | One human phenotype node per row |
| mouse_genes.tsv | id | One mouse gene per row |
| mouse_traits.tsv | id | One mouse phenotype node per row |
| human_edges.tsv | gene, trait, p | Human gene, human phenotype node, untransformed gene-level P value |
| mouse_edges.tsv | gene, trait | Mouse annotations |
| human_ppi.tsv | source, target | Pairs of human genes |
| mouse_ppi.tsv | source, target | Pairs of mouse genes |
| orthology.tsv | human, mouse | One row per orthologous pair, allowing multiple matches |
| targets.tsv | target, trait | Unique evaluation label and the selected human phenotype node |

~~~sh
python training/build_graph.py --input normalized --p-threshold 0.0001 --out results/main
~~~

Human edges with P at or below the threshold are retained. The default threshold equals the main analysis cutoff. Repeated pairs collapse to one edge. Phenotypes with no remaining incident genes are removed from both species. If a requested target is removed, the builder reports an error. To repeat the threshold analysis, rebuild from complete inputs at each threshold. Gene-phenotype and orthology relations have both orientations. By default the builder symmetrizes PPI edges and adds binary self-loops. Use **--directed-ppi** to retain the supplied orientations.

**Ranking weights.** The default RWR matrix is the transposed human embedding adjacency, with sources in columns. The archived RWR graph has five diagonal entries of weight 2, while the embedding graph has unit loops. To preserve the original weights, pass **--rwr PATH** pointing to an exact weighted SciPy sparse NPZ with the same human gene order. Each diagonal weight must be positive. Weights must be nonnegative and finite. The ranking override leaves the embedding graph unchanged. Matching published counts requires the same underlying inputs and archived runs.

## Prepared project

The data folder has eight typed matrices, union.npz, rwr.npz, indices.npz and graph.json. The index arrays map retained phenotypes to zero-based row positions in the original node lists. The manifest reports p_threshold and the equivalent score threshold (1 minus p_threshold). The metadata folder includes gene_names.txt and retained labels. See the [original graph models](../original/README.md) for ordering. Scripts that read data and metadata from their working directory should be invoked from the prepared project directory, pointing to the script in the repository.
