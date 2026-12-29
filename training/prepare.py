"""Reconstruct the archived three relation sets and the two PPI graphs as CSR."""

from pathlib import Path
import numpy as np
import scipy.sparse as sp
import json
import zipfile

A = Path("archive")
D = Path("data")
M = Path("metadata")
D.mkdir(exist_ok=True)


def read(pt, dt):
    with zipfile.ZipFile(A / (pt + ".pt")) as z:
        (f,) = [f for f in z.namelist() if f.endswith("/data/0")]
        return np.frombuffer(z.read(f), dtype=dt)


def lines(file):
    return file.read_text().splitlines()


g = np.load(M / "graph.npz", allow_pickle=False)
genes = lines(M / "gene_names.txt")
assert len(set(genes)) == len(genes) == 18936
assert genes == [r.split()[0] for r in lines(next(A.glob("*.tsv.genes.out")))[1:]]
for f in ["human_trait.txt", "final_trait.txt"]:
    assert lines(M / f) == lines(A / f)


def matrix(r, c, n, m):
    x = sp.coo_matrix((np.ones(len(r), dtype=np.float32), (r, c)), shape=(n, m)).tocsr()
    x.sum_duplicates()
    x.data.fill(1)
    x.sort_indices()
    return x


def ppi(s):
    raw = "ppi/" + ("ppi_index" if s == "human" else "ppi_mouse")
    count = read(s + "_count", "<i4")
    assert np.array_equal(count, g[s + "_counts"])
    n = len(count)
    ids = np.repeat(np.arange(n, dtype=np.int32), count)
    ij = read(raw, "<i8").reshape(-1, 2)
    assert ij.min() >= 0 and ij.max() < len(ids)
    p = matrix(ids[ij[:, 1]], ids[ij[:, 0]], n, n)
    p.setdiag(1.0)
    p.sort_indices()
    print(
        s,
        "PPI",
        ij.shape[0],
        "before collapse,",
        p.nnz,
        "after collapse + loops, directed differences",
        (p != p.T).nnz,
        flush=True,
    )
    return p


hg = ppi("human")
mg = ppi("mouse")
h = g["human_edges"].astype("int32")
r, c = h[:2, h[2] >= 2]
hkeep, c = np.unique(c, return_inverse=True)
hp = matrix(r, c, len(genes), len(hkeep))
r, c = g["mouse_edges"].astype("int32")
mkeep, c = np.unique(c, return_inverse=True)
mp = matrix(r, c, mg.shape[0], len(mkeep))
lookup = {s: i for i, s in enumerate(genes)}
pairs = [record.split() for record in lines(M / "ortholog.tsv")]
hm = matrix([lookup[p[0]] for p in pairs], [int(p[1]) for p in pairs], hg.shape[0], mg.shape[0])
assert (hp.nnz, mp.nnz, hm.nnz) == (864873, 200285, 13483)
assert (len(hkeep), len(mkeep)) == (11576, 10221)
traits = [record.split()[0] for record in lines(M / "final_trait.txt")]
ids = [Path(s).name.split(".") for s in lines(M / "human_trait.txt")]
idx = {}
for t in traits:
    (i,) = [k for k, u in enumerate(hkeep) if ids[u][0] == t and ids[u][3] == "both_sexes"]
    idx[t] = i
assert len(idx) == 58 and idx["E66"] == 3740 and idx["20002_1452"] == 1432
counts = [len(genes), len(hkeep), mg.shape[0], len(mkeep)]
# HG, HT, MG, MT. Each CSR is local to one directed relation.
rels = {"01": hp, "10": hp.T, "02": hm, "20": hm.T, "23": mp, "32": mp.T, "00": hg, "22": mg}
for name, x in rels.items():
    sp.save_npz(D / (name + ".npz"), x.tocsr(), compressed=False)
# Homogeneous graph has all relation types and PPI self loops, no graph densification.
union = sp.bmat([[rels.get(str(i) + str(j)) for j in range(4)] for i in range(4)], format="csr")
union.sort_indices()
sp.save_npz(D / "union.npz", union, compressed=False)
print(
    "union", union.shape, union.nnz, "zero-degree rows", sum(np.diff(union.indptr) == 0), flush=True
)
del union
# Human ranking matrix is the separate archived tensor, not inferred from the graph.
r = read("ppi_human_mat", "<f4").reshape(len(genes), -1)
assert np.array_equal(r[lookup["STAT3"]], g["human_row"])
rr = sp.csr_matrix(r)
print(
    "rwr shape, nnz, diag, PPI differences",
    rr.shape,
    rr.nnz,
    np.count_nonzero(rr.diagonal()),
    (rr != hg).nnz,
    flush=True,
)
assert rr.nnz == 12696278 and np.count_nonzero(rr.diagonal()) == len(genes)
sp.save_npz(D / "rwr.npz", rr, compressed=False)
np.savez(D / "indices.npz", human=hkeep, mouse=mkeep)
(D / "graph.json").write_text(
    json.dumps(
        dict(
            counts=counts, traits=idx, edges={k: v.nnz for k, v in rels.items()}, threshold=0.9999
        ),
        indent=2,
        default=int,
    )
)
print("Prepared", counts, "genes and traits", len(idx), flush=True)
