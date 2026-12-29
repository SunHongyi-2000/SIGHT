#!/usr/bin/env python3
"""Verify a compact SIGHT graph against the original contiguous PyTorch storages.

Usage: python3 check_original.py --raw archive --meta metadata
Requires NumPy. No torch imports, .pt unpickling, extraction or file writes.
"""

import argparse
from contextlib import contextmanager
from pathlib import Path
from zipfile import ZipFile
import time
import numpy as np

H, M = 18936, 13012
HP, MP = 11707, 10295
THRESHOLDS = (0.999, 0.9999, 0.99999)


def require(ok, message):
    if not ok:
        raise AssertionError(message)


@contextmanager
def storage(path, size):
    """Only expose the flat, little-endian, single array storage, checking size and CRC."""
    with ZipFile(path) as z:
        members = [n for n in z.namelist() if n.endswith("/data/0")]
        require(len(members) == 1, f"{path}: expected one data/0 member")
        key = members[0]
        order = key[: -len("data/0")] + "byteorder"
        if order in z.namelist():
            require(z.read(order).strip() == b"little", f"{path}: byte order mismatch")
        actual = z.getinfo(key).file_size
        require(actual == size, f"{path}: storage size {actual}, expected {size}")
        with z.open(key) as stream:
            yield stream
            require(stream.read(1) == b"", f"{path}: incomplete read")


def read_matrix(stream, nrows, ncols, dtype):
    nbytes = nrows * ncols * np.dtype(dtype).itemsize
    data = stream.read(nbytes)
    require(len(data) == nbytes, "Truncated tensor storage")
    return np.frombuffer(data, dtype=dtype).reshape(nrows, ncols)


def count_rows(raw, graph, species, size):
    with storage(raw / f"{species}_count.pt", size * 4) as stream:
        counts = read_matrix(stream, size, 1, "<i4").ravel().astype(np.int64)
    diff = np.count_nonzero(counts != graph[species + "_counts"])
    print(
        f"{species} gene_count={size} protein_count={counts.sum()} count_mismatches={diff}",
        flush=True,
    )
    require(diff == 0 and counts.min() > 0, f"{species} protein count mismatch")
    return counts


class EdgeCheck:
    def __init__(self, name, edges, shape):
        self.name = name
        self.shape = shape
        rows, cols = edges
        require(
            rows.min() >= 0 and rows.max() < shape[0] and cols.min() >= 0 and cols.max() < shape[1],
            name + ": invalid endpoint",
        )
        self.ids = rows.astype(np.int64) * shape[1] + cols
        if not np.all(self.ids[1:] > self.ids[:-1]):
            self.ids.sort()
            require(np.all(self.ids[1:] > self.ids[:-1]), name + ": duplicate compact edges")
        self.seen = np.zeros(shape[1], dtype=bool)
        self.extra = self.missing = self.actual = self.cursor = 0

    def compare(self, start, binary):
        nrows, ncols = binary.shape
        require(ncols == self.shape[1], self.name + ": wrong block size")
        observed = np.flatnonzero(binary)
        self.seen[observed % ncols] = True
        observed += start * ncols
        end = self.ids.searchsorted((start + nrows) * ncols)
        expected = self.ids[self.cursor : end]
        self.actual += len(observed)
        if not np.array_equal(expected, observed):
            common = np.intersect1d(expected, observed, assume_unique=True).size
            self.extra += len(observed) - common
            self.missing += len(expected) - common
        self.cursor = end

    def report(self):
        require(self.cursor == len(self.ids), self.name + ": some rows were skipped")
        print(
            f"{self.name} raw_edges={self.actual} compact_edges={len(self.ids)} "
            f"active_columns={int(self.seen.sum())} raw_only={self.extra} "
            f"compact_only={self.missing}",
            flush=True,
        )
        return self.extra + self.missing


def check_species(raw, graph, species):
    human = species == "human"
    n, p, dtype = (H, HP, "<f8") if human else (M, MP, "<f4")
    counts = count_rows(raw, graph, species, n)
    edges = graph[species + "_edges"]
    if human:
        require(
            edges.shape[0] == 3 and edges[2].min() == 1 and edges[2].max() == 3,
            "Bad human edge tiers",
        )
        checks = [
            EdgeCheck(f"human score>={threshold}", edges[:2, edges[2] >= tier], (n, p))
            for tier, threshold in enumerate(THRESHOLDS, 1)
        ]
    else:
        checks = [EdgeCheck("mouse nonzero", edges, (n, p))]
    size = int(counts.sum()) * p * np.dtype(dtype).itemsize
    offsets = np.r_[0, counts.cumsum()]
    # Each block is at most 512 proteins, or 46 MiB in the human tensor.
    nonfinite = 0
    with storage(raw / f"{species}_gene_trait.pt", size) as stream:
        i = 0
        while i < n:
            j = int(offsets.searchsorted(offsets[i] + 512, side="right")) - 1
            require(j > i, "Unexpectedly large gene group")
            proteins = read_matrix(stream, int(offsets[j] - offsets[i]), p, dtype)
            values = np.maximum.reduceat(proteins, offsets[i:j] - offsets[i], axis=0)
            del proteins
            nonfinite += int(values.size - np.count_nonzero(np.isfinite(values)))
            if human:
                for check, threshold in zip(checks, THRESHOLDS):
                    check.compare(i, values >= threshold)
            else:
                # Test *every* nonzero after reduction, including fractional annotations.
                checks[0].compare(i, values != 0)
            del values
            i = j
    print(f"{species} nonfinite_after_collapse={nonfinite}", flush=True)
    return nonfinite + sum(check.report() for check in checks)


def check_ortholog(raw, meta):
    genes = (meta / "gene_names.txt").read_text().splitlines()
    require(len(set(genes)) == len(genes) == H, "Human gene labels mismatch")
    lookup = {g: i for i, g in enumerate(genes)}
    with (meta / "ortholog.tsv").open() as f:
        pairs = [(lookup[g], int(m)) for g, m in (line.split() for line in f)]
    check = EdgeCheck("ortholog nonzero", np.asarray(pairs, dtype=np.int64).T, (H, M))
    with storage(raw / "homo_gene.pt", H * M * 4) as stream:
        for i in range(0, H, 256):
            block = read_matrix(stream, min(256, H - i), M, "<f4")
            check.compare(i, block != 0)
    return check.report()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--meta", type=Path, required=True)
    args = parser.parse_args()
    start = time.monotonic()
    traits = (args.meta / "human_trait.txt").read_text().splitlines()
    require(len(traits) == HP, "Human phenotype file count mismatch")
    errors = check_ortholog(args.raw, args.meta)
    with np.load(args.meta / "graph.npz", allow_pickle=False) as graph:
        for species in ("mouse", "human"):
            errors += check_species(args.raw, graph, species)
    require(errors == 0, f"{errors} discrepancies (raw vs compact) or nonfinite values")
    print(
        f"PASS: non-PPI graph matches archived tensors at all 3 thresholds "
        f"({time.monotonic() - start:.1f} s)",
        flush=True,
    )


if __name__ == "__main__":
    main()
