"""Standard contact-map format used by every module.

A *map set* is a folder with

    <chrom>.npz        one file per chromosome; key = window start in bp (as text, e.g. "2000000"),
                       value = square 2-D array (the window [start, start + n_bins * resolution))
    metadata.json      {"resolution": 10000, "transform": "log1p" | "none", "name": ..., ...}

Prediction and ground truth of one model use the SAME windows (same keys, same matrix size);
`hicbench adapt` writes this format from each model's own output (see hicbench/io/adapters.py).
Files named like the original ground truth (gt_<chrom>.npz) are read as well.

transform = "log1p" means the values are log(count + 1) (the convention of C.Origami, Epiphany,
ChromaFold and GRACHIP); "none" means raw / normalised counts.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import scipy.sparse as sp

from ..utils import LOG, chrom_order, normalize_chrom

META_FILE = "metadata.json"


class MapSet:
    """A folder of per-chromosome npz files (see module docstring)."""

    def __init__(self, path: str | Path, resolution: int | None = None, transform: str | None = None):
        self.path = Path(path)
        meta = {}
        if (self.path / META_FILE).exists():
            meta = json.loads((self.path / META_FILE).read_text())
        self.meta = meta
        self.resolution = int(resolution or meta.get("resolution") or 0) or None
        self.transform = transform or meta.get("transform", "log1p")
        self._files = self._index_files()

    # ------------------------------------------------------------------ files
    def _index_files(self) -> dict[str, Path]:
        files = {}
        if not self.path.exists():
            return files
        for f in self.path.glob("*.npz"):
            m = re.search(r"(chr[0-9XYM]+)\.npz$", f.name) or re.search(r"(?:^|_)([0-9XYM]+)\.npz$", f.name)
            if m:
                files[normalize_chrom(m.group(1))] = f
        return files

    @property
    def chroms(self) -> list[str]:
        return sorted(self._files, key=chrom_order)

    def has(self, chrom: str) -> bool:
        return chrom in self._files

    def load(self, chrom: str) -> dict[int, np.ndarray]:
        """{window start (bp): matrix} for one chromosome, sorted by start."""
        if chrom not in self._files:
            raise FileNotFoundError(f"{self.path}: no npz for {chrom}")
        with np.load(self._files[chrom]) as z:
            out = {int(float(k)): np.asarray(z[k]) for k in z.files}
        return dict(sorted(out.items()))

    def starts(self, chrom: str) -> list[int]:
        with np.load(self._files[chrom]) as z:
            return sorted(int(float(k)) for k in z.files)

    # ------------------------------------------------------------------ writing
    @staticmethod
    def write(path: str | Path, chrom: str, windows: dict[int, np.ndarray], meta: dict | None = None,
              compress: bool = True) -> Path:
        path = Path(path)
        path.mkdir(parents=True, exist_ok=True)
        f = path / f"{normalize_chrom(chrom)}.npz"
        arrays = {str(int(k)): np.asarray(v, dtype=np.float32) for k, v in windows.items()}
        (np.savez_compressed if compress else np.savez)(f, **arrays)
        if meta is not None:
            MapSet.write_meta(path, meta)
        return f

    @staticmethod
    def write_meta(path: str | Path, meta: dict) -> None:
        path = Path(path)
        path.mkdir(parents=True, exist_ok=True)
        old = json.loads((path / META_FILE).read_text()) if (path / META_FILE).exists() else {}
        old.update(meta)
        (path / META_FILE).write_text(json.dumps(old, indent=2))

    def to_counts(self, mat: np.ndarray) -> np.ndarray:
        """values -> counts (undo log1p if the set is stored as log(count + 1))."""
        return np.expm1(mat) if self.transform == "log1p" else mat


def window_starts(chrom_len: int, resolution: int, window_bp: int, n_bins: int | None = None,
                  first: int = 0, step: int | None = None, align_last: bool = True) -> list[int]:
    """Start positions (bp) of the windows of one chromosome.

    Windows of `window_bp` start at `first` and move by `step` (default: window_bp, i.e. no overlap).
    With align_last, a last window that would pass the chromosome end is shifted so that it ends at
    the last full bin (same rule as the original C.Origami / ChromaFold evaluation:
    start = (chrom_len // resolution - n_bins) * resolution).
    """
    step = step or window_bp
    n_bins = n_bins or window_bp // resolution
    last_ok = (chrom_len // resolution - n_bins) * resolution
    out, p = [], first
    while p <= last_ok:
        out.append(p)
        p += step
    if align_last and (not out or out[-1] < last_ok) and last_ok >= 0:
        out.append(last_ok)
    return sorted(set(out))


def assemble_chromosome(windows: dict[int, np.ndarray], resolution: int, n_bins_chrom: int,
                        agg: str = "last", upper_only: bool = True) -> sp.csr_matrix:
    """Put the windows of one chromosome into one sparse chromosome matrix.

    agg  = "last": where windows overlap, the window that comes later (higher start) wins
                   (same as the original npy2bedpe / npz2bedpe scripts);
           "mean": overlapping values are averaged.
    Zero entries are dropped. Returns a symmetric matrix (or upper triangle with upper_only=True).
    """
    rows, cols, vals = [], [], []
    for start in sorted(windows):
        m = np.asarray(windows[start], dtype=np.float64)
        b0 = start // resolution
        n = min(m.shape[0], n_bins_chrom - b0)
        if n <= 0:
            LOG.debug("window %s outside the chromosome, skipped", start)
            continue
        ii, jj = np.indices((n, n))
        rows.append((b0 + ii).ravel())
        cols.append((b0 + jj).ravel())
        vals.append(m[:n, :n].ravel())
    if not rows:
        return sp.csr_matrix((n_bins_chrom, n_bins_chrom))
    r, c, v = np.concatenate(rows), np.concatenate(cols), np.concatenate(vals)
    key = r.astype(np.int64) * n_bins_chrom + c
    if agg == "last":
        _, idx = np.unique(key[::-1], return_index=True)
        idx = len(key) - 1 - idx
        r, c, v = r[idx], c[idx], v[idx]
    elif agg == "mean":
        uk, inv = np.unique(key, return_inverse=True)
        v = np.bincount(inv, weights=v) / np.bincount(inv)
        r, c = uk // n_bins_chrom, uk % n_bins_chrom
    else:
        raise ValueError("agg must be 'last' or 'mean'")
    keep = np.isfinite(v) & (v != 0)
    r, c, v = r[keep], c[keep], v[keep]
    up = r <= c
    m = sp.coo_matrix((v[up], (r[up], c[up])), shape=(n_bins_chrom, n_bins_chrom)).tocsr()
    if upper_only:
        return m
    return symmetrize(m)


def symmetrize(upper: sp.spmatrix) -> sp.csr_matrix:
    """upper triangle (incl. diagonal) -> full symmetric matrix."""
    upper = sp.triu(upper).tocsr()
    return (upper + sp.triu(upper, k=1).T).tocsr()


def dense_block(m: sp.csr_matrix, r0: int, r1: int, c0: int, c1: int) -> np.ndarray:
    """m[r0:r1, c0:c1] as a dense array; indices outside the matrix are clipped."""
    n = m.shape[0]
    r0c, r1c, c0c, c1c = max(r0, 0), min(r1, n), max(c0, 0), min(c1, n)
    out = np.zeros((r1 - r0, c1 - c0))
    if r1c > r0c and c1c > c0c:
        out[r0c - r0:r1c - r0, c0c - c0:c1c - c0] = m[r0c:r1c, c0c:c1c].toarray()
    return out
