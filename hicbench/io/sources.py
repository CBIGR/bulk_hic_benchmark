"""Readers that return one chromosome of a contact map as a symmetric sparse matrix.

    open_source(path, resolution)  ->  .cool / .mcool  (cooler)
                                       .hic            (hicstraw, optional dependency)
                                       folder          (hicbench map set, windows assembled)
Every source has
    .chroms                 chromosome names
    .n_bins(chrom)          number of bins = ceil(length / resolution)
    .matrix(chrom)          scipy.sparse.csr_matrix, symmetric, raw counts (see `balance` / `norm`)
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import scipy.sparse as sp

from ..utils import LOG, normalize_chrom, read_chrom_sizes
from .contact_maps import MapSet, assemble_chromosome, symmetrize


def _sym_from_pixels(i, j, v, n) -> sp.csr_matrix:
    i, j, v = np.asarray(i, np.int64), np.asarray(j, np.int64), np.asarray(v, float)
    v = np.nan_to_num(v, nan=0.0)
    lo, hi = np.minimum(i, j), np.maximum(i, j)             # keep one triangle, whatever the file stores
    ok = (hi < n) & (v != 0)
    up = sp.coo_matrix((v[ok], (lo[ok], hi[ok])), shape=(n, n)).tocsr()
    up.sum_duplicates()
    return symmetrize(up)


class CoolerSource:
    def __init__(self, path: str, resolution: int, balance: bool = False):
        import cooler
        uri = path
        if path.endswith(".mcool") and "::" not in path:
            uri = f"{path}::/resolutions/{resolution}"
        self.c = cooler.Cooler(uri)
        if self.c.binsize != resolution:
            raise ValueError(f"{path}: bin size {self.c.binsize} != resolution {resolution}")
        self.resolution, self.balance = resolution, balance
        self._names = {normalize_chrom(n): n for n in self.c.chromnames}

    @property
    def chroms(self):
        return list(self._names)

    def n_bins(self, chrom):
        return math.ceil(self.c.chromsizes[self._names[chrom]] / self.resolution)

    def matrix(self, chrom):
        name = self._names[chrom]
        px = self.c.matrix(balance=self.balance, as_pixels=True, join=False).fetch(name)
        off = self.c.offset(name)
        v = px["balanced"].values if self.balance else px["count"].values
        return _sym_from_pixels(px["bin1_id"].values - off, px["bin2_id"].values - off, v, self.n_bins(chrom))


class HicSource:
    """.hic via hicstraw (pip install hic-straw). norm: NONE (raw), KR, VC, VC_SQRT, SCALE."""

    def __init__(self, path: str, resolution: int, norm: str = "NONE"):
        try:
            import hicstraw
        except ImportError as e:
            raise ImportError("reading .hic needs hic-straw (pip install hic-straw) "
                              "or use --engine r for SCC") from e
        self.hicstraw, self.path, self.resolution, self.norm = hicstraw, path, resolution, norm
        f = hicstraw.HiCFile(path)
        if resolution not in f.getResolutions():
            raise ValueError(f"{path}: resolution {resolution} not in {f.getResolutions()}")
        self._names = {normalize_chrom(c.name): (c.name, c.length) for c in f.getChromosomes()
                       if c.name.upper() != "ALL"}

    @property
    def chroms(self):
        return list(self._names)

    def n_bins(self, chrom):
        return math.ceil(self._names[chrom][1] / self.resolution)

    def matrix(self, chrom):
        name = self._names[chrom][0]
        recs = self.hicstraw.straw("observed", self.norm, self.path, name, name, "BP", self.resolution)
        i = np.fromiter((r.binX for r in recs), np.int64, len(recs)) // self.resolution
        j = np.fromiter((r.binY for r in recs), np.int64, len(recs)) // self.resolution
        v = np.fromiter((r.counts for r in recs), float, len(recs))
        return _sym_from_pixels(i, j, v, self.n_bins(chrom))


class MapSetSource:
    """A hicbench map set; windows are put together into one chromosome matrix.

    counts=True undoes the log1p transform (expm1) so SCC is computed on counts, as for .hic / .cool.
    """

    def __init__(self, path: str, resolution: int | None = None, chrom_sizes: str | None = None,
                 agg: str = "last", counts: bool = True):
        self.ms = MapSet(path, resolution=resolution)
        if not self.ms.resolution:
            raise ValueError(f"{path}: resolution unknown (metadata.json or --res)")
        self.resolution = self.ms.resolution
        self.sizes = read_chrom_sizes(chrom_sizes)
        self.agg, self.counts = agg, counts

    @property
    def chroms(self):
        return [c for c in self.ms.chroms if c in self.sizes]

    def n_bins(self, chrom):
        return math.ceil(self.sizes[chrom] / self.resolution)

    def matrix(self, chrom):
        w = self.ms.load(chrom)
        if self.counts:
            w = {k: self.ms.to_counts(v) for k, v in w.items()}
        return symmetrize(assemble_chromosome(w, self.resolution, self.n_bins(chrom), agg=self.agg))


def open_source(path: str, resolution: int, balance: bool = False, norm: str = "NONE",
                chrom_sizes: str | None = None, counts: bool = True):
    p = str(path)
    if Path(p).is_dir():
        return MapSetSource(p, resolution, chrom_sizes=chrom_sizes, counts=counts)
    if p.endswith((".cool", ".mcool")) or "::" in p:
        return CoolerSource(p, resolution, balance=balance)
    if p.endswith(".hic"):
        return HicSource(p, resolution, norm=norm)
    raise ValueError(f"unknown contact-map format: {p} (.hic, .cool, .mcool or a map-set folder)")


def log_source(src, label):
    LOG.info("%s: %s, %d chromosomes, resolution %d", label, type(src).__name__, len(src.chroms), src.resolution)
