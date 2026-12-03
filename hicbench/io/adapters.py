"""Adapters: write a hicbench map set (see contact_maps.py) from the output format of each model.

    kind        input                                                        typical use
    ----------  -----------------------------------------------------------  --------------------------------
    npy-dir     folder of one .npy per window, file name gives chrom + start   C.Origami, HiCDiffusion, GRACHIP,
                (default pattern: "{prefix}{chrom}_{start}.npy")              HiCompass predictions; GT windows
    npz-keys    one npz per chromosome, key = window start                    original gt_<chrom>.npz files
    pairs       one long table per chromosome: start1, start2, value          Epiphany
                (file pattern with {chrom}, e.g. "{chrom}_assembled_chromosome_for_HiC.tsv.gz")
    strip       ChromaFold strip output: prediction_<dataset>_<chrom>.npz,    ChromaFold
                arr_0 = rows x 2*b (each row = one centre bin vs b bins up / downstream)
    contact     .cool / .mcool / .hic -> windows                              ground truth from experimental Hi-C

For pairs / strip / contact the windows are either copied from a reference map set (--like, e.g. the
prediction, so GT and prediction get identical windows) or generated with --window-bp / --first / --step.
"""
from __future__ import annotations

import glob
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

from ..utils import LOG, normalize_chrom, parse_chroms, read_chrom_sizes
from .contact_maps import MapSet, dense_block, symmetrize, window_starts
from .sources import _sym_from_pixels, open_source


# ------------------------------------------------------------------------------------------ helpers
def _resize(mat: np.ndarray, n: int | None) -> np.ndarray:
    if not n or mat.shape[0] == n:
        return mat
    from skimage.transform import resize          # same call as the original C.Origami evaluation
    return resize(mat, (n, n), anti_aliasing=True)


def _window_plan(chrom: str, like: MapSet | None, chrom_len: int, resolution: int, window_bp: int | None,
                 first: int, step: int | None) -> tuple[list[int], int]:
    """(window starts, bins per window) for one chromosome."""
    if like is not None:
        if not like.has(chrom):
            return [], 0
        w = like.load(chrom)
        sizes = {m.shape[0] for m in w.values()}
        if len(sizes) != 1:
            raise ValueError(f"{like.path} {chrom}: windows of different sizes {sizes}")
        return sorted(w), sizes.pop()
    if not window_bp:
        raise ValueError("give --like <map set> or --window-bp")
    n = window_bp // resolution
    return window_starts(chrom_len, resolution, window_bp, n, first=first, step=step), n


def _cut_windows(full: sp.csr_matrix, starts: list[int], n_bins: int, resolution: int,
                 transform: str) -> dict[int, np.ndarray]:
    out = {}
    for s in starts:
        b0 = s // resolution
        m = dense_block(full, b0, b0 + n_bins, b0, b0 + n_bins)
        out[s] = np.log1p(np.clip(m, 0, None)) if transform == "log1p" else m
    return out


# ------------------------------------------------------------------------------------------ adapters
def from_npy_dir(src: str, out: str, resolution: int, pattern: str = "{prefix}{chrom}_{start}.npy",
                 prefix: str = "", chroms=None, resize: int | None = None, transform: str = "log1p",
                 name: str = "") -> None:
    """One .npy per window. `pattern` placeholders: {prefix}, {chrom}, {start}."""
    rx = re.compile("^" + re.escape(pattern).replace(re.escape("{prefix}"), re.escape(prefix))
                    .replace(re.escape("{chrom}"), r"(?P<chrom>(?:chr)?[0-9XY]+)")
                    .replace(re.escape("{start}"), r"(?P<start>\d+)") + "$")
    found: dict[str, dict[int, str]] = {}
    for f in os.listdir(src):
        m = rx.match(f)
        if m:
            found.setdefault(normalize_chrom(m.group("chrom")), {})[int(m.group("start"))] = os.path.join(src, f)
    want = set(parse_chroms(chroms))
    if not found:
        raise FileNotFoundError(f"no file in {src} matches {pattern!r} (prefix {prefix!r})")
    for chrom in sorted(found):
        if chrom not in want:
            continue
        w = {s: _resize(np.nan_to_num(np.squeeze(np.load(f)).astype(float), nan=0.0), resize)
             for s, f in sorted(found[chrom].items())}
        MapSet.write(out, chrom, w)
        LOG.info("%s: %d windows", chrom, len(w))
    MapSet.write_meta(out, {"resolution": resolution, "transform": transform, "name": name,
                            "source": f"npy-dir {src}"})


def from_npz_keys(src: str, out: str, resolution: int, chroms=None, resize: int | None = None,
                  transform: str = "log1p", name: str = "") -> None:
    """One npz per chromosome with window starts as keys (e.g. gt_chr1.npz)."""
    ms = MapSet(src, resolution=resolution)
    for chrom in ms.chroms:
        if chrom not in parse_chroms(chroms):
            continue
        w = {s: _resize(np.nan_to_num(m.astype(float), nan=0.0), resize) for s, m in ms.load(chrom).items()}
        MapSet.write(out, chrom, w)
        LOG.info("%s: %d windows", chrom, len(w))
    MapSet.write_meta(out, {"resolution": resolution, "transform": transform, "name": name,
                            "source": f"npz-keys {src}"})


def from_pairs(pattern: str, out: str, resolution: int, like: str | None = None, window_bp: int | None = None,
               first: int = 0, step: int | None = None, chroms=None, chrom_sizes: str | None = None,
               columns=(0, 1, 2), sep: str | None = None, header: bool = False, value_transform: str = "none",
               transform: str = "log1p", name: str = "") -> None:
    """Long table per chromosome (start1, start2, value); `pattern` contains {chrom} (e.g. chr1) or {num} (1).

    value_transform: what to do with the table values before cutting windows
        none  -> keep (use when the table is already log(count + 1), e.g. Epiphany output)
        log1p -> log(value + 1)
    """
    sizes = read_chrom_sizes(chrom_sizes)
    ref = MapSet(like) if like else None
    for chrom in parse_chroms(chroms):
        f = pattern.format(chrom=chrom, num=chrom[3:])
        hits = glob.glob(f)
        if not hits:
            LOG.warning("%s: no file %s, skipped", chrom, f)
            continue
        d = pd.read_csv(hits[0], sep=sep or r"\s+|,", engine="python", header=0 if header else None,
                        usecols=list(columns))
        d.columns = ["s1", "s2", "v"]
        n = -(-sizes[chrom] // resolution)
        v = d["v"].to_numpy(float)
        if value_transform == "log1p":
            v = np.log1p(v)
        full = _sym_from_pixels(d["s1"].to_numpy(np.int64) // resolution, d["s2"].to_numpy(np.int64) // resolution, v, n)
        starts, nb = _window_plan(chrom, ref, sizes[chrom], resolution, window_bp, first, step)
        MapSet.write(out, chrom, _cut_windows(full, starts, nb, resolution, "none"))
        LOG.info("%s: %d windows", chrom, len(starts))
    MapSet.write_meta(out, {"resolution": resolution, "transform": transform, "name": name,
                            "source": f"pairs {pattern}"})


def strip_to_pixels(mat: np.ndarray, resolution: int, window_bp: int, first: int) -> pd.DataFrame:
    """ChromaFold strip -> (bin_i, bin_j, value), duplicates averaged.

    Row r describes the centre bin c = (first + r * resolution + window_bp) / resolution:
      columns 0..b-1   -> contacts (c - b + k, c)
      columns b..2b-1  -> contacts (c, c + 1 + k)
    (same coordinates as the original chromafold_convert_pred.py).
    """
    n_rows, two_b = mat.shape
    b = two_b // 2
    centre = (first + np.arange(n_rows) * resolution + window_bp) // resolution
    k = np.arange(b)
    i1 = centre[:, None] - b + k[None, :]
    j1 = np.broadcast_to(centre[:, None], (n_rows, b))
    i2 = np.broadcast_to(centre[:, None], (n_rows, b))
    j2 = centre[:, None] + 1 + k[None, :]
    px = pd.DataFrame({"i": np.concatenate([i1, i2], 1).ravel(), "j": np.concatenate([j1, j2], 1).ravel(),
                       "v": mat.ravel().astype(float)})
    px = px[px["i"] >= 0]
    return px.groupby(["i", "j"], as_index=False)["v"].mean()


def from_strip(pattern: str, out: str, resolution: int = 10000, window_bp: int = 2_000_000, first: int = 2_000_000,
               like: str | None = None, out_window_bp: int | None = 2_000_000, step: int | None = None,
               chroms=None, chrom_sizes: str | None = None, denorm_table: str | None = None,
               transform: str = "none", name: str = "") -> None:
    """ChromaFold strip prediction (`pattern` with {chrom}, e.g. prediction_K562_{chrom}.npz).

    denorm_table: optional ChromaFold ground-truth table (<dataset>_10000_result.txt.gz with columns
    chrI, startI, chrJ, startJ, mu, sdev) to turn the z-scored prediction back into the GT scale
    (pred = z * sdev + mu), as done in the original evaluation.
    """
    sizes = read_chrom_sizes(chrom_sizes)
    ref = MapSet(like) if like else None
    dn = pd.read_csv(denorm_table, sep="\t") if denorm_table else None
    for chrom in parse_chroms(chroms):
        hits = glob.glob(pattern.format(chrom=chrom, num=chrom[3:]))
        if not hits:
            LOG.warning("%s: no strip file, skipped", chrom)
            continue
        with np.load(hits[0]) as z:
            mat = z[z.files[0]]
        px = strip_to_pixels(mat, resolution, window_bp, first)
        if dn is not None:
            g = dn[(dn["chrI"] == chrom) & (dn["chrJ"] == chrom)][["startI", "startJ", "mu", "sdev"]].copy()
            g["i"], g["j"] = g["startI"] // resolution, g["startJ"] // resolution
            px = px.merge(g[["i", "j", "mu", "sdev"]], on=["i", "j"], how="inner")
            px["v"] = px["v"] * px["sdev"] + px["mu"]
        n = -(-sizes[chrom] // resolution)
        full = _sym_from_pixels(px["i"].to_numpy(), px["j"].to_numpy(), px["v"].to_numpy(), n)
        starts, nb = _window_plan(chrom, ref, sizes[chrom], resolution, out_window_bp, first, step)
        MapSet.write(out, chrom, _cut_windows(full, starts, nb, resolution, "none"))
        LOG.info("%s: %d windows", chrom, len(starts))
    MapSet.write_meta(out, {"resolution": resolution, "transform": transform, "name": name,
                            "source": f"strip {pattern}"})


def from_contact(path: str, out: str, resolution: int, like: str | None = None, window_bp: int | None = None,
                 first: int = 0, step: int | None = None, chroms=None, balance: bool = False,
                 norm: str = "NONE", transform: str = "log1p", resize: int | None = None, name: str = "") -> None:
    """Experimental Hi-C (.cool / .mcool / .hic) -> windows; transform log1p = log(count + 1)
    (the ground truth of the original evaluation: raw counts, log(count + 1))."""
    src = open_source(path, resolution, balance=balance, norm=norm)
    ref = MapSet(like) if like else None
    out_res = resolution
    for chrom in parse_chroms(chroms):
        if chrom not in src.chroms:
            LOG.warning("%s not in %s, skipped", chrom, path)
            continue
        length = src.n_bins(chrom) * resolution
        starts, nb = _window_plan(chrom, ref, length, resolution, window_bp, first, step)
        if not starts:
            continue
        size = resize
        if ref is not None and ref.resolution and ref.resolution != resolution:
            # prediction on another grid (e.g. C.Origami 8192 bp): cut the same genomic span at the
            # resolution of the Hi-C file, then resize to the prediction size (as the original hic2npy +
            # evaluate.py did with skimage resize)
            size = nb
            nb = -(-nb * ref.resolution // resolution)
            out_res = ref.resolution
        elif resize:
            out_res = (window_bp or nb * resolution) // resize
        w = _cut_windows(src.matrix(chrom), starts, nb, resolution, transform)
        if size:
            w = {k: _resize(v, size) for k, v in w.items()}
        MapSet.write(out, chrom, w)
        LOG.info("%s: %d windows", chrom, len(w))
    MapSet.write_meta(out, {"resolution": out_res, "transform": transform, "name": name,
                            "source": f"contact {path} ({resolution} bp)"})


ADAPTERS = {"npy-dir": from_npy_dir, "npz-keys": from_npz_keys, "pairs": from_pairs,
            "strip": from_strip, "contact": from_contact}
