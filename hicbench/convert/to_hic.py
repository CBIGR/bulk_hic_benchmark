"""Map set (predicted windows) -> BEDPE -> .hic (juicer tools) and/or .cool (cooler).

The windows of every chromosome are put together (overlaps: the later window wins, as in the original
npy2bedpe / npz2bedpe scripts, or averaged with agg="mean") and written as two BEDPE files in juicer's
"short with score" format (one contact per line):

    0  <chrom>  <pos1>  0  0  <chrom>  <pos2>  1  <value>

    <prefix>_count.bedpe   counts   = expm1(value) when the map set stores log(count + 1)
    <prefix>_norm.bedpe    values as stored (log space)
Negative values are shifted so the minimum is 0 (juicer drops negative scores), as in the originals.

Then, for each BEDPE (unless --no-hic):
    java -Xmx<mem> -jar juicer_tools.jar pre -d -r <res> -k KR -v <bedpe> <prefix>_<kind>.hic <chrom.sizes>
which is the command used for the manuscript (loop callers then read <prefix>_count.hic / _norm.hic).

Only the upper triangle is written by default (juicer stores one triangle; writing both doubles every
off-diagonal contact). Use both_triangles=True to reproduce the original files exactly.
"""
from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

from ..io.contact_maps import MapSet, assemble_chromosome, symmetrize
from ..utils import LOG, parse_chroms, read_chrom_sizes


class MapConverter:
    def __init__(self, map_dir: str, resolution: int | None = None, chrom_sizes: str | None = None,
                 chroms=None, agg: str = "last", both_triangles: bool = False, strip_chr: bool | None = None):
        self.ms = MapSet(map_dir, resolution)
        self.res = int(self.ms.resolution or 0)
        if not self.res:
            raise ValueError("resolution unknown (metadata.json or --res)")
        self.chrom_sizes_file = chrom_sizes
        self.sizes = read_chrom_sizes(chrom_sizes)
        self.chroms = [c for c in parse_chroms(chroms) if self.ms.has(c) and c in self.sizes]
        if strip_chr is None:          # chromosome names as in the chrom.sizes file (juicer must find them)
            first = open(chrom_sizes).readline().split("\t")[0] if chrom_sizes else "1"
            strip_chr = not first.startswith("chr")
        self.agg, self.both, self.strip_chr = agg, both_triangles, strip_chr

    # ------------------------------------------------------------------ BEDPE
    def write_bedpe(self, prefix: str, kinds=("count", "norm")) -> dict[str, Path]:
        prefix = Path(prefix)
        prefix.parent.mkdir(parents=True, exist_ok=True)
        files = {k: Path(f"{prefix}_{k}.bedpe") for k in kinds}
        mins = {k: np.inf for k in kinds}
        first = True
        for chrom in self.chroms:
            n = -(-self.sizes[chrom] // self.res)
            m = assemble_chromosome(self.ms.load(chrom), self.res, n, agg=self.agg, upper_only=True)
            if self.both:
                m = symmetrize(m)
            m = m.tocoo()
            label = chrom[3:] if self.strip_chr else chrom
            for k in kinds:
                v = m.data if k == "norm" else self.ms.to_counts(m.data)
                df = pd.DataFrame({"s1": 0, "c1": label, "p1": m.row.astype(np.int64) * self.res, "f1": 0, "f2": 0,
                                   "c2": label, "p2": m.col.astype(np.int64) * self.res, "f3": 1, "v": v})
                df.to_csv(files[k], sep="\t", header=False, index=False, mode="w" if first else "a")
                mins[k] = min(mins[k], float(v.min()) if len(v) else np.inf)
            first = False
            LOG.info("%s: %d contacts", chrom, m.nnz)
        for k, f in files.items():
            if np.isfinite(mins[k]) and mins[k] < 0:
                LOG.info("%s: negative minimum %.4g, shifting all values by %.4g", f.name, mins[k], -mins[k])
                self._shift(f, -mins[k])
        return files

    @staticmethod
    def _shift(path: Path, shift: float):
        tmp = path.with_suffix(".tmp")
        with open(tmp, "w") as out:
            for chunk in pd.read_csv(path, sep="\t", header=None, chunksize=5_000_000, dtype={1: str, 5: str}):
                chunk[8] = chunk[8] + shift
                chunk.to_csv(out, sep="\t", header=False, index=False)
        tmp.replace(path)

    # ------------------------------------------------------------------ .hic
    def bedpe_to_hic(self, bedpe: Path, hic: Path, juicer_jar: str, java_mem: str = "32g", norm: str = "KR",
                     extra_args: list[str] | None = None) -> Path:
        if shutil.which("java") is None:
            raise FileNotFoundError("java not found (needed for juicer tools pre)")
        if not self.chrom_sizes_file:
            raise ValueError("juicer pre needs a chrom.sizes file (--chrom-sizes)")
        cmd = ["java", f"-Xmx{java_mem}", "-jar", juicer_jar, "pre", "-d", "-r", str(self.res)]
        if norm:
            cmd += ["-k", norm]
        cmd += ["-v"] + (extra_args or []) + [str(bedpe), str(hic), self.chrom_sizes_file]
        LOG.info("running: %s", " ".join(cmd))
        subprocess.run(cmd, check=True)
        return hic

    # ------------------------------------------------------------------ .cool
    def to_cool(self, cool: str, kind: str = "count") -> str:
        import cooler
        bins = cooler.binnify(pd.Series({c: self.sizes[c] for c in self.chroms}), self.res)
        offsets = {c: int(i) for c, i in bins.groupby("chrom", sort=False).apply(lambda d: d.index[0]).items()}
        parts = []
        for chrom in self.chroms:
            n = -(-self.sizes[chrom] // self.res)
            m = assemble_chromosome(self.ms.load(chrom), self.res, n, agg=self.agg, upper_only=True).tocoo()
            v = m.data if kind == "norm" else self.ms.to_counts(m.data)
            parts.append(pd.DataFrame({"bin1_id": m.row + offsets[chrom], "bin2_id": m.col + offsets[chrom],
                                       "count": v}))
        px = pd.concat(parts, ignore_index=True).sort_values(["bin1_id", "bin2_id"])
        cooler.create_cooler(cool, bins, px, dtypes={"count": float}, ordered=True)
        LOG.info("saved %s", cool)
        return cool

    def run(self, prefix: str, hic: bool = True, cool: bool = False, juicer_jar: str | None = None,
            java_mem: str = "32g", norm: str = "KR", kinds=("count", "norm"), keep_bedpe: bool = True) -> dict:
        out = {"bedpe": self.write_bedpe(prefix, kinds)}
        if hic:
            if not juicer_jar:
                raise ValueError("--juicer-jar is required to write .hic (or use --no-hic)")
            out["hic"] = {k: self.bedpe_to_hic(b, Path(f"{prefix}_{k}.hic"), juicer_jar, java_mem, norm)
                          for k, b in out["bedpe"].items()}
        if cool:
            out["cool"] = {k: self.to_cool(f"{prefix}_{k}.cool", k) for k in kinds}
        if not keep_bedpe:
            for b in out["bedpe"].values():
                b.unlink()
        return out
