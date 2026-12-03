"""Small helpers shared by every module."""
from __future__ import annotations

import logging
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd

LOG = logging.getLogger("hicbench")

# hg38 autosomes (UCSC), used when no chrom.sizes file is given
HG38_SIZES = {
    "chr1": 248956422, "chr2": 242193529, "chr3": 198295559, "chr4": 190214555,
    "chr5": 181538259, "chr6": 170805979, "chr7": 159345973, "chr8": 145138636,
    "chr9": 138394717, "chr10": 133797422, "chr11": 135086622, "chr12": 133275309,
    "chr13": 114364328, "chr14": 107043718, "chr15": 101991189, "chr16": 90338345,
    "chr17": 83257441, "chr18": 80373285, "chr19": 58617616, "chr20": 64444167,
    "chr21": 46709983, "chr22": 50818468,
}
AUTOSOMES = list(HG38_SIZES)


def setup_logging(verbose: bool = False) -> None:
    logging.basicConfig(level=logging.DEBUG if verbose else logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s", datefmt="%H:%M:%S")


def read_chrom_sizes(path: str | None = None, chroms: list[str] | None = None) -> dict[str, int]:
    """chrom -> length from a UCSC chrom.sizes file (default: hg38 autosomes)."""
    if path is None:
        sizes = dict(HG38_SIZES)
    else:
        d = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1], names=["chrom", "size"])
        sizes = {normalize_chrom(c): int(s) for c, s in zip(d["chrom"], d["size"])}
    if chroms:
        missing = [c for c in chroms if c not in sizes]
        if missing:
            raise KeyError(f"chromosomes not in chrom sizes: {missing}")
        sizes = {c: sizes[c] for c in chroms}
    return sizes


def normalize_chrom(c) -> str:
    """'1' / 1 / 'chr1' -> 'chr1'."""
    c = str(c).strip()
    if re.fullmatch(r"\d+\.0", c):                 # '18.0' (number column read as float)
        c = c[:-2]
    return c if c.startswith("chr") else f"chr{c}"


def chrom_order(c: str) -> tuple:
    """sort key: chr1 < chr2 < ... < chr22 < chrX."""
    m = re.match(r"chr(\d+)$", c)
    return (0, int(m.group(1))) if m else (1, c)


def parse_chroms(arg) -> list[str]:
    """'chr1,chr2' / ['chr1'] / 'all' / None -> list of chromosome names (None/'all' = hg38 autosomes)."""
    if arg is None or arg == "all" or arg == ["all"]:
        return list(AUTOSOMES)
    if isinstance(arg, str):
        arg = [x for x in re.split(r"[,\s]+", arg) if x]
    return [normalize_chrom(c) for c in arg]


def new_filename(path: str | Path) -> str:
    """path, or path_2, path_3, ... if it exists (outputs are never overwritten unless asked)."""
    path = str(path)
    if not os.path.exists(path):
        return path
    root, ext = os.path.splitext(path)
    k = 2
    while os.path.exists(f"{root}_{k}{ext}"):
        k += 1
    return f"{root}_{k}{ext}"


def out_path(path: str | Path, overwrite: bool = False) -> str:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    return str(path) if overwrite else new_filename(path)


def _with_ext(path: str | Path, ext: str) -> str:
    """replace a table extension (.csv / .tsv / .xlsx) only; dots in names such as 'C.Origami' are kept."""
    base = str(path)
    for e in (".csv", ".tsv", ".xlsx"):
        if base.endswith(e):
            base = base[: -len(e)]
    return base + ext


def save_table(df: pd.DataFrame, path: str | Path, fmt: str = "csv", overwrite: bool = False,
               index: bool = False) -> str:
    """Save a table as csv / tsv / xlsx (extension replaced by `fmt`). Returns the written path."""
    ext = {"csv": ".csv", "tsv": ".tsv", "xlsx": ".xlsx"}[fmt]
    target = out_path(_with_ext(path, ext), overwrite)
    if fmt == "xlsx":
        df.to_excel(target, index=index)
    else:
        df.to_csv(target, sep="\t" if fmt == "tsv" else ",", index=index)
    LOG.info("saved %s", target)
    return target


def save_workbook(sheets: dict[str, pd.DataFrame], path: str | Path, overwrite: bool = False) -> str | None:
    """All tables in one Excel file (one sheet per table). Needs openpyxl; skipped with a warning if missing."""
    try:
        import openpyxl  # noqa: F401
    except ImportError:
        LOG.warning("openpyxl not installed: Excel workbook %s not written (csv files are)", path)
        return None
    target = out_path(_with_ext(path, ".xlsx"), overwrite)
    with pd.ExcelWriter(target) as xw:
        for name, df in sheets.items():
            if df is not None and len(df):
                df.to_excel(xw, sheet_name=name[:31], index=False)
    LOG.info("saved %s", target)
    return target


def stars(p) -> str:
    if p is None or p != p:
        return ""
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"


def load_config(path: str | None) -> dict:
    """YAML (or JSON) configuration file -> dict ({} if no path)."""
    if not path:
        return {}
    import yaml
    with open(path) as fh:
        cfg = yaml.safe_load(fh) or {}
    return cfg


def to_binary(series: pd.Series) -> pd.Series:
    """0/1 from int, float, bool or text ('1', 'True', 'yes'); missing -> 0."""
    if series.dtype == bool:
        return series.astype(int)
    num = pd.to_numeric(series, errors="coerce")
    txt = series.astype(str).str.strip().str.lower().isin(["true", "yes", "y"])
    return ((num.fillna(0) > 0) | txt).astype(int)


def mean_se(values) -> dict:
    """mean, standard error, 95 % normal CI (as in the original evaluation scripts; NaN ignored)."""
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    n = len(v)
    if n == 0:
        return {"mean": np.nan, "se": np.nan, "upper": np.nan, "lower": np.nan, "n": 0}
    m = float(v.mean())
    se = float(v.std(ddof=1) / np.sqrt(n)) if n > 1 else np.nan
    return {"mean": m, "se": se, "upper": m + 1.96 * se, "lower": m - 1.96 * se, "n": n}
