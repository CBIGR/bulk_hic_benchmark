"""Read loop calls of any loop caller into one table format.

Output columns: chr1, x1, x2, chr2, y1, y2  (+ q if the caller reports a q-value / FDR / p-value),
anchor 1 = the left anchor (x1 <= y1), chromosome names with 'chr' prefix, intra-chromosomal loops only.

Supported formats (caller=auto detects them from the header):
    sip       SIP Loops.txt            chromosome1 x1 x2 chromosome2 y1 y2 ... FDR
    hiccups   HiCCUPS (merged_)loops.bedpe  #chr1 x1 x2 chr2 y1 y2 ... fdrBL fdrDonut fdrH fdrV
    mustache  Mustache .tsv            BIN1_CHR BIN1_START BIN1_END BIN2_CHROMOSOME BIN2_START BIN2_END FDR ...
    lasca     LASCA .bedpe (one file per chromosome is fine: give a folder or a glob)
    bedpe     any tab / comma separated file whose first 6 columns are chr1 s1 e1 chr2 s2 e2
    annotated an annotated table written by hicbench (or *_loops_with_annotation.csv): extra columns kept
"""
from __future__ import annotations

import glob
import os

import numpy as np
import pandas as pd

from ..utils import LOG, normalize_chrom

COORDS = ["chr1", "x1", "x2", "chr2", "y1", "y2"]
Q_COLUMNS = ["q", "fdr", "qvalue", "q_value", "fdrdonut", "fdrbl", "p", "pvalue"]


def _read_any(path: str) -> pd.DataFrame:
    """read a delimited file; header detected from the 2nd field (numeric = no header)."""
    with open(path) as fh:
        lines = [ln for ln in (fh.readline() for _ in range(50)) if ln.strip()]
    lines_nc = [ln for ln in lines if not ln.startswith("# ")]     # HiCCUPS comment line '# juicer_tools...'
    first = lines_nc[0] if lines_nc else ""
    sep = "," if first.count(",") > first.count("\t") else "\t"
    fields = first.rstrip("\n").lstrip("#").split(sep)
    has_header = len(fields) > 1 and not fields[1].strip().lstrip("-").replace(".", "", 1).isdigit()
    d = pd.read_csv(path, sep=sep, header=0 if has_header else None, low_memory=False)
    if has_header:
        d.columns = [str(c).lstrip("#").strip() for c in d.columns]
    d = d[~d.iloc[:, 0].astype(str).str.startswith("#")]           # drop comment rows
    return d


def _pick_q(d: pd.DataFrame) -> pd.Series | None:
    low = {str(c).lower(): c for c in d.columns}
    for name in Q_COLUMNS:
        if name in low:
            return pd.to_numeric(d[low[name]], errors="coerce")
    return None


def read_loop_file(path: str, caller: str = "auto", autosomes_only: bool = True, keep_extra: bool = False,
                   chroms: list[str] | None = None, intra_only: bool = True, dedupe: bool = True) -> pd.DataFrame:
    """Read one loop file (or a folder / glob of per-chromosome files) -> standard loop table.

    For reference (ChIA-PET / HiChIP) loops use intra_only=False, autosomes_only=False, dedupe=False:
    the recovery rate is computed over ALL reference loops, as in the original recovery analysis."""
    files = sorted(glob.glob(os.path.join(path, "*"))) if os.path.isdir(path) else sorted(glob.glob(path))
    files = [f for f in files if os.path.isfile(f) and not f.endswith((".log", ".txt.gz.tbi"))]
    if not files:
        raise FileNotFoundError(path)
    parts = [_read_one(f, caller, keep_extra) for f in files]
    d = pd.concat([p for p in parts if len(p)], ignore_index=True) if any(len(p) for p in parts) else parts[0]
    n0 = len(d)
    if intra_only:
        d = d[d["chr1"] == d["chr2"]]                               # intra-chromosomal only
    if autosomes_only:
        d = d[d["chr1"].str.fullmatch(r"chr\d+") & d["chr2"].str.fullmatch(r"chr\d+")]
    if chroms:
        d = d[d["chr1"].isin(chroms)]
    if dedupe:
        d = d.drop_duplicates(COORDS)
    d = d.reset_index(drop=True)
    LOG.debug("%s: %d loops read, %d kept", path, n0, len(d))
    return d


def _read_one(path: str, caller: str, keep_extra: bool) -> pd.DataFrame:
    d = _read_any(path)
    cols = [str(c) for c in d.columns]
    if caller == "auto":
        low = [c.lower() for c in cols]
        if "chromosome1" in low:
            caller = "sip"
        elif "bin1_chr" in low:
            caller = "mustache"
        elif {"chr1", "x1", "y1"} <= set(low):
            caller = "annotated" if any(c.startswith(("anchor1_", "is_matched")) for c in low) else "hiccups"
        else:
            caller = "bedpe"
    if caller == "annotated" or (keep_extra and {"chr1", "x1", "x2", "chr2", "y1", "y2"} <= set(cols)):
        out = d.copy()
    else:
        out = d.iloc[:, :6].copy()
        out.columns = COORDS
        q = _pick_q(d)
        if q is not None:
            out["q"] = q.values
    for c in ["chr1", "chr2"]:
        out[c] = out[c].map(normalize_chrom)
    for c in ["x1", "x2", "y1", "y2"]:
        out[c] = pd.to_numeric(out[c], errors="coerce")
    out = out.dropna(subset=["x1", "x2", "y1", "y2"])
    for c in ["x1", "x2", "y1", "y2"]:
        out[c] = out[c].astype(np.int64)
    swap = out["x1"] > out["y1"]                                    # anchor 1 = left anchor
    if swap.any() and caller != "annotated":                        # annotated: anchor columns stay paired
        a = out.loc[swap, ["chr1", "x1", "x2"]].values
        out.loc[swap, ["chr1", "x1", "x2"]] = out.loc[swap, ["chr2", "y1", "y2"]].values
        out.loc[swap, ["chr2", "y1", "y2"]] = a
    return out


def read_loop_sets(spec: dict, caller: str = "auto", **kw) -> dict[str, pd.DataFrame]:
    """{set name: path} -> {set name: loop table}."""
    return {name: read_loop_file(p, caller=caller, **kw) for name, p in spec.items()}
