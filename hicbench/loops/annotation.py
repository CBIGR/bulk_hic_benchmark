"""Annotate loop anchors (same definitions as the CollecTRI.py annotation script of the manuscript).

    anchor{1,2}_genes        genes whose body overlaps the anchor (GTF feature 'gene', gene_name)
    anchor{1,2}_is_promoter  anchor overlaps a promoter = transcript TSS +/- promoter_window bp
    anchor{1,2}_is_enhancer  anchor overlaps an enhancer of the enhancer BED file
    TF_anchor{1,2}           TFs with a ChIP-Atlas peak in the anchor (comma separated, sorted)
    TFs_in_loop              TFs of both anchors
    enhancer_promoter        loop with an enhancer-promoter (E-P) anchor configuration:
                             (E at one anchor and P at the other) or (E and P at the same anchor)

All unique anchors of all loop sets are annotated together, so each resource file is read once.
"""
from __future__ import annotations

import re

import numpy as np
import pandas as pd

from ..utils import LOG, normalize_chrom
from .intervals import interval_join

ANNOT_COLS = ["anchor1_genes", "anchor2_genes", "anchor1_is_promoter", "anchor2_is_promoter",
              "anchor1_is_enhancer", "anchor2_is_enhancer", "TF_anchor1", "TF_anchor2", "TFs_in_loop"]


def read_gtf(path: str, promoter_window: int = 2000):
    """-> genes DataFrame[chrom, start, end, gene_name], promoters DataFrame[chrom, start, end]."""
    rows = []
    for chunk in pd.read_csv(path, sep="\t", header=None, comment="#", usecols=[0, 2, 3, 4, 6, 8],
                             names=["chrom", "feature", "start", "end", "strand", "attr"], chunksize=500_000):
        rows.append(chunk[chunk["feature"].isin(["gene", "transcript"])])
    g = pd.concat(rows, ignore_index=True)
    g["chrom"] = g["chrom"].map(normalize_chrom)
    g["gene_name"] = g["attr"].str.extract(r'gene_name "([^"]+)"', expand=False)
    genes = g[g["feature"] == "gene"][["chrom", "start", "end", "gene_name"]].dropna().reset_index(drop=True)
    tx = g[g["feature"] == "transcript"]
    tss = np.where(tx["strand"] == "+", tx["start"], tx["end"])
    prom = pd.DataFrame({"chrom": tx["chrom"].values, "start": tss - promoter_window, "end": tss + promoter_window})
    prom = prom[prom["end"] > 0].drop_duplicates().reset_index(drop=True)
    prom["start"] = prom["start"].clip(lower=0)
    LOG.info("GTF: %d genes, %d promoters (TSS +/- %d bp)", len(genes), len(prom), promoter_window)
    return genes, prom


def read_bed(path: str) -> pd.DataFrame:
    d = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], comment="#")
    d = d[pd.to_numeric(d[1], errors="coerce").notna()]
    d.columns = ["chrom", "start", "end"]
    d["chrom"] = d["chrom"].map(normalize_chrom)
    return d.astype({"start": np.int64, "end": np.int64}).reset_index(drop=True)


_TF_RX = re.compile(r"Name=([^%;]+)")


def chipatlas_tfs_at(anchors: pd.DataFrame, path: str, chunksize: int = 2_000_000,
                     bin_size: int = 1_000_000) -> dict[int, set]:
    """anchor id -> set of TFs with a ChIP-Atlas peak in the anchor.

    `path`: ChIP-Atlas peak BED (e.g. Oth.Bld.10.AllAg.K-562.bed: column 4 holds 'ID=...;Name=TF%20(@...)'),
    or a simple 4-column BED chrom/start/end/TF. Read in chunks; only peaks near an anchor are kept.
    """
    keys = pd.Index(pd.concat([anchors["chrom"] + ":" + (anchors["start"] // bin_size).astype(str),
                               anchors["chrom"] + ":" + ((anchors["end"] - 1) // bin_size).astype(str)]).unique())
    out: dict[int, set] = {}
    n_peaks = 0
    opener = __import__("gzip").open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        n_skip = 0
        for line in fh:
            if line.startswith(("track", "#", "browser")):
                n_skip += 1
            else:
                break
    reader = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2, 3], skiprows=n_skip,
                         chunksize=chunksize, dtype={0: str, 3: str})
    for chunk in reader:
        chunk.columns = ["chrom", "start", "end", "name"]
        chunk["start"], chunk["end"] = chunk["start"].astype(np.int64), chunk["end"].astype(np.int64)
        if not chunk["chrom"].iloc[0].startswith("chr"):
            chunk["chrom"] = chunk["chrom"].map(normalize_chrom)
        k1 = chunk["chrom"] + ":" + (chunk["start"] // bin_size).astype(str)
        k2 = chunk["chrom"] + ":" + ((chunk["end"] - 1) // bin_size).astype(str)
        chunk = chunk[k1.isin(keys) | k2.isin(keys)].reset_index(drop=True)
        n_peaks += len(chunk)
        if chunk.empty:
            continue
        m = chunk["name"].str.extract(_TF_RX, expand=False)
        chunk["tf"] = m.fillna(chunk["name"]).str.split("%").str[0].str.strip()
        chunk["id"] = np.arange(len(chunk))
        j = interval_join(anchors, chunk[["chrom", "start", "end", "id"]])
        for a, b in zip(j["id_a"], j["id_b"]):
            out.setdefault(int(a), set()).add(chunk.at[b, "tf"])
    LOG.info("ChIP-Atlas: %d peaks near anchors, %d anchors with >= 1 TF", n_peaks, len(out))
    return out


class AnchorAnnotator:
    def __init__(self, gtf: str | None = None, enhancers: str | None = None, chipatlas: str | None = None,
                 promoter_window: int = 2000):
        self.gtf, self.enh, self.chip, self.pw = gtf, enhancers, chipatlas, promoter_window

    def annotate(self, loop_sets: dict[str, pd.DataFrame]) -> dict[str, pd.DataFrame]:
        """add the annotation columns to every loop table (sets that already have them are kept)."""
        todo = {k: v for k, v in loop_sets.items() if not set(ANNOT_COLS) <= set(v.columns)}
        if not todo:
            return loop_sets
        if not (self.gtf and self.enh and self.chip):
            raise ValueError("loop files without annotation need resources: gtf, enhancers, chipatlas "
                             f"(missing for: {list(todo)})")
        anchors = pd.concat([pd.DataFrame({"chrom": d[c], "start": d[s], "end": d[e]})
                             for d in todo.values() for c, s, e in [("chr1", "x1", "x2"), ("chr2", "y1", "y2")]])
        anchors = anchors.drop_duplicates().reset_index(drop=True)
        anchors["id"] = np.arange(len(anchors))
        LOG.info("annotating %d unique anchors of %d loop sets", len(anchors), len(todo))

        genes, prom = read_gtf(self.gtf, self.pw)
        genes["id"] = np.arange(len(genes))
        jg = interval_join(anchors, genes[["chrom", "start", "end", "id"]])
        gene_names = genes["gene_name"].to_numpy()
        a_genes = jg.groupby("id_a")["id_b"].apply(lambda x: sorted(set(gene_names[x.to_numpy()]))).to_dict()
        prom["id"] = np.arange(len(prom))
        a_prom = set(interval_join(anchors, prom)["id_a"])
        enh = read_bed(self.enh)
        enh["id"] = np.arange(len(enh))
        a_enh = set(interval_join(anchors, enh)["id_a"])
        a_tf = chipatlas_tfs_at(anchors, self.chip)

        key = {(c, s, e): i for c, s, e, i in zip(anchors["chrom"], anchors["start"], anchors["end"], anchors["id"])}
        out = dict(loop_sets)
        for name, d in todo.items():
            d = d.copy()
            for side, (c, s, e) in {1: ("chr1", "x1", "x2"), 2: ("chr2", "y1", "y2")}.items():
                ids = [key[(a, b, x)] for a, b, x in zip(d[c], d[s], d[e])]
                d[f"anchor{side}_genes"] = [repr(a_genes.get(i, [])) for i in ids]
                d[f"anchor{side}_is_promoter"] = [i in a_prom for i in ids]
                d[f"anchor{side}_is_enhancer"] = [i in a_enh for i in ids]
                d[f"TF_anchor{side}"] = [",".join(sorted(a_tf[i])) if i in a_tf else np.nan for i in ids]
            both = [",".join(x for x in (a, b) if isinstance(x, str) and x)
                    for a, b in zip(d["TF_anchor1"], d["TF_anchor2"])]
            d["TFs_in_loop"] = [x if x else np.nan for x in both]
            out[name] = d
        return out


def enhancer_promoter(d: pd.DataFrame) -> pd.Series:
    e1, e2 = d["anchor1_is_enhancer"].astype(bool), d["anchor2_is_enhancer"].astype(bool)
    p1, p2 = d["anchor1_is_promoter"].astype(bool), d["anchor2_is_promoter"].astype(bool)
    return ((e1 & p2) | (e2 & p1) | (e1 & p1) | (e2 & p2)).astype(int)
