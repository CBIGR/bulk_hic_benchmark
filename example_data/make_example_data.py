"""Create the small synthetic example data set of hicbench (deterministic, seed 7).

    python example_data/make_example_data.py [--juicer juicer_tools.jar]   (from the repository root)

Genome: 5 small chromosomes (chr18-chr22, 14 Mb in total) at 10 kb; 3 cell lines (CellA, CellB, CellC).
Every cell line has TADs, 20 shared loops and 6 cell-specific loops. Three "models" predict the maps:

    GoodModel     the map of the cell line + noise (captures cell-specific loops)
    BlurModel     blurred map with weak loops (misses many loops)
    SeqModel      the AVERAGE map of the 3 cell lines, identical files for every cell line
                  (like a sequence-only model: it cannot be cell-type specific)

so the expected outcome is known: GoodModel > BlurModel / SeqModel on the map metrics and the loop
evidence; SeqModel has nCSI = 0 and invariance index > 1.

Files written (example_data/):
    genome.chrom.sizes
    hic/<cell>.cool                          experimental Hi-C (raw counts, 10 kb)
    hic/<cell>.hic                           the same counts as .hic (with --juicer <juicer_tools.jar>)
    predictions/GoodModel/<cell>/<chrom>_<start>.npy      one 100 x 100 window (log(count + 1))
    predictions/SeqModel/<cell>/<chrom>_<start>.npy
    predictions/BlurModel/<cell>/<chrom>.tsv.gz           long table start1 start2 value (Epiphany style)
    loops/<caller>/<cell>/<set>.<ext>        loop calls in the native format of SIP, HiCCUPS, Mustache, LASCA
    resources/genes.gtf.gz                   genes + transcripts (GENCODE-like)
    resources/<cell>_enhancers.bed
    resources/<cell>_chipatlas.bed           ChIP-Atlas style peaks (Name=TF%20(@%20cell))
    resources/collectri.csv                  TF,target
    resources/<cell>_knocktf.csv             gene,TF,label
    references/<cell>/CTCF_ChIA-PET.bedpe    reference loops (chr1 s1 e1 chr2 s2 e2 PET-count)
    references/<cell>/H3K27ac_HiChIP.bedpe
"""
from __future__ import annotations

import gzip
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter

ROOT = Path(__file__).resolve().parent
RES, MAXD, WIN = 10_000, 100, 100                  # 10 kb bins, contacts up to 1 Mb, 1-Mb windows
SIZES = {"chr18": 3_000_000, "chr19": 2_000_000, "chr20": 3_000_000, "chr21": 4_000_000, "chr22": 2_000_000}
CELLS = ["CellA", "CellB", "CellC"]
IDENTITY_TF = {"CellA": "GATA1", "CellB": "POU5F1", "CellC": "JUN"}
rng = np.random.default_rng(7)


# ------------------------------------------------------------------------------------------ genome design
def plant_loops():
    """non-overlapping loops (chrom, a, b) in bins, 15-60 bins (150-600 kb) apart."""
    used, loops = set(), []
    chroms = list(SIZES)
    while len(loops) < 20 + 6 * len(CELLS):
        c = chroms[rng.integers(len(chroms))]
        n = SIZES[c] // RES
        a = int(rng.integers(5, n - 70))
        b = a + int(rng.integers(15, 60))
        if b >= n - 5 or any((c, x) in used for x in range(a - 3, a + 4)) or any((c, x) in used for x in range(b - 3, b + 4)):
            continue
        used |= {(c, a), (c, b)}
        loops.append((c, a, b))
    shared = loops[:20]
    specific = {cell: loops[20 + 6 * k: 26 + 6 * k] for k, cell in enumerate(CELLS)}
    return shared, specific


SHARED, SPECIFIC = plant_loops()
TADS_BASE = {c: np.cumsum(rng.integers(30, 70, size=SIZES[c] // RES // 30 + 2)) for c in SIZES}
# every cell line moves about half of the TAD boundaries by 8-20 bins (cell-type-specific domains)
TADS = {cell: {c: np.sort(b + np.where(rng.random(len(b)) < 0.5, rng.choice([-1, 1], len(b)) * rng.integers(8, 21, len(b)), 0))
               for c, b in TADS_BASE.items()} for cell in CELLS}


def expected(chrom: str, loops, cell: str, loop_strength: float = 6.0) -> np.ndarray:
    """expected contacts lambda (dense n x n, symmetric; 0 beyond MAXD)."""
    n = SIZES[chrom] // RES
    i, j = np.indices((n, n))
    d = np.abs(i - j)
    lam = np.where(d <= MAXD, 60.0 / (1 + d) ** 0.9, 0.0)
    tad = np.searchsorted(TADS[cell][chrom], np.arange(n), side="right")
    lam *= np.where(tad[:, None] == tad[None, :], 2.5, 1.0)
    for c, a, b in loops:
        if c != chrom:
            continue
        for u in range(-2, 3):
            for v in range(-2, 3):
                f = 1 + loop_strength * np.exp(-(u * u + v * v) / 1.0)
                for x, y in [(a + u, b + v), (b + v, a + u)]:
                    if 0 <= x < n and 0 <= y < n:
                        lam[x, y] *= f
    return lam


def cell_loops(cell):
    return SHARED + SPECIFIC[cell]


# ------------------------------------------------------------------------------------------ Hi-C + predictions
def write_hic_and_predictions():
    import cooler
    (ROOT / "genome.chrom.sizes").write_text("".join(f"{c}\t{s}\n" for c, s in SIZES.items()))
    bins = cooler.binnify(pd.Series(SIZES), RES)
    off = {c: int(i) for c, i in zip(bins["chrom"].unique(), [bins.index[bins["chrom"] == c][0] for c in bins["chrom"].unique()])}
    lam_avg = {}
    for c in SIZES:
        lam_avg[c] = np.mean([expected(c, cell_loops(cell), cell) for cell in CELLS], axis=0)
    for cell in CELLS:
        px = []
        for c in SIZES:
            lam = expected(c, cell_loops(cell), cell)
            iu, ju = np.triu_indices(len(lam))
            keep = lam[iu, ju] > 0
            cnt = rng.poisson(lam[iu[keep], ju[keep]])
            nz = cnt > 0
            px.append(pd.DataFrame({"bin1_id": iu[keep][nz] + off[c], "bin2_id": ju[keep][nz] + off[c], "count": cnt[nz]}))
            # ---- predictions, 1-Mb windows
            starts = list(range(0, SIZES[c] - WIN * RES + 1, WIN * RES))
            good_dir = ROOT / "predictions" / "GoodModel" / cell
            seq_dir = ROOT / "predictions" / "SeqModel" / cell
            good_dir.mkdir(parents=True, exist_ok=True)
            seq_dir.mkdir(parents=True, exist_ok=True)
            blur_rows = []
            weak = expected(c, cell_loops(cell), cell, loop_strength=1.5)
            blur = gaussian_filter(np.log1p(weak), sigma=1.5)
            for s in starts:
                b0 = s // RES
                sl = slice(b0, b0 + WIN)
                noise = rng.normal(0, 0.25, (WIN, WIN))
                noise = (noise + noise.T) / 2
                good = np.clip(np.log1p(lam[sl, sl]) + noise, 0, None)
                np.save(good_dir / f"{c}_{s}.npy", good.astype(np.float16))
                seq_rng = np.random.default_rng(1000 * int(c[3:]) + b0)     # same noise in every cell line
                sn = seq_rng.normal(0, 0.25, (WIN, WIN))
                seq = np.clip(np.log1p(lam_avg[c][sl, sl]) + (sn + sn.T) / 2, 0, None)
                np.save(seq_dir / f"{c}_{s}.npy", seq.astype(np.float16))        # identical in every cell line
                bw = np.clip(blur[sl, sl] + noise, 0, None)
                ii, jj = np.triu_indices(WIN)
                blur_rows.append(pd.DataFrame({"start1": (b0 + ii) * RES, "start2": (b0 + jj) * RES,
                                               "value": np.round(bw[ii, jj], 3)}))
            bd = ROOT / "predictions" / "BlurModel" / cell
            bd.mkdir(parents=True, exist_ok=True)
            pd.concat(blur_rows).to_csv(bd / f"{c}.tsv.gz", sep="\t", header=False, index=False)
        (ROOT / "hic").mkdir(exist_ok=True)
        f = ROOT / "hic" / f"{cell}.cool"
        if f.exists():
            f.unlink()
        cooler.create_cooler(str(f), bins, pd.concat(px, ignore_index=True), ordered=True)


# ------------------------------------------------------------------------------------------ loop calls
DETECT = {   # set -> (p shared, p own specific, p specific of other cells, false positives)
    "Raw": (0.9, 0.9, 0.0, 2), "GoodModel": (0.8, 0.7, 0.05, 4), "BlurModel": (0.45, 0.2, 0.05, 6),
    "SeqModel": (0.6, 0.3, 0.3, 3)}
CALLERS = {"SIP": 0, "HiCCUPS": 0, "Mustache": 0, "LASCA": 0}           # caller -> anchor jitter (bins)


def call_loops(caller, cell, name):
    seed = sum(map(ord, caller + name)) * 31
    if name != "SeqModel":
        seed += sum(map(ord, cell))                       # SeqModel: same calls in every cell line
    r = np.random.default_rng(seed)
    ps, po, pother, nfp = DETECT[name]
    rows = []
    others = [lp for c2 in CELLS if c2 != cell for lp in SPECIFIC[c2]]
    pool = [(lp, ps) for lp in SHARED]
    if name == "SeqModel":
        pool += [(lp, po) for c2 in CELLS for lp in SPECIFIC[c2]]
    else:
        pool += [(lp, po) for lp in SPECIFIC[cell]] + [(lp, pother) for lp in others]
    for (c, a, b), p in pool:
        if r.random() < p:
            # a caller places a loop on the same pixel in every map: the anchor shift (0 or +-1 bin for
            # Mustache / LASCA) depends on the caller and the loop, not on the map
            j = CALLERS[caller]
            shift = np.random.default_rng(sum(map(ord, caller)) + 7 * a + b)
            a2, b2 = a + int(shift.integers(-j, j + 1)), b + int(shift.integers(-j, j + 1))
            rows.append((c, a2, b2, float(r.uniform(1e-6, 0.05))))
    for _ in range(nfp):
        c = list(SIZES)[r.integers(len(SIZES))]
        n = SIZES[c] // RES
        a = int(r.integers(5, n - 70))
        rows.append((c, a, a + int(r.integers(15, 60)), float(r.uniform(0.01, 0.1))))
    return rows


def write_loops():
    for caller in CALLERS:
        for cell in CELLS:
            d = ROOT / "loops" / caller / cell
            d.mkdir(parents=True, exist_ok=True)
            for name in DETECT:
                rows = call_loops(caller, cell, name)
                df = pd.DataFrame(rows, columns=["c", "a", "b", "q"]).sort_values(["c", "a"])
                s1, e1, s2, e2 = df["a"] * RES, (df["a"] + 1) * RES, df["b"] * RES, (df["b"] + 1) * RES
                num = df["c"].str[3:]
                if caller == "SIP":
                    out = pd.DataFrame({"chromosome1": num, "x1": s1, "x2": e1, "chromosome2": num, "y1": s2, "y2": e2,
                                        "color": "0,0,0", "APScoreAvg": 2.5, "FDR": df["q"].round(6)})
                    out.to_csv(d / f"{name}_Loops.txt", sep="\t", index=False)
                elif caller == "HiCCUPS":
                    out = pd.DataFrame({"#chr1": num, "x1": s1, "x2": e1, "chr2": num, "y1": s2, "y2": e2, "name": ".",
                                        "score": ".", "strand1": ".", "strand2": ".", "color": "0,255,255",
                                        "observed": 50, "fdrDonut": df["q"].round(6)})
                    with open(d / f"{name}_merged_loops.bedpe", "w") as fh:
                        fh.write("\t".join(out.columns) + "\n# juicer_tools version 1.22.01\n")
                        out.to_csv(fh, sep="\t", index=False, header=False)
                elif caller == "Mustache":
                    out = pd.DataFrame({"BIN1_CHR": df["c"], "BIN1_START": s1, "BIN1_END": e1, "BIN2_CHROMOSOME": df["c"],
                                        "BIN2_START": s2, "BIN2_END": e2, "FDR": df["q"].round(6), "DETECTION_SCALE": 1.5})
                    out.to_csv(d / f"{name}_mustache.tsv", sep="\t", index=False)
                else:                                       # LASCA: one bedpe per chromosome, no header
                    sub = d / name
                    sub.mkdir(exist_ok=True)
                    for c, g in df.groupby("c"):
                        ix = g.index
                        pd.DataFrame({0: c, 1: s1[ix], 2: e1[ix], 3: c, 4: s2[ix], 5: e2[ix], 6: g["q"].round(6)}).to_csv(
                            sub / f"LASCA_{c}_{RES}.bedpe", sep="\t", index=False, header=False)


# ------------------------------------------------------------------------------------------ resources
def write_resources():
    res = ROOT / "resources"
    res.mkdir(exist_ok=True)
    genes = []
    with gzip.open(res / "genes.gtf.gz", "wt") as fh:
        fh.write("##description: synthetic GENCODE-like annotation for the hicbench example\n")
        for c, L in SIZES.items():
            for k, s in enumerate(range(20_000, L - 60_000, 100_000)):
                name = f"G{c[3:]}_{k:02d}"
                strand = "+" if k % 2 == 0 else "-"
                e = s + 40_000
                attr = f'gene_id "ENSG_{name}"; gene_type "protein_coding"; gene_name "{name}";'
                fh.write(f"{c}\tSYN\tgene\t{s}\t{e}\t.\t{strand}\t.\t{attr}\n")
                fh.write(f"{c}\tSYN\ttranscript\t{s}\t{e}\t.\t{strand}\t.\t{attr} transcript_id \"ENST_{name}\";\n")
                genes.append((c, s, e, name))
    genes = pd.DataFrame(genes, columns=["c", "s", "e", "name"])

    def genes_at(c, b):
        g = genes[(genes.c == c) & (genes.s < (b + 1) * RES) & (genes.e > b * RES)]
        return list(g["name"])

    r = np.random.default_rng(11)
    collectri, tf_targets = set(), {}
    for cell in CELLS:
        enh, peaks, knock = [], [], []
        ident = IDENTITY_TF[cell]
        for c, a, b in cell_loops(cell):
            if r.random() < 0.7:                                    # CTCF at both anchors (convergent)
                for x in (a, b):
                    peaks.append((c, x * RES + 3000, x * RES + 3400, "CTCF"))
            if r.random() < 0.6:                                    # enhancer at anchor 1, identity TF bound
                enh.append((c, a * RES + 1000, a * RES + 4000))
                peaks.append((c, a * RES + 2000, a * RES + 2500, ident))
                peaks.append((c, a * RES + 2600, a * RES + 2900, "YY1"))
                peaks.append((c, b * RES + 5000, b * RES + 5400, "YY1"))
                for g in genes_at(c, b):                            # identity TF regulates a gene at anchor 2
                    collectri.add((ident, g))
                    if r.random() < 0.6:
                        knock.append((g, ident, 1))
        for _ in range(400):                                        # background peaks
            c = list(SIZES)[r.integers(len(SIZES))]
            s = int(r.integers(0, SIZES[c] - 1000))
            peaks.append((c, s, s + 300, ["CTCF", "MAX", "YY1", "TF_X"][r.integers(4)]))
        for _ in range(60):
            c = list(SIZES)[r.integers(len(SIZES))]
            s = int(r.integers(0, SIZES[c] - 5000))
            enh.append((c, s, s + 2000))
        pd.DataFrame(enh).sort_values([0, 1]).to_csv(res / f"{cell}_enhancers.bed", sep="\t", header=False, index=False)
        with open(res / f"{cell}_chipatlas.bed", "w") as fh:
            fh.write(f'track name="TFs and others (@ {cell})" url="http://chip-atlas.org/view?id=$$" gffTags="on"\n')
            for k, (c, s, e, tf) in enumerate(sorted(peaks)):
                fh.write(f"{c}\t{s}\t{e}\tID=SRX{k:06d};Name={tf}%20(@%20{cell});Title=synthetic\t500\t.\t{s}\t{e}\t0,0,0\n")
        kn = pd.DataFrame(knock, columns=["gene", "TF", "label"]).drop_duplicates()
        noise = pd.DataFrame({"gene": genes["name"].sample(30, random_state=1).values, "TF": IDENTITY_TF[cell], "label": 0})
        pd.concat([kn, noise]).to_csv(res / f"{cell}_knocktf.csv", index=False)
    extra = {(t, g) for t in ["MAX", "TF_X"] for g in genes["name"].sample(20, random_state=2)}
    pd.DataFrame(sorted(collectri | extra), columns=["source", "target"]).to_csv(res / "collectri.csv", index=False)


def write_references():
    r = np.random.default_rng(13)
    for cell in CELLS:
        d = ROOT / "references" / cell
        d.mkdir(parents=True, exist_ok=True)
        for assay, p, n_bg in [("CTCF_ChIA-PET", 0.85, 300), ("H3K27ac_HiChIP", 0.6, 200)]:
            rows = []
            for c, a, b in cell_loops(cell):
                if r.random() < p:
                    rows.append((c, a * RES, (a + 1) * RES, c, b * RES, (b + 1) * RES, int(r.integers(20, 200))))
            for _ in range(n_bg):
                c = list(SIZES)[r.integers(len(SIZES))]
                n = SIZES[c] // RES
                a = int(r.integers(0, n - 80))
                b = a + int(r.integers(3, 80))
                rows.append((c, a * RES, (a + 1) * RES, c, b * RES, (b + 1) * RES, int(r.integers(2, 30))))
            pd.DataFrame(rows).to_csv(d / f"{assay}.bedpe", sep="\t", header=False, index=False)


def write_dot_hic(juicer: str):
    """hic/<cell>.hic with the same counts as hic/<cell>.cool (juicer tools pre, KR normalisation)."""
    import subprocess
    import cooler
    for cell in CELLS:
        c = cooler.Cooler(str(ROOT / "hic" / f"{cell}.cool"))
        px = c.pixels(join=True)[:]
        bedpe = ROOT / "hic" / f"{cell}_short.txt"
        pd.DataFrame({"s1": 0, "c1": px["chrom1"], "p1": px["start1"], "f1": 0, "f2": 0, "c2": px["chrom2"],
                      "p2": px["start2"], "f3": 1, "v": px["count"]}).to_csv(bedpe, sep="\t", header=False, index=False)
        out = ROOT / "hic" / f"{cell}.hic"
        if out.exists():
            out.unlink()
        subprocess.run(["java", "-Xmx2g", "-jar", juicer, "pre", "-d", "-r", str(RES), "-k", "KR",
                        str(bedpe), str(out), str(ROOT / "genome.chrom.sizes")], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        bedpe.unlink()
        print("written", out)


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--juicer", default=None, help="juicer_tools jar: also write hic/<cell>.hic")
    args = ap.parse_args()
    os.chdir(ROOT)
    write_hic_and_predictions()
    write_loops()
    write_resources()
    write_references()
    pd.DataFrame([(c, a, b, "shared") for c, a, b in SHARED] +
                 [(c, a, b, cell) for cell in CELLS for c, a, b in SPECIFIC[cell]],
                 columns=["chrom", "bin1", "bin2", "category"]).to_csv(ROOT / "planted_loops.csv", index=False)
    if args.juicer:
        write_dot_hic(args.juicer)
    print("example data written to", ROOT)
