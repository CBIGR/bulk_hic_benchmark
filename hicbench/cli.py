"""hicbench command line.

    hicbench adapt        model output / experimental Hi-C  ->  standard map set (per-chromosome npz)
    hicbench performance  predicted vs ground-truth map set ->  per-window / per-chromosome metrics
    hicbench convert      map set -> BEDPE -> .hic (juicer tools) and / or .cool
    hicbench scc          whole-chromosome HiCRep SCC (.hic / .cool / .mcool / map set)
    hicbench loops        loop evidence analysis (YAML config)
    hicbench cellspec     cell-type specificity of predicted loops (YAML config)
    hicbench compare      model comparison with significance tests (YAML config)

Run `hicbench <command> --help` for the options of each command.
"""
from __future__ import annotations

import argparse
import sys

from . import __version__
from .utils import load_config, setup_logging


def _common(p):
    p.add_argument("-v", "--verbose", action="store_true", help="debug messages")


def _int_or_none(x):
    return None if x in (None, "", "none", "None") else int(float(x))


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="hicbench", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version=f"hicbench {__version__}")
    sub = ap.add_subparsers(dest="command", required=True)

    # ------------------------------------------------------------------ adapt
    p = sub.add_parser("adapt", help="write a standard map set from a model's output or a .hic/.cool",
                       formatter_class=argparse.RawDescriptionHelpFormatter,
                       description="kinds: npy-dir, npz-keys, pairs, strip, contact (see hicbench/io/adapters.py)")
    p.add_argument("kind", choices=["npy-dir", "npz-keys", "pairs", "strip", "contact"])
    p.add_argument("input", help="folder / file / file pattern with {chrom}")
    p.add_argument("output", help="output map-set folder")
    p.add_argument("--res", type=int, required=True, help="resolution (bp per bin) of the windows")
    p.add_argument("--chroms", default=None, help="comma separated (default chr1-chr22)")
    p.add_argument("--transform", default="log1p", choices=["log1p", "none"],
                   help="value scale of the written windows (contact: applied; others: recorded)")
    p.add_argument("--name", default="", help="label stored in metadata.json")
    p.add_argument("--pattern", default="{prefix}{chrom}_{start}.npy", help="npy-dir: file name pattern")
    p.add_argument("--prefix", default="", help="npy-dir: file name prefix, e.g. gt_")
    p.add_argument("--resize", type=int, default=None, help="resize every window to N x N bins (skimage)")
    p.add_argument("--like", default=None, help="pairs/strip/contact: copy the windows of this map set")
    p.add_argument("--window-bp", type=int, default=None, help="pairs/strip/contact: window size (bp)")
    p.add_argument("--first", type=int, default=0, help="start of the first window (bp)")
    p.add_argument("--step", type=int, default=None, help="distance between window starts (default window size)")
    p.add_argument("--chrom-sizes", default=None, help="chrom.sizes file (default hg38)")
    p.add_argument("--balance", action="store_true", help="contact .cool: balanced values")
    p.add_argument("--norm", default="NONE", help="contact .hic: NONE, KR, VC, SCALE")
    p.add_argument("--value-transform", default="none", choices=["none", "log1p"], help="pairs: transform values")
    p.add_argument("--strip-window-bp", type=int, default=2_000_000, help="strip: half width of the strip (bp)")
    p.add_argument("--strip-first", type=int, default=2_000_000, help="strip: start of the first row (bp)")
    p.add_argument("--denorm-table", default=None, help="strip: ChromaFold GT table with mu / sdev")
    _common(p)

    # ------------------------------------------------------------------ performance
    p = sub.add_parser("performance", help="accuracy metrics of predicted vs ground-truth windows")
    p.add_argument("--pred", required=True, help="predicted map set")
    p.add_argument("--gt", required=True, help="ground-truth map set (same windows)")
    p.add_argument("--model", required=True)
    p.add_argument("--dataset", required=True, help="cell line / dataset label")
    p.add_argument("--out", required=True, help="output folder")
    p.add_argument("--res", type=int, default=None, help="resolution (default: metadata.json)")
    p.add_argument("--metrics", default="mse,isl_pearson,oe,dsc,scc",
                   help="comma separated from mse, isl_pearson, oe, dsc, scc, fid")
    p.add_argument("--chroms", default=None)
    p.add_argument("--resize-gt", action="store_true", help="resize GT windows to the prediction size")
    p.add_argument("--max-distance", type=_int_or_none, default=None, help="only contacts closer than this (bp)")
    p.add_argument("--insulation-radius-bins", type=int, default=50)
    p.add_argument("--insulation-pseudocount", type=float, default=30)
    p.add_argument("--scc-h", type=int, default=0, help="smoothing of the window SCC")
    p.add_argument("--fid-feature", type=int, default=64)
    p.add_argument("--distance-curve", action="store_true", help="also save r per distance")
    p.add_argument("--format", default="csv", choices=["csv", "tsv", "xlsx"])
    p.add_argument("--overwrite", action="store_true")
    _common(p)

    # ------------------------------------------------------------------ convert
    p = sub.add_parser("convert", help="map set -> BEDPE -> .hic / .cool")
    p.add_argument("--maps", required=True, help="map set folder")
    p.add_argument("--prefix", required=True, help="output prefix, e.g. out/corigami_K562")
    p.add_argument("--chrom-sizes", required=False, default=None, help="chrom.sizes (needed for .hic)")
    p.add_argument("--res", type=int, default=None)
    p.add_argument("--chroms", default=None)
    p.add_argument("--juicer-jar", default=None, help="juicer_tools jar (for .hic)")
    p.add_argument("--java-mem", default="32g")
    p.add_argument("--norm", default="KR", help="normalisation computed by juicer pre (-k)")
    p.add_argument("--kinds", default="count,norm", help="count (expm1 of log values) and/or norm (as stored)")
    p.add_argument("--no-hic", action="store_true", help="only write BEDPE")
    p.add_argument("--cool", action="store_true", help="also write .cool files")
    p.add_argument("--agg", default="last", choices=["last", "mean"], help="overlapping windows")
    p.add_argument("--both-triangles", action="store_true", help="write both triangles (original scripts)")
    p.add_argument("--chr-names", default="auto", choices=["auto", "chr", "plain"],
                   help="chromosome names in the BEDPE: as in --chrom-sizes (auto), chr1 or 1")
    _common(p)

    # ------------------------------------------------------------------ scc
    p = sub.add_parser("scc", help="whole-chromosome HiCRep SCC")
    p.add_argument("--gt", required=True, help=".hic / .cool / .mcool / map set")
    p.add_argument("--pred", required=True, help=".hic / .cool / .mcool / map set")
    p.add_argument("--res", type=int, required=True)
    p.add_argument("--out", required=True, help="output csv (a *_strata.csv is written next to it)")
    p.add_argument("--h", type=int, default=20, help="smoothing neighbourhood (manuscript: 20)")
    p.add_argument("--lbr", type=int, default=0)
    p.add_argument("--ubr", type=int, default=2_000_000, help="max distance; Epiphany: 1000000")
    p.add_argument("--chroms", default=None)
    p.add_argument("--engine", default="python", choices=["python", "r"])
    p.add_argument("--norm", default="NONE", help=".hic normalisation (NONE = raw counts)")
    p.add_argument("--balance", action="store_true", help=".cool balanced values")
    p.add_argument("--mask-to-pred", action="store_true", help="set GT to 0 where the prediction is 0")
    p.add_argument("--chrom-sizes", default=None, help="for map sets")
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--r-lib", default=None, help="R library folder with hicrep")
    p.add_argument("--overwrite", action="store_true")
    _common(p)

    # ------------------------------------------------------------------ config-based
    for name, helptext in [("loops", "loop evidence analysis"), ("cellspec", "cell-type specificity of loops"),
                           ("compare", "model comparison with significance tests")]:
        p = sub.add_parser(name, help=helptext)
        p.add_argument("--config", required=True, help="YAML configuration (see configs/)")
        p.add_argument("--out", default=None, help="override output_dir")
        p.add_argument("--format", default=None, choices=["csv", "xlsx", "both"], help="override format")
        p.add_argument("--overwrite", action="store_true")
        _common(p)
    return ap


def main(argv=None):
    args = build_parser().parse_args(argv)
    setup_logging(getattr(args, "verbose", False))
    cmd = args.command

    if cmd == "adapt":
        from .io import adapters as A
        common = dict(resolution=args.res, chroms=args.chroms, transform=args.transform, name=args.name)
        if args.kind == "npy-dir":
            A.from_npy_dir(args.input, args.output, pattern=args.pattern, prefix=args.prefix, resize=args.resize, **common)
        elif args.kind == "npz-keys":
            A.from_npz_keys(args.input, args.output, resize=args.resize, **common)
        elif args.kind == "pairs":
            A.from_pairs(args.input, args.output, like=args.like, window_bp=args.window_bp, first=args.first,
                         step=args.step, chrom_sizes=args.chrom_sizes, value_transform=args.value_transform, **common)
        elif args.kind == "strip":
            A.from_strip(args.input, args.output, window_bp=args.strip_window_bp, first=args.strip_first,
                         like=args.like, out_window_bp=args.window_bp or 2_000_000, step=args.step,
                         chrom_sizes=args.chrom_sizes, denorm_table=args.denorm_table, **common)
        else:
            A.from_contact(args.input, args.output, like=args.like, window_bp=args.window_bp, first=args.first,
                           step=args.step, balance=args.balance, norm=args.norm, resize=args.resize, **common)

    elif cmd == "performance":
        from .performance import PerformanceEvaluator
        ev = PerformanceEvaluator(args.pred, args.gt, args.model, args.dataset, args.res,
                                  metrics=[m.strip() for m in args.metrics.split(",") if m.strip()],
                                  chroms=args.chroms, resize_gt=args.resize_gt,
                                  insulation_radius_bins=args.insulation_radius_bins,
                                  insulation_pseudocount=args.insulation_pseudocount,
                                  max_distance_bp=args.max_distance, scc_h=args.scc_h, fid_feature=args.fid_feature,
                                  save_distance_curve=args.distance_curve)
        ev.run(args.out, fmt=args.format, overwrite=args.overwrite)

    elif cmd == "convert":
        from .convert import MapConverter
        conv = MapConverter(args.maps, args.res, args.chrom_sizes, args.chroms, agg=args.agg,
                            both_triangles=args.both_triangles,
                            strip_chr={"auto": None, "chr": False, "plain": True}[args.chr_names])
        conv.run(args.prefix, hic=not args.no_hic, cool=args.cool, juicer_jar=args.juicer_jar,
                 java_mem=args.java_mem, norm=args.norm, kinds=tuple(k for k in args.kinds.split(",") if k))

    elif cmd == "scc":
        from .scc import SCCRunner
        SCCRunner(args.gt, args.pred, args.res, h=args.h, lbr=args.lbr, ubr=args.ubr, chroms=args.chroms,
                  engine=args.engine, norm=args.norm, balance=args.balance, mask_to_pred=args.mask_to_pred,
                  chrom_sizes=args.chrom_sizes, rscript=args.rscript, r_lib=args.r_lib).run(args.out, args.overwrite)

    else:
        cfg = load_config(args.config)
        if args.out:
            cfg["output_dir"] = args.out
        if args.format:
            cfg["format"] = args.format
        if args.overwrite:
            cfg["overwrite"] = True
        if cmd == "loops":
            from .loops import LoopEvidenceAnalysis
            LoopEvidenceAnalysis(cfg).run()
        elif cmd == "cellspec":
            from .cellspec import CellSpecificityAnalysis
            CellSpecificityAnalysis(cfg).run()
        else:
            from .compare import ModelComparison
            ModelComparison(cfg).run()
    return 0


if __name__ == "__main__":
    sys.exit(main())
