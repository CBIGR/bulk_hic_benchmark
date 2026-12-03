"""hicbench: benchmark framework for deep-learning Hi-C contact-map prediction.

Modules
-------
hicbench.io            standard contact-map format (per-chromosome npz), model adapters, loop-file readers
hicbench.performance   map-level accuracy metrics (MSE, insulation, O/E, distance-stratified r, SCC, FID)
hicbench.convert       contact maps -> BEDPE (juicer short-with-score) -> .hic / .cool
hicbench.scc           HiCRep stratum-adjusted correlation coefficient (Python port or R hicrep)
hicbench.loops         loop evidence analysis (interaction + regulatory evidence, R/P/C scores)
hicbench.cellspec      cell-type-specificity of predicted loops (invariance, nCSI, scorecard)
hicbench.compare       model comparison with significance tests

Command line: ``hicbench --help``.
"""

__version__ = "1.0.0"
