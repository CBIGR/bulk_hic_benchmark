"""Map-level accuracy metrics (same definitions as the original metric.py / insulation_score.py).

All functions take prediction and ground-truth windows (2-D arrays of the same shape).

    mse                    mean squared error over all pixels of a window
    insulation_pearson     Pearson r between the insulation-score tracks of prediction and GT
    observed_vs_expected   Pearson r after subtracting the mean map ("expected") of the chromosome
                           from every window (computed per chromosome on all windows together)
    distance_stratified    Pearson r on every diagonal (distance) of a window -> one r per distance
    scc_window             HiCRep SCC on one window (no smoothing by default)
    fid                    Frechet Inception Distance per chromosome (torchmetrics, optional)
"""
from __future__ import annotations

import warnings

import numpy as np
from scipy.stats import pearsonr

from ..scc.hicrep import scc_dense


def band_mask(n: int, max_bins: int | None) -> np.ndarray:
    """True for pixels with |i - j| <= max_bins (all pixels when max_bins is None)."""
    if max_bins is None:
        return np.ones((n, n), dtype=bool)
    i, j = np.indices((n, n))
    return np.abs(i - j) <= max_bins


def _pearson(a: np.ndarray, b: np.ndarray) -> float:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if len(a) < 2 or np.ptp(a) == 0 or np.ptp(b) == 0:
            return np.nan
        return float(pearsonr(a, b)[0])


# ---------------------------------------------------------------------------------------- MSE
def mse(pred: np.ndarray, target: np.ndarray, mask: np.ndarray | None = None) -> float:
    d = (pred - target) ** 2
    return float(d[mask].mean() if mask is not None else d.mean())


# ---------------------------------------------------------------------------------------- insulation
def insulation_track(matrix: np.ndarray, radius_bins: int = 50, pseudocount_coeff: float = 30) -> np.ndarray:
    """Insulation score of every bin (original insulation_score.chr_score).

    score(l) = (max(mean upstream square, mean downstream square) + pc) / (mean cross square + pc),
    squares of `radius_bins` bins around bin l, pc = pseudocount_coeff * mean(matrix).
    The original used res = 10 kb and radius = 500 kb -> radius_bins = 50 for every model.
    """
    pc = matrix.mean() * pseudocount_coeff
    n = len(matrix)
    out = np.empty(n)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for loc in range(n):
            l_edge, r_edge = max(loc - radius_bins, 0), min(loc + radius_bins, n)
            l_mean = matrix[l_edge:loc, l_edge:loc].mean()
            r_mean = matrix[loc:r_edge, loc:r_edge].mean()
            c_mean = matrix[l_edge:loc, loc:r_edge].mean()
            # python max() with the same argument order as the original (NaN at the first bin)
            out[loc] = (max(l_mean, r_mean) + pc) / (c_mean + pc)
    return out


def insulation_pearson(pred, target, radius_bins: int = 50, pseudocount_coeff: float = 30) -> float:
    p = insulation_track(pred, radius_bins, pseudocount_coeff)
    t = insulation_track(target, radius_bins, pseudocount_coeff)
    ok = ~(np.isnan(p) | np.isnan(t))
    return _pearson(p[ok], t[ok]) if ok.any() else np.nan


# ---------------------------------------------------------------------------------------- O/E
def observed_vs_expected(preds: list[np.ndarray], targets: list[np.ndarray],
                         mask: np.ndarray | None = None) -> list[float]:
    """Per window: Pearson r of (pred - mean pred map) vs (target - mean target map); means over all
    windows of the chromosome (original observed_vs_expected)."""
    P, T = np.stack(preds), np.stack(targets)
    P, T = P - P.mean(axis=0, keepdims=True), T - T.mean(axis=0, keepdims=True)
    if mask is None:
        return [_pearson(p.ravel(), t.ravel()) for p, t in zip(P, T)]
    return [_pearson(p[mask], t[mask]) for p, t in zip(P, T)]


# ---------------------------------------------------------------------------------------- distance r
def distance_stratified(pred, target, max_bins: int | None = None) -> np.ndarray:
    """Pearson r on diagonal d = 0, 1, ... (stops when a diagonal has < 2 values or at max_bins)."""
    n = len(pred)
    last = n - 1 if max_bins is None else min(max_bins, n - 1)
    out = []
    for d in range(last + 1):
        a, b = np.diagonal(pred, d), np.diagonal(target, d)
        if len(a) < 2:
            break
        out.append(_pearson(a, b))
    return np.array(out)


# ---------------------------------------------------------------------------------------- SCC
def scc_window(pred, target, resolution: int, h: int = 0, max_bins: int | None = None) -> float:
    ubr = (len(pred) - 1 if max_bins is None else max_bins) * resolution
    return scc_dense(target, pred, resolution, h=h, lbr=0, ubr=ubr)["scc"]


# ---------------------------------------------------------------------------------------- FID
class FIDAccumulator:
    """Frechet Inception Distance of one chromosome (torchmetrics, 64-dim Inception features).

    Every window is min-max scaled per column (original normalize()) and repeated to 3 channels.
    """

    def __init__(self, feature: int = 64):
        try:
            import torch
            from torchmetrics.image.fid import FrechetInceptionDistance
        except ImportError as e:
            raise ImportError("FID needs torch, torchmetrics and torch-fidelity "
                              "(pip install 'hicbench[fid]') - or drop 'fid' from --metrics") from e
        self.torch = torch
        self.fid = FrechetInceptionDistance(feature=feature, normalize=True)
        self.n = 0

    def _norm(self, a: np.ndarray):
        t = self.torch.from_numpy(np.asarray(a, dtype=np.float32))
        n = t.shape[-1]
        t = t.view(-1, n, n)
        mn, _ = self.torch.min(t, dim=1, keepdim=True)
        mx, _ = self.torch.max(t, dim=1, keepdim=True)
        t = (t - mn) / (mx - mn)
        t = self.torch.nan_to_num(t, nan=0.0)
        return t.view(-1, 1, n, n).repeat(1, 3, 1, 1)

    def update(self, pred, target):
        self.fid.update(self._norm(pred), real=False)
        self.fid.update(self._norm(target), real=True)
        self.n += 1

    def compute(self) -> float:
        return float(self.fid.compute().item()) if self.n >= 2 else np.nan
