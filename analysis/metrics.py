"""
Error metrics for PINN vs. CORE2D comparison.

The manuscript (Section 4.4, Eq. 18) defines RMSE as *the* evaluation metric,
so RMSE is the headline number.  MAE, NRMSE and R2 are reported alongside
because reviewers routinely ask for a scale-free measure, and species in these
cases span two orders of magnitude (C ~ 1e-2 vs. B ~ 5e-1) -- a raw RMSE
comparison across species is otherwise misleading.

Definitions
-----------
    RMSE  = sqrt( mean( (pred - ref)^2 ) )
    MAE   = mean( |pred - ref| )
    NRMSE = RMSE / (max(ref) - min(ref))        [dimensionless, 0 = perfect]
    R2    = 1 - SS_res / SS_tot

NRMSE is normalised by the *range* of the reference signal rather than its
mean, because several of these series start at zero (mineral precipitated),
which would make a mean-normalised value blow up.
"""

from __future__ import annotations

import numpy as np

__all__ = ["compute_metrics", "METRIC_COLUMNS"]

METRIC_COLUMNS = ["n", "rmse", "mae", "nrmse", "r2", "ref_min", "ref_max"]


def compute_metrics(pred, ref) -> dict:
    """
    Compare two aligned 1-D arrays.

    Pairs where either side is non-finite are dropped (and counted), so a
    single NaN from a failed speciation solve cannot poison a whole case.
    """
    pred = np.asarray(pred, dtype=float).ravel()
    ref = np.asarray(ref, dtype=float).ravel()

    if pred.shape != ref.shape:
        raise ValueError(f"shape mismatch: pred {pred.shape} vs ref {ref.shape}")

    good = np.isfinite(pred) & np.isfinite(ref)
    n_dropped = int((~good).sum())
    pred, ref = pred[good], ref[good]

    if pred.size == 0:
        return dict(
            n=0, rmse=np.nan, mae=np.nan, nrmse=np.nan, r2=np.nan,
            ref_min=np.nan, ref_max=np.nan, n_dropped=n_dropped,
        )

    err = pred - ref
    rmse = float(np.sqrt(np.mean(err**2)))
    mae = float(np.mean(np.abs(err)))

    ref_min, ref_max = float(ref.min()), float(ref.max())
    rng = ref_max - ref_min
    nrmse = float(rmse / rng) if rng > 0 else np.nan

    ss_tot = float(np.sum((ref - ref.mean()) ** 2))
    r2 = float(1.0 - np.sum(err**2) / ss_tot) if ss_tot > 0 else np.nan

    return dict(
        n=int(pred.size), rmse=rmse, mae=mae, nrmse=nrmse, r2=r2,
        ref_min=ref_min, ref_max=ref_max, n_dropped=n_dropped,
    )
