"""Z-test for single-bin copy number alterations."""

from __future__ import annotations

import logging
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
from scipy.stats import norm

from . import params, segfilters

if TYPE_CHECKING:
    from numpy import ndarray

    from cnvlib.cnary import CopyNumArray


def do_bintest(
    cnarr: CopyNumArray,
    segments: CopyNumArray | None = None,
    alpha: float = 0.005,
    target_only: bool = False,
) -> CopyNumArray:
    """Get a probability for each bin based on its Z-score.

    Adds a column with p-values to the input .cnr, and replaces each log2 value by
    its difference from the baseline that is tested: the enclosing segment's mean
    with `segments`, otherwise the chromosome's median.

    Bin p-values are corrected for multiple hypothesis testing by the
    Benjamini-Hochberg method. Bins whose weight, log2 value or segment mean is
    missing, or whose weight is above 1, have no p-value. They are skipped with a
    warning.

    Parameters
    ----------
    cnarr : CopyNumArray
        Bin-level copy number ratios.
    segments : CopyNumArray, optional
        Segmented copy number data to use as baseline, instead of the median of
        each chromosome.
    alpha : float, optional
        Significance threshold for filtering bins. Default is 0.005.
    target_only : bool, optional
        Test only on-target bins, excluding antitarget bins. Default is False.

    Returns
    -------
    CopyNumArray
        Bins where the probability is less than `alpha`.

    Raises
    ------
    ValueError
        If the bins have no "weight" column.
    """
    if "weight" not in cnarr:
        raise ValueError(
            "bintest requires bins with a 'weight' column, such as the .cnr output "
            "of the 'fix' command, to estimate the variance of each bin"
        )
    cnarr = cnarr.copy()
    # Subtract segment means, if given, to report only the CNA bins that
    # weren't already detected (including exon-size CNAs within a
    # larger-scale, smaller-amplitude CNA)
    resid = cnarr.residuals(segments)
    if not resid.index.is_unique:
        # Overlapping segments, maybe?
        dup_idx = resid.index.duplicated(keep=False)
        logging.warning(
            "Segments may overlap at %d bins; dropping duplicate values", dup_idx.sum()
        )
        logging.debug(
            "Duplicated indices: %s", " ".join(map(str, resid[dup_idx].head(50)))
        )
        resid = resid[~resid.index.duplicated()]
        cnarr = cnarr.as_dataframe(cnarr.data.loc[resid.index])
    if len(cnarr) != len(resid):
        logging.info(
            "Segments do not cover all bins (%d), only %d of them",
            len(cnarr),
            len(resid),
        )
        cnarr = cnarr.as_dataframe(cnarr.data.loc[resid.index])

    cnarr["log2"] = resid
    cnarr["probes"] = 1

    if target_only:
        antitarget_idx = cnarr["gene"].isin(params.ANTITARGET_ALIASES)
        if antitarget_idx.any():
            logging.info("Ignoring %d off-target bins", antitarget_idx.sum())
            # NB: bins no longer match the original input
            cnarr = cnarr[~antitarget_idx]

    if not len(cnarr):
        return cnarr.add_columns(p_bintest=np.array([], dtype=float))

    cnarr["p_bintest"] = z_prob(cnarr)
    n_undefined = cnarr["p_bintest"].isna().sum()
    if n_undefined:
        logging.warning(
            "Skipped %d of %d bins without a valid weight, log2 value or segment mean",
            n_undefined,
            len(cnarr),
        )
    is_sig = cnarr["p_bintest"] < alpha
    logging.info(
        f"Significant hits in {is_sig.sum()}/{len(is_sig)} bins ({100 * is_sig.sum() / len(is_sig):.3g}%)"
    )
    # if segments:
    #     return spike_into_segments(cnarr, segments, is_sig)

    # May be empty
    hits = cnarr[is_sig]
    return hits


def z_prob(cnarr: CopyNumArray) -> ndarray:
    """Calculate z-test p-value at each bin."""
    # Bin weights ~ 1-variance; bin log2 values already centered at 0.0
    with np.errstate(invalid="ignore"):  # NaN if the weight is above 1
        sd = np.sqrt(1 - cnarr["weight"])
    # Convert to Z-scores
    z = cnarr["log2"] / sd
    # A bin at its expected value is not significant, even if the SD is 0 (0/0)
    z[(cnarr["log2"] == 0) & (sd == 0)] = 0.0
    # Two-sided survival function (1-CDF) probability
    p = 2.0 * norm.cdf(-np.abs(z))
    # Similar to the above -- which is better?
    # p2 = 2 * norm.pdf(cnarr['log2'], loc=0, scale=sd)
    # if not np.allclose(p, p2):
    #     print("Max diff:", np.abs(p - p2).max())
    #     print("Median diff:", np.median(np.abs(p - p2)))
    #     print("Ratio:", (p / p2).mean())
    # Correct for multiple hypothesis tests
    return p_adjust_bh(p)


def p_adjust_bh(p: ndarray) -> ndarray:
    """Benjamini-Hochberg p-value correction for multiple hypothesis testing.

    Undefined (NaN) p-values stay NaN and do not count as tests.
    """
    adjusted = np.array(p, dtype=float)
    is_defined = ~np.isnan(adjusted)
    p = adjusted[is_defined]
    by_descend = p.argsort()[::-1]
    by_orig = by_descend.argsort()
    steps = float(len(p)) / np.arange(len(p), 0, -1)
    q = np.minimum(1, np.minimum.accumulate(steps * p[by_descend]))
    adjusted[is_defined] = q[by_orig]
    return adjusted


def spike_into_segments(cnarr, segments, is_sig):
    """Splice significant hits (if any) into the given segments."""
    if not is_sig.any():
        # Nothing to do
        return segments
    # NB: residuals() above ensures hits all occur within segments
    cnarr["is_sig"] = is_sig
    chunks = []
    for segment, seghits in cnarr.by_ranges(segments, keep_empty=True):
        if seghits["is_sig"].any():
            # Merge each run of adjacent non-significant bins within this
            # segment, leaving the significant hits as single-bin segments
            levels = seghits["is_sig"].cumsum() * seghits["is_sig"]
            chunks.append(
                seghits.data.assign(_levels=levels)
                .groupby("_levels", sort=False)
                .apply(segfilters.squash_region)
                .reset_index(drop=True)
            )
        else:
            # Keep this segment as-is
            chunks.append(
                pd.DataFrame.from_records([segment], columns=segments.data.columns)
            )
    return cnarr.as_dataframe(pd.concat(chunks, sort=False))
