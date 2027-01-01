"""Filter copy number segments."""

from __future__ import annotations

import functools
import logging
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from skgenome.combiners import join_strings

from .descriptives import weighted_median
from .vary import mirrored_baf

if TYPE_CHECKING:
    from collections.abc import Callable

    from numpy.typing import NDArray
    from pandas.core.frame import DataFrame
    from pandas.core.series import Series

    from cnvlib.cnary import CopyNumArray


def require_column(*colnames) -> Callable:
    """Wrapper to coordinate the segment-filtering functions.

    Verify that the given columns are in the CopyNumArray the wrapped function
    takes. Also log the number of rows in the array before and after filtration.
    """
    if len(colnames) == 1:
        msg = "'{}' filter requires column '{}'"
    else:
        msg = "'{}' filter requires columns " + ", ".join(["'{}'"] * len(colnames))

    def wrap(func):
        @functools.wraps(func)
        def wrapped_f(segarr, *args, **kwargs):
            filtname = func.__name__
            if any(c not in segarr for c in colnames):
                raise ValueError(msg.format(filtname, *colnames))
            result = func(segarr, *args, **kwargs)
            logging.info(
                "Filtered by '%s' from %d to %d rows",
                filtname,
                len(segarr),
                len(result),
            )
            return result

        return wrapped_f

    return wrap


def squash_by_groups(
    cnarr: CopyNumArray,
    levels: Series,
    by_arm: bool = False,
    major_copies: NDArray[np.float64] | None = None,
) -> CopyNumArray:
    """Reduce CopyNumArray rows to a single row within each run of equal values.

    A new segment begins wherever the level changes, the chromosome (or arm, if
    `by_arm`) changes, or -- for allele-specific data -- cn1/cn2 or the given
    `major_copies` changes.  Each boundary is detected by *adjacency*: the
    chromosome or arm is compared with the preceding row, and the other values
    with the last known value before it in the same run, so only consecutive like
    rows are merged.  This
    stays correct when the input is not sorted by genomic position -- e.g. .cns
    files from several segmenters concatenated together -- which previously
    collided under integer run-id arithmetic and merged non-contiguous bins
    into segments with start > end (#677).  See `_changed_between_known` for
    rows whose values are unknown.
    """
    assert cnarr.data.index.is_unique
    assert levels.index.is_unique
    assert len(levels) == len(cnarr)
    if by_arm:
        # Per-row arm id, kept in this array's row order so unsorted input is
        # handled correctly (not just chromosome-contiguous input).
        arm_id = pd.Series(0, index=cnarr.data.index)
        for i, (_chrom, cnarm) in enumerate(cnarr.by_arm()):
            arm_id.loc[cnarm.data.index] = i
        boundary = _starts_new_run(arm_id.to_numpy())
    else:
        boundary = _starts_new_run(cnarr["chromosome"].to_numpy())
    boundary |= _changed_between_known(levels.to_numpy(), boundary)
    if major_copies is not None:
        boundary |= _changed_between_known(major_copies, boundary)
    if "cn1" in cnarr:
        # Keep allele-specific CNAs separate
        boundary = (
            boundary
            | _changed_between_known(cnarr["cn1"].to_numpy(), boundary)
            | _changed_between_known(cnarr["cn2"].to_numpy(), boundary)
        )
    data = cnarr.data.assign(_group=np.cumsum(boundary))
    data = (
        data.groupby("_group", as_index=False, group_keys=False, sort=False)[
            data.columns
        ]
        .apply(squash_region)
        .reset_index(drop=True)
    )
    return cnarr.as_dataframe(data)


def _starts_new_run(values: np.ndarray) -> NDArray[np.bool_]:
    """Boolean mask, True where ``values[i]`` differs from ``values[i - 1]``.

    Index 0 is always True (it starts the first run).  For never-missing keys
    like chromosome name or arm index.
    """
    mask = np.ones(len(values), dtype=bool)
    mask[1:] = values[1:] != values[:-1]
    return mask


def _changed_between_known(
    values: np.ndarray, run_start: NDArray[np.bool_]
) -> NDArray[np.bool_]:
    """Boolean mask, True where a known value differs from the last known value
    before it, or where unknown (NaN) values begin between two known values
    that differ.  Comparisons stay within the blocks that begin where
    `run_start` is True, and index 0 is always False.

    A row with an unknown value -- e.g. cn1/cn2 where a segment has no
    heterozygous SNPs -- is merged by the remaining keys where the known values
    around it agree, or where only one side has one, instead of being split off
    on its own (#677).  Between known values that differ it has no evidence for
    either, so it is kept separate from both.
    """
    block = np.cumsum(run_start)
    v = pd.Series(values, dtype=float)
    by_block = v.groupby(block)
    # Last known value before each row, and the next known value from it on
    before = by_block.ffill().shift().where(~run_start)
    after = by_block.bfill()
    # Only a known row or the first of a run of unknown rows starts a segment
    known = v.notna().to_numpy()
    beside_known = known.copy()
    beside_known[1:] |= known[:-1]
    changed = before.notna() & after.notna() & (before != after)
    mask: NDArray[np.bool_] = changed.to_numpy() & beside_known
    return mask


def squash_region(cnarr: DataFrame) -> DataFrame:
    """Reduce a CopyNumArray to 1 row, keeping fields sensible.

    Bins with NaN weights are excluded from weighted averages and medians;
    if all weights are NaN, falls back to unweighted aggregation.

    Without a weight column, e.g. in segments from another program, rows are
    weighted by probes, so that each bin counts equally, or are weighted equally
    if there is no probes column either.  The output then has no weight column.
    If probes is missing, it is added to the output as the number of input rows.

    All columns present in the input are preserved.  Core columns (chromosome,
    start, end, log2, gene, probes, weight) and well-known optional columns
    (depth, baf, nbaf, cn, cn1/cn2, p_bintest) use purpose-built aggregation.
    Rows without heterozygous SNPs have no baf, cn1 or cn2, and do not affect
    those of the merged region; nbaf, the number of these SNPs, is summed.  The
    baf values are mirrored to the same side of 0.5 and then averaged.  Any
    remaining numeric columns (e.g. segmetrics columns like ``sem``, ``ci_lo``,
    ``ci_hi``, ``stdev``) are aggregated via weighted average so that
    downstream filters can still use them after a prior filter has merged
    segments.
    """
    if "weight" in cnarr:
        wt = cnarr["weight"].to_numpy()
    elif "probes" in cnarr:
        wt = cnarr["probes"].to_numpy(dtype=float)
    else:
        wt = np.ones(len(cnarr))
    valid_wt = ~np.isnan(wt)
    region_weight = float(np.nansum(wt))

    def _wavg(values: Series, rows: NDArray[np.bool_] = valid_wt) -> float:
        if wt[rows].sum() > 0:
            return float(np.average(values.to_numpy()[rows], weights=wt[rows]))
        return float(np.mean(values))

    out: dict = {
        "chromosome": [cnarr["chromosome"].iat[0]],
        # Span the full run via min/max (not first/last) so a run whose bins are
        # not in ascending order can't yield start > end (#677).
        "start": cnarr["start"].min(),
        "end": cnarr["end"].max(),
    }
    out["log2"] = _wavg(cnarr["log2"])
    out["gene"] = join_strings(cnarr["gene"])
    out["probes"] = cnarr["probes"].sum() if "probes" in cnarr else len(cnarr)
    if "weight" in cnarr:
        out["weight"] = region_weight
    if "depth" in cnarr:
        out["depth"] = _wavg(cnarr["depth"])
    if "baf" in cnarr:
        # Equal allelic imbalance can appear on either side of 0.5
        baf = mirrored_baf(cnarr["baf"])
        out["baf"] = _wavg(baf, valid_wt & baf.notna().to_numpy())
    if "nbaf" in cnarr:
        out["nbaf"] = cnarr["nbaf"].sum(min_count=1)
    if "cn" in cnarr:
        if region_weight > 0:
            cn_arr = cnarr["cn"].to_numpy()
            out["cn"] = weighted_median(cn_arr[valid_wt], wt[valid_wt])
        else:
            out["cn"] = np.median(cnarr["cn"])
        if "cn1" in cnarr:
            if region_weight > 0:
                cn1_arr = cnarr["cn1"].to_numpy()
                out["cn1"] = weighted_median(cn1_arr[valid_wt], wt[valid_wt])
            else:
                out["cn1"] = cnarr["cn1"].median()
            out["cn2"] = out["cn"] - out["cn1"]
    if "p_bintest" in cnarr:
        out["p_bintest"] = cnarr["p_bintest"].max()

    # Preserve any remaining columns (e.g. segmetrics: sem, ci_lo, ci_hi, stdev)
    handled = set(out.keys()) | {"_group"}
    for col in cnarr.columns:
        if col in handled:
            continue
        if pd.api.types.is_numeric_dtype(cnarr[col]):
            out[col] = _wavg(cnarr[col])
        else:
            out[col] = cnarr[col].iat[0]

    return pd.DataFrame(out)


@require_column("cn")
def ampdel(segarr: CopyNumArray) -> CopyNumArray:
    """Merge segments by amplified/deleted/neutral copy number status.

    Follow the clinical reporting convention:

    - 5+ copies (2.5-fold gain) is amplification
    - 0 copies is homozygous/deep deletion
    - CNAs of lesser degree are not reported

    This is recommended only for selecting segments corresponding to
    actionable, usually focal, CNAs. Any real and potentially informative but
    lower-level CNAs will be dropped.
    """
    levels = np.zeros(len(segarr))
    levels[segarr["cn"] == 0] = -1
    levels[segarr["cn"] >= 5] = 1
    # or: segarr['log2'] >= np.log2(2.5)
    cnarr = squash_by_groups(segarr, pd.Series(levels))
    return cnarr[(cnarr["cn"] == 0) | (cnarr["cn"] >= 5)]


@require_column("probes")
def bic(segarr: CopyNumArray, levels: NDArray[np.int_] | None = None) -> CopyNumArray:
    """Merge adjacent segments whose difference is not justified by BIC.

    If `levels` are given, only segments of equal level are merged.

    Uses the Bayesian Information Criterion to test whether two adjacent
    same-chromosome segments are better modeled as separate or merged.
    Iteratively merges the pair with the most negative delta-BIC until
    no pair benefits from merging. Segments with NaN or zero weights use
    a median-RSS fallback to avoid poisoning the BIC computation.

    Variance is estimated from the ``stdev`` column if present (from
    ``segmetrics --stdev``), otherwise from the ``weight`` column.

    Complexity is O(k^2) in the number of segments per chromosome in the worst
    case (each iteration scans all adjacent pairs). This is fast for typical
    segment counts (tens to low hundreds) but may be slow for very heavily
    segmented inputs.

    See: BIC-seq (Xi 2011), doi:10.1073/pnas.1110574108
    """
    if len(segarr) < 2:
        return segarr

    data = segarr.data

    # --- Determine per-segment RSS values ---
    n = data["probes"].to_numpy(dtype=float)
    mu = data["log2"].to_numpy(dtype=float)

    if "stdev" in data.columns:
        sd = data["stdev"].to_numpy(dtype=float).copy()
        # Fallback for segments with stdev=0 or probes=1: use median stdev
        needs_fallback = (sd == 0) | (n <= 1)
        valid = ~needs_fallback
        fallback_sd = float(np.median(sd[valid])) if valid.any() else 0.0
        sd[needs_fallback] = fallback_sd
        # stdev is the SD of individual bin log2 values within the segment,
        # so RSS = variance * n_observations = stdev^2 * probes
        rss = sd**2 * n
    elif "weight" in data.columns:
        w = data["weight"].to_numpy(dtype=float)
        # Variance ~ n/weight, so RSS = n * variance = n^2/weight.
        # Segments with zero or NaN weights (e.g. from older .cnr files with
        # missing weight values) can't contribute a meaningful variance
        # estimate, so fall back to the median RSS of valid segments -- this
        # avoids division by zero/NaN while keeping the BIC comparison neutral
        # (neither strongly favoring nor opposing merges involving those segments).
        needs_fallback = (w == 0) | np.isnan(w)
        valid = ~needs_fallback
        if valid.any():
            fallback_rss = float(np.median(n[valid] ** 2 / w[valid]))
        else:
            fallback_rss = 0.0
        rss = np.where(needs_fallback, fallback_rss, n**2 / w)
    else:
        logging.warning("BIC filter: no 'stdev' or 'weight' column; skipping")
        return segarr

    boundary = _starts_new_run(data["chromosome"].to_numpy())
    if levels is not None:
        boundary |= _starts_new_run(levels)

    # --- Iterative greedy merging ---
    # Track groups of original row indices, plus stats for BIC computation
    groups: list[list[int]] = [[j] for j in range(len(data))]
    n_list = list(n)
    mu_list = list(mu)
    rss_list = list(rss)
    # Segments are merged only within a block
    block_list = list(np.cumsum(boundary))

    def _delta_bic(i: int) -> float:
        """Compute delta-BIC for merging segments at positions i and i+1."""
        n1, n2 = n_list[i], n_list[i + 1]
        mu1, mu2 = mu_list[i], mu_list[i + 1]
        rss1, rss2 = rss_list[i], rss_list[i + 1]

        n_tot = n1 + n2
        rss_sep = rss1 + rss2

        # Additional RSS from merging means
        rss_add = n1 * n2 / n_tot * (mu1 - mu2) ** 2
        rss_merged = rss_sep + rss_add

        if rss_sep == 0:
            # Both segments have zero within-segment variance
            if mu1 == mu2:
                return float(-np.log(n_tot))  # Merge: saves a parameter
            return np.inf  # Different means with zero noise: don't merge
        return float(n_tot * np.log(rss_merged / rss_sep) - np.log(n_tot))

    while True:
        # Find the pair with the most negative delta-BIC (same block)
        best_dbic = 0.0
        best_idx = -1
        for i in range(len(n_list) - 1):
            if block_list[i] != block_list[i + 1]:
                continue
            dbic = _delta_bic(i)
            if dbic < best_dbic:
                best_dbic = dbic
                best_idx = i

        if best_idx < 0:
            break  # No beneficial merges remain

        # Merge groups[best_idx] and groups[best_idx + 1]
        i = best_idx
        new_n = n_list[i] + n_list[i + 1]
        new_mu = (n_list[i] * mu_list[i] + n_list[i + 1] * mu_list[i + 1]) / new_n
        rss_add = n_list[i] * n_list[i + 1] / new_n * (mu_list[i] - mu_list[i + 1]) ** 2
        new_rss = rss_list[i] + rss_list[i + 1] + rss_add

        groups[i] = groups[i] + groups[i + 1]
        n_list[i] = new_n
        mu_list[i] = new_mu
        rss_list[i] = new_rss

        del groups[i + 1]
        del n_list[i + 1]
        del mu_list[i + 1]
        del rss_list[i + 1]
        del block_list[i + 1]

    # Build result by squashing each group of original rows
    result_rows = [squash_region(data.iloc[group]) for group in groups]
    result = pd.concat(result_rows, ignore_index=True)
    return segarr.as_dataframe(result)


def overlaps_neutral(
    segarr: CopyNumArray,
    filtname: str,
    neutral_log2: NDArray[np.float64] | float,
) -> NDArray[np.bool_]:
    """Boolean mask, True where a segment's interval includes the neutral log2 ratio.

    The interval is the one that the filter `filtname` uses: 'ci' for the columns
    "ci_lo" and "ci_hi", or 'sem' for 1.96 standard errors around "log2" (95%).

    A segment without an interval, or on a chromosome of which the sample is
    expected to have no copies, is not neutral by this criterion.
    """
    if filtname == "ci":
        low, high = segarr["ci_lo"], segarr["ci_hi"]
    else:
        margin = segarr["sem"] * 1.96
        low, high = segarr["log2"] - margin, segarr["log2"] + margin
    mask: NDArray[np.bool_] = (low.to_numpy() <= neutral_log2) & (
        high.to_numpy() >= neutral_log2
    )
    return mask


def squash_neutral(
    segarr: CopyNumArray,
    is_neutral: NDArray[np.bool_],
    neutral_values: tuple[NDArray[np.float64] | float, ...],
    major_copies: NDArray[np.float64] | None = None,
) -> CopyNumArray:
    """Merge adjacent neutral segments, and keep each other segment as it is.

    Two adjacent losses, for example, can have distinct log2 ratios (e.g. -1.0 and
    -0.03) and are not merged.

    Neutral segments are not merged, either, where any of `neutral_values`, i.e. the
    log2 ratio and copy number that are neutral for each segment, changes within a
    chromosome, as it can at the pseudoautosomal regions of X.

    If given, `major_copies` is the copy number of each segment's major allele, or
    NaN if unknown. Neutral segments that differ in it are not merged.
    """
    is_joined = np.zeros(len(segarr), dtype=bool)
    is_joined[1:] = is_neutral[1:] & is_neutral[:-1]
    for values in neutral_values:
        is_joined &= ~_starts_new_run(np.broadcast_to(values, len(segarr)))
    levels = pd.Series(np.cumsum(~is_joined))
    return squash_by_groups(segarr, levels, major_copies=major_copies)


@require_column("ci_lo", "ci_hi")
def ci(
    segarr: CopyNumArray,
    *,
    neutral_log2: NDArray[np.float64] | float = 0.0,
    neutral_copies: NDArray[np.float64] | float = 2.0,
    major_copies: NDArray[np.float64] | None = None,
) -> CopyNumArray:
    """Merge segments by confidence interval (overlapping the neutral log2 ratio).

    Adjacent segments whose confidence intervals include `neutral_log2` are merged,
    and take the weighted mean of their log2 ratios. See `squash_neutral` for the
    other parameters.

    Segments that are confidently non-neutral are each preserved individually,
    even if adjacent segments have the same sign.
    """
    is_neutral = overlaps_neutral(segarr, "ci", neutral_log2)
    neutral_values = (neutral_log2, neutral_copies)
    return squash_neutral(segarr, is_neutral, neutral_values, major_copies)


@require_column("cn")
def cn(segarr: CopyNumArray) -> CopyNumArray:
    """Merge segments by integer copy number."""
    return squash_by_groups(segarr, segarr["cn"])


@require_column("cn")
def cn_neutral(segarr: CopyNumArray, expected_cn: Series) -> CopyNumArray:
    """Merge adjacent segments where both have the expected (neutral) copy number.

    Unlike ``cn()`` which merges any adjacent segments with the same integer CN,
    this only merges segments whose CN equals the expected ploidy for that
    chromosome (e.g. 2 for autosomes, 1 for chrX in males).  Non-neutral
    segments are each preserved individually, even if adjacent segments share
    the same CN.
    """
    expected = expected_cn.to_numpy()
    return squash_neutral(segarr, segarr["cn"].to_numpy() == expected, (expected,))


@require_column("sem")
def sem(
    segarr: CopyNumArray,
    *,
    neutral_log2: NDArray[np.float64] | float = 0.0,
    neutral_copies: NDArray[np.float64] | float = 2.0,
    major_copies: NDArray[np.float64] | None = None,
) -> CopyNumArray:
    """Merge segments by Standard Error of the Mean (SEM).

    Like `ci`, but use each segment's SEM value to estimate a 95% confidence
    interval.
    """
    is_neutral = overlaps_neutral(segarr, "sem", neutral_log2)
    neutral_values = (neutral_log2, neutral_copies)
    return squash_neutral(segarr, is_neutral, neutral_values, major_copies)
