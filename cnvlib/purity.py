"""Estimate tumor purity and ploidy from segment copy ratios.

The sample is modeled as a mixture of normal diploid cells and one clonal tumor
population. At purity ``p`` and tumor ploidy ``psi``, a segment with ``n``
copies in the tumor cells has the expected linear copy ratio::

    (p * n + 2 * (1 - p)) / (p * psi + 2 * (1 - p))

and a heterozygous SNP in it, where the tumor carries ``m`` copies of the minor
allele, has the expected minor-allele frequency::

    (p * m + 1 - p) / (p * n + 2 * (1 - p))

Here ``psi`` is the tumor copy number at log2 = 0. CNVkit centers copy ratios on
a median, so this is the copy number of the genome's typical state; it is also
the value that ``call --purity-file`` uses for the tumor cells.

Each (purity, ploidy) point of a grid is scored by the log-likelihood of the
autosomal segments' log2 ratios, and of the SNP read counts when a VCF is given,
with each segment assigned its best-fitting copy-number state. A prior on each
segment's state favors copy numbers near the ploidy, and the score of each grid
point is lowered in proportion to its distance from an expected ploidy.

Copy ratios alone cannot distinguish solutions that add the same number of
copies to every segment and to the ploidy, so without allele counts the
expected ploidy decides between them. When the copy-number states improve the
fit too little over a copy-neutral genome, the estimate falls back to purity
1.0 at the expected ploidy, which leaves ``call`` copy ratios unscaled.
"""

from __future__ import annotations

import logging
import warnings
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.special import logsumexp
from scipy.stats import betabinom

if TYPE_CHECKING:
    from cnvlib.cnary import CopyNumArray
    from cnvlib.vary import VariantArray

COLUMNS = ["purity", "ploidy", "score"]

# Standard deviation of a segment's log2 ratio around its expected value
LOG2_NOISE = 0.10
# Laplace scale, in copies, of the prior on a segment's total copy number
# around the ploidy
STATE_PRIOR_SCALE = 0.5
# Prior share of the most balanced minor-allele split of each total copy number
BALANCED_SPLIT_PRIOR = 0.7
# Weight and log2 span of the uniform outlier component of each segment
OUTLIER_FRACTION = 0.01
OUTLIER_LOG2_SPAN = 10.0
# Score penalty, in log-likelihood units, per unit of ploidy away from the
# expected ploidy
PLOIDY_PENALTY = 1.0
# Minimum improvement over a copy-neutral fit, in log-likelihood units per unit
# of segment weight (weights are normalized to a mean of 1)
MIN_EVIDENCE = 0.5
# A segment's allele counts weigh at most as much as this many SNPs
SNP_CAP = 50
# Beta-binomial intra-class correlations; each grid point takes the best
BAF_DISPERSIONS = (0.005, 0.02, 0.05, 0.1)
# Minor-allele frequencies at which the allele-count likelihood is tabulated
BAF_GRID = np.linspace(0.0, 0.5, 201)
# Floors on expected values, for sequencing error and homozygous deletions
MIN_EXPECTED_BAF = 0.01
MIN_EXPECTED_RATIO = 0.03
# Decimal places to which scores are rounded before ranking; scores equal at
# this precision are tied
SCORE_DECIMALS = 8
MIN_SEGMENTS = 3


def do_purity(
    segments: CopyNumArray,
    variants: VariantArray | None = None,
    min_purity: float = 0.1,
    max_purity: float = 1.0,
    purity_step: float = 0.01,
    min_ploidy: float = 1.5,
    max_ploidy: float = 5.0,
    ploidy_step: float = 0.1,
    max_copies: int = 8,
    baf_weight: float = 1.0,
    method: str = "likelihood",
    expected_ploidy: float = 2.0,
) -> pd.DataFrame:
    """Estimate tumor purity and ploidy by grid search.

    Parameters
    ----------
    segments : CopyNumArray
        Segmented copy ratios (.cns). Only autosomes are used.
    variants : VariantArray or None
        Heterozygous SNPs from a VCF, with read counts in the ``alt_count``
        and ``depth`` columns.
    min_purity, max_purity, purity_step : float
        Range and step size of the purity grid.
    min_ploidy, max_ploidy, ploidy_step : float
        Range and step size of the ploidy grid.
    max_copies : int
        Highest total copy number of a segment in the tumor cells.
    baf_weight : float
        Weight of the allele-count term relative to the copy-ratio term; 0
        ignores the allele counts.
    method : str
        Estimation method: 'likelihood'. 'kde' is a deprecated alias.
    expected_ploidy : float
        Ploidy preferred when the data do not decide, and reported when the
        estimate falls back to purity 1.0.

    Returns
    -------
    pd.DataFrame
        Columns purity, ploidy and score, one row per grid point, best first;
        rows with equal scores are ordered by higher purity, then by ploidy
        nearer the expected one. The score is the log-likelihood less the
        ploidy penalty; only differences between rows are meaningful. When the
        copy-number changes are too weak to estimate purity, the first row is
        purity 1.0 at the expected ploidy, scored by the copy-neutral fit.
    """
    if method == "kde":
        # This reaches library callers only (CPython shows it by default when
        # the caller is __main__); the purity command logs its own warning and
        # passes 'likelihood'.
        warnings.warn(
            "method='kde' is deprecated and is now an alias of "
            "method='likelihood'; the alias will be removed in CNVkit 1.0.",
            DeprecationWarning,
            stacklevel=2,
        )
    elif method != "likelihood":
        raise ValueError(f"Unsupported method: {method!r}; use 'likelihood'")
    if not 0 < min_purity < max_purity <= 1:
        raise ValueError(
            "Purity range must satisfy 0 < min_purity < max_purity <= 1; "
            f"got {min_purity}, {max_purity}"
        )
    if not 0 < min_ploidy < max_ploidy:
        raise ValueError(
            "Ploidy range must satisfy 0 < min_ploidy < max_ploidy; "
            f"got {min_ploidy}, {max_ploidy}"
        )
    if not (0 < purity_step < np.inf and 0 < ploidy_step < np.inf):
        raise ValueError(
            f"Step sizes must be positive; got {purity_step}, {ploidy_step}"
        )
    if not 0 <= baf_weight < np.inf:
        raise ValueError(
            f"baf_weight must be finite and non-negative, got {baf_weight}"
        )
    if max_copies < 1:
        raise ValueError(f"max_copies must be at least 1, got {max_copies}")
    if not 1 <= expected_ploidy <= max_copies:
        raise ValueError(
            f"expected_ploidy must be between 1 and max_copies ({max_copies}), "
            f"got {expected_ploidy}"
        )

    segments, log2s, weights = _segment_values(segments)
    if len(log2s) < MIN_SEGMENTS:
        logging.warning(
            "Too few autosomal segments (%d) to estimate purity", len(log2s)
        )
        return pd.DataFrame(columns=COLUMNS)
    weights = weights / weights.mean()

    count_tables = None
    if variants is not None and baf_weight > 0:
        count_tables = _allele_count_tables(segments, variants, baf_weight)
    if count_tables is None:
        logging.info(
            "Without allele counts, solutions that add the same number of copies "
            "to every segment fit equally well; preferring ploidy near %g",
            expected_ploidy,
        )

    purities = _grid(min_purity, max_purity, purity_step)
    ploidies = _grid(min_ploidy, max_ploidy, ploidy_step)
    logging.info(
        "Searching %d x %d purity/ploidy grid (%d points)",
        len(purities),
        len(ploidies),
        len(purities) * len(ploidies),
    )
    score, null_score = _score_grid(
        log2s, weights, count_tables, purities, ploidies, max_copies
    )
    penalty = PLOIDY_PENALTY * np.abs(ploidies - expected_ploidy)
    score = score - penalty[None, :]
    null_score = null_score - penalty[None, :]

    pur_col = np.repeat(purities, len(ploidies))
    plo_col = np.tile(ploidies, len(purities))
    score_col = score.ravel()
    # Best score first. Scores equal to SCORE_DECIMALS decimal places are tied,
    # and ties go to higher purity, then to the ploidy nearest the expected one
    order = np.lexsort(
        (
            np.abs(plo_col - expected_ploidy),
            -pur_col,
            -np.round(score_col, SCORE_DECIMALS),
        )
    )
    result = pd.DataFrame(
        {"purity": pur_col[order], "ploidy": plo_col[order], "score": score_col[order]}
    )

    evidence = (score.max() - null_score.max()) / len(log2s)
    logging.info(
        "Copy-number states improve on a copy-neutral fit by %.3f per segment",
        evidence,
    )
    if evidence < MIN_EVIDENCE:
        logging.warning(
            "Copy-number changes are too weak to estimate purity: the best fit "
            "improves on a copy-neutral genome by %.2f log-likelihood units per "
            "segment, below the minimum of %g. Reporting purity 1.0 and ploidy "
            "%g, which leaves copy ratios unscaled in 'call'.",
            evidence,
            MIN_EVIDENCE,
            expected_ploidy,
        )
        same = np.isclose(result["purity"], 1.0) & np.isclose(
            result["ploidy"], expected_ploidy
        )
        fallback = pd.DataFrame(
            {"purity": [1.0], "ploidy": [expected_ploidy], "score": [null_score.max()]}
        )
        return pd.concat([fallback, result[~same]], ignore_index=True)

    best_purity = result["purity"].iloc[0]
    best_ploidy = result["ploidy"].iloc[0]
    if (
        np.isclose(best_purity, purities[0])
        or (np.isclose(best_purity, purities[-1]) and purities[-1] < 1)
        or np.isclose(best_ploidy, ploidies[0])
        or np.isclose(best_ploidy, ploidies[-1])
    ):
        logging.warning(
            "The best fit (purity %.2f, ploidy %g) is at the edge of the search "
            "grid; consider widening the purity or ploidy range.",
            best_purity,
            best_ploidy,
        )
    return result


def _grid(start: float, stop: float, step: float) -> np.ndarray:
    """Values from start up to stop in increments of step, ending at stop.

    Values and bounds are rounded to 10 decimal places to remove floating-point
    residue. When step does not divide the range, the last increment is
    shorter, so that stop (such as a purity of 1.0) is always evaluated.
    """
    start, stop = np.round(np.array([start, stop], dtype=float), 10)
    values = np.round(np.arange(start, stop, step), 10)
    return np.append(values[values < stop], stop)


def _segment_values(
    segments: CopyNumArray,
) -> tuple[CopyNumArray, np.ndarray, np.ndarray]:
    """Autosomal segments with a usable log2 ratio and a positive weight.

    Returns the segments, their log2 ratios, and their weights.
    """
    segments = segments.autosomes()
    log2s = segments["log2"].to_numpy(dtype=float)
    if "weight" in segments:
        weights = segments["weight"].to_numpy(dtype=float)
    elif "probes" in segments:
        weights = segments["probes"].to_numpy(dtype=float)
    else:
        weights = np.ones(len(segments))
    keep = np.isfinite(log2s) & np.isfinite(weights) & (weights > 0)
    return segments[keep], log2s[keep], weights[keep]


def _allele_count_tables(
    segments: CopyNumArray, variants: VariantArray, baf_weight: float
) -> np.ndarray | None:
    """Log-likelihood of each segment's SNP read counts on a grid of minor BAFs.

    Each SNP's alternate-allele count follows a beta-binomial distribution whose
    mean is the minor-allele frequency or its complement with equal probability,
    since the phase of the alternate allele is unknown. A segment's
    log-likelihood is the sum over its SNPs, scaled down to the weight of
    `SNP_CAP` SNPs and multiplied by `baf_weight`.

    Returns an array of shape (dispersions, segments, BAF grid), or None if no
    heterozygous SNP with read counts falls within the segments.
    """
    if "alt_count" not in variants or "depth" not in variants:
        logging.warning(
            "The VCF has no allele read counts; estimating purity from copy "
            "ratios alone"
        )
        return None
    het = variants.heterozygous()
    het_alt = het["alt_count"].to_numpy(dtype=float)
    het_depth = het["depth"].to_numpy(dtype=float)
    usable = np.isfinite(het_alt) & np.isfinite(het_depth) & (het_depth > 0)
    if "alt_freq" in het:
        # The VCF reader records a missing allele count (no AD) as 0 and leaves
        # its alt_freq undefined; such a count is unknown, not zero
        usable &= np.isfinite(het["alt_freq"].to_numpy(dtype=float))
    het = het[usable]
    seg_idx, alts, depths = [], [], []
    for i, (_seg, snps) in enumerate(
        het.by_ranges(segments, mode="outer", keep_empty=True)
    ):
        seg_idx.append(np.full(len(snps), i))
        alts.append(snps["alt_count"].to_numpy(dtype=float))
        depths.append(snps["depth"].to_numpy(dtype=float))
    seg_index = np.concatenate(seg_idx)
    depth = np.rint(np.concatenate(depths))
    alt = np.clip(np.rint(np.concatenate(alts)), 0, depth)
    if not len(alt):
        logging.warning(
            "No heterozygous SNPs with read counts fall within the autosomal "
            "segments; estimating purity from copy ratios alone"
        )
        return None
    logging.info(
        "Using read counts of %d heterozygous SNPs in %d of %d segments",
        len(alt),
        len(np.unique(seg_index)),
        len(segments),
    )

    # Tabulate each distinct (alt, depth) pair once, then sum per segment
    pairs, pair_index = np.unique(
        np.column_stack([alt, depth]), axis=0, return_inverse=True
    )
    snps_by_pair = sparse.csr_matrix(
        (np.ones(len(alt)), (seg_index, pair_index)),
        shape=(len(segments), len(pairs)),
    )
    n_snps = np.bincount(seg_index, minlength=len(segments))
    scale = baf_weight * np.minimum(1.0, SNP_CAP / np.maximum(n_snps, 1))
    pair_alt = pairs[:, :1]
    pair_depth = pairs[:, 1:]
    baf = np.clip(BAF_GRID, MIN_EXPECTED_BAF, 0.5)[None, :]
    tables = np.empty((len(BAF_DISPERSIONS), len(segments), len(BAF_GRID)))
    for k, rho in enumerate(BAF_DISPERSIONS):
        conc = (1 - rho) / rho
        per_pair = np.logaddexp(
            betabinom.logpmf(pair_alt, pair_depth, baf * conc, (1 - baf) * conc),
            betabinom.logpmf(pair_alt, pair_depth, (1 - baf) * conc, baf * conc),
        ) - np.log(2)
        tables[k] = scale[:, None] * (snps_by_pair @ per_pair)
    return tables


def _states(max_copies: int, with_alleles: bool) -> tuple[np.ndarray, np.ndarray]:
    """Total and minor-allele copy numbers of each candidate state.

    Without allele counts the minor allele is not observed, so each total copy
    number is one state, recorded with its most balanced split.
    """
    if with_alleles:
        pairs = [(n, m) for n in range(max_copies + 1) for m in range(n // 2 + 1)]
    else:
        pairs = [(n, n // 2) for n in range(max_copies + 1)]
    totals, minors = (np.array(column) for column in zip(*pairs, strict=True))
    return totals, minors


def _state_log_prior(
    totals: np.ndarray, minors: np.ndarray, ploidies: np.ndarray, max_copies: int
) -> tuple[np.ndarray, np.ndarray]:
    """Log prior of each state at each ploidy, and of each minor-allele split.

    The total copy number has a discrete Laplace prior centered on the ploidy.
    Within a total, the most balanced split takes `BALANCED_SPLIT_PRIOR` and
    the other splits share the rest; this term applies only to segments with
    allele counts.

    Returns arrays of shape (ploidies, states) and (states,).
    """
    copies = np.arange(max_copies + 1)
    log_total = -np.abs(copies[None, :] - ploidies[:, None]) / STATE_PRIOR_SCALE
    log_total -= logsumexp(log_total, axis=1, keepdims=True)
    n_splits = totals // 2 + 1
    split = np.where(
        n_splits == 1,
        1.0,
        np.where(
            minors == totals // 2,
            BALANCED_SPLIT_PRIOR,
            (1 - BALANCED_SPLIT_PRIOR) / np.maximum(n_splits - 1, 1),
        ),
    )
    return log_total[:, totals], np.log(split)


def _score_grid(
    log2s: np.ndarray,
    weights: np.ndarray,
    count_tables: np.ndarray | None,
    purities: np.ndarray,
    ploidies: np.ndarray,
    max_copies: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Log-likelihood of each grid point, and of a copy-neutral fit at each.

    Each segment takes its best-fitting state, or a uniform outlier component
    when that fits better. The copy-neutral fit assigns every segment the
    balanced state nearest the ploidy. With allele counts, each grid point
    takes the dispersion that fits it best.

    Returns two arrays of shape (purities, ploidies).
    """
    totals, minors = _states(max_copies, count_tables is not None)
    log_prior, log_split = _state_log_prior(totals, minors, ploidies, max_copies)
    baseline = np.clip(np.rint(ploidies), 0, max_copies)
    neutral_state = np.array(
        [np.flatnonzero((totals == n) & (minors == n // 2))[0] for n in baseline]
    )
    neutral_rows = np.arange(len(ploidies))

    if count_tables is None:
        tables = np.zeros((1, len(log2s), len(BAF_GRID)))
    else:
        tables = count_tables
    has_snps = tables[0].any(axis=1)
    # Per segment and dispersion: the outlier component's density, with the
    # allele counts averaged over a uniform BAF
    log_outlier = (
        np.log(OUTLIER_FRACTION)
        - np.log(OUTLIER_LOG2_SPAN)
        + logsumexp(tables, axis=2)
        - np.log(len(BAF_GRID))
    )
    # Per state and segment: the prior, including the split for SNP segments
    prior = log_prior[:, :, None] + np.where(has_snps, log_split[:, None], 0.0)

    grid_step = BAF_GRID[1] - BAF_GRID[0]
    log_inlier = np.log1p(-OUTLIER_FRACTION)
    log_norm = np.log(LOG2_NOISE * np.sqrt(2 * np.pi))
    score = np.full((len(purities), len(ploidies)), -np.inf)
    null_score = np.full((len(purities), len(ploidies)), -np.inf)
    for i, pur in enumerate(purities):
        ratios = (pur * totals[None, :] + 2 * (1 - pur)) / (
            pur * ploidies[:, None] + 2 * (1 - pur)
        )
        expected_log2 = np.log2(np.maximum(ratios, MIN_EXPECTED_RATIO))
        resid = (log2s[None, None, :] - expected_log2[:, :, None]) / LOG2_NOISE
        loglik = prior - 0.5 * resid**2 - log_norm

        # Expected minor BAF of each state; a state with no copies at full
        # purity has no reads, so its BAF is immaterial
        denom = pur * totals + 2 * (1 - pur)
        bafs = np.divide(
            pur * minors + 1 - pur,
            denom,
            out=np.full(len(totals), 0.5),
            where=denom > 0,
        )
        pos = np.clip(bafs, MIN_EXPECTED_BAF, 0.5) / grid_step
        lower = np.minimum(np.floor(pos).astype(int), len(BAF_GRID) - 2)
        frac = pos - lower
        for k in range(len(tables)):
            baf_loglik = (
                tables[k][:, lower] * (1 - frac) + tables[k][:, lower + 1] * frac
            ).T
            combined = loglik + baf_loglik[None, :, :]
            fit = np.logaddexp(combined.max(axis=1) + log_inlier, log_outlier[k])
            neutral = np.logaddexp(
                combined[neutral_rows, neutral_state] + log_inlier, log_outlier[k]
            )
            score[i] = np.maximum(score[i], fit @ weights)
            null_score[i] = np.maximum(null_score[i], neutral @ weights)
    return score, null_score


def read_purity_tsv(fname: str) -> tuple[float, float]:
    """Read the best purity and ploidy from a purity output TSV.

    Parameters
    ----------
    fname : str
        Path to a purity output file (tab-separated with columns
        purity, ploidy, score).

    Returns
    -------
    tuple of (float, float)
        The purity and ploidy values from the first (best-scoring) row.

    Raises
    ------
    ValueError
        If the file has no rows, if purity is not in (0, 1], or if ploidy is
        less than 1.
    """
    table = pd.read_csv(fname, sep="\t", nrows=1)
    if table.empty:
        raise ValueError(f"{fname} contains no purity estimate")
    pur = float(table["purity"].iloc[0])
    plo = float(table["ploidy"].iloc[0])
    if not 0.0 < pur <= 1.0:
        raise ValueError(f"Purity in {fname} must be in (0, 1], got {pur}")
    if plo < 1:
        raise ValueError(f"Ploidy in {fname} must be >= 1, got {plo}")
    return pur, plo
