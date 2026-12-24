"""Supporting functions for the text/tabular-reporting commands.

Namely: breaks, genemetrics.
"""

from __future__ import annotations

import collections
import math
import warnings
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
from scipy import stats

from . import descriptives, params, segmetrics
from .cnary import gene_runs, is_female_default
from .segmetrics import segment_mean

if TYPE_CHECKING:
    from collections.abc import Iterator

    from numpy import float64, ndarray

    from cnvlib.cnary import CopyNumArray


# _____________________________________________________________________________
# breaks


def do_breaks(
    probes: CopyNumArray, segments: CopyNumArray, min_probes: int = 1
) -> pd.DataFrame:
    """List the targeted genes in which a copy number breakpoint occurs.

    Parameters
    ----------
    probes : CopyNumArray
        Bin-level copy number data.
    segments : CopyNumArray
        Segmented copy number data.
    min_probes : int, optional
        Minimum number of probes required on each side of the breakpoint.
        Default is 1.

    Returns
    -------
    pd.DataFrame
        Table with columns: gene, chromosome, location, change,
        probes_left, probes_right.
    """
    intervals = get_gene_intervals(probes)
    bpoints = get_breakpoints(intervals, segments, min_probes)
    return pd.DataFrame.from_records(
        bpoints,
        columns=[
            "gene",
            "chromosome",
            "location",
            "change",
            "probes_left",
            "probes_right",
        ],
    )


def get_gene_intervals(
    all_probes: CopyNumArray, ignore: tuple[str, ...] = params.IGNORE_GENE_NAMES
) -> collections.defaultdict[str, list[tuple[str, ndarray, int]]]:
    """Tally each gene locus's bin positions, grouped by chromosome.

    Return a dict of chromosomes to a list of tuples: (gene name, starts, end),
    where starts holds the start position of each bin at that locus, in genomic
    order, and end is the last bin's end position.

    Loci are grouped as `CopyNumArray.by_gene` groups them, via
    `cnvlib.cnary.gene_runs`: a bin naming several comma-separated genes belongs
    to the locus of each of them, and a name recurring at several loci -- a
    repeat family, say -- yields one entry per locus rather than one entry
    reaching from its first occurrence to its last.
    """
    ignore = (*ignore, *params.ANTITARGET_ALIASES)
    intervals = collections.defaultdict(list)
    for chrom, subarr in all_probes.by_chromosome():
        starts = subarr["start"].to_numpy()
        ends = subarr["end"].to_numpy()
        for start_pos, end_pos, gene in gene_runs(subarr["gene"], ignore):
            if gene:  # A trailing comma in the gene field names nothing
                intervals[chrom].append(
                    (gene, starts[start_pos:end_pos], ends[end_pos - 1])
                )
    return intervals


def get_breakpoints(
    intervals: collections.defaultdict[str, list[tuple[str, ndarray, int]]],
    segments: CopyNumArray,
    min_probes: int,
) -> list[tuple[str, str, int, float64, int, int]]:
    """Identify segment breaks within the targeted intervals."""
    # TODO use segments.by_ranges(intervals)
    breakpoints = []
    for i, curr_row in enumerate(segments[:-1]):
        curr_chrom = curr_row.chromosome
        curr_end = curr_row.end
        next_row = segments[i + 1]
        # Skip if this segment is the last (or only) one on this chromosome
        if next_row.chromosome != curr_chrom:
            continue
        for gname, gstarts, gend in intervals[curr_chrom]:
            if gstarts[0] < curr_end < gend:
                # The two sides partition the locus's bins, so one count suffices
                probes_left = int((gstarts < curr_end).sum())
                probes_right = len(gstarts) - probes_left
                if probes_left >= min_probes and probes_right >= min_probes:
                    breakpoints.append(
                        (
                            gname,
                            curr_chrom,
                            math.ceil(curr_end),
                            next_row.log2 - curr_row.log2,
                            probes_left,
                            probes_right,
                        )
                    )
    breakpoints.sort(key=lambda row: (min(row[4], row[5]), abs(row[3])), reverse=True)
    return breakpoints


# _____________________________________________________________________________
# genemetrics


def do_genemetrics(
    cnarr: CopyNumArray,
    segments: CopyNumArray | None = None,
    threshold: float = 0.2,
    min_probes: int = 3,
    skip_low: bool = False,
    is_haploid_x_reference: bool = False,
    is_sample_female: bool | None = None,
    diploid_parx_genome: str | None = None,
    location_stats: tuple[()] | list[str] = (),
    spread_stats: tuple[()] | list[str] = (),
    interval_stats: tuple[()] | list[str] = (),
    alpha: float = 0.05,
    bootstraps: int = 100,
    smoothed: bool | int = 10,
) -> pd.DataFrame:
    """Identify targeted genes with copy number gain or loss.

    Parameters
    ----------
    cnarr : CopyNumArray
        Bin-level copy number data.
    segments : CopyNumArray, optional
        Segmented copy number data. If provided, metrics are calculated
        per segment.
    threshold : float, optional
        Minimum absolute log2 ratio to consider a gene altered. Default is 0.2.
    min_probes : int, optional
        Minimum number of probes required to report a gene. Default is 3.
    skip_low : bool, optional
        Skip bins with low coverage. Default is False.
    is_haploid_x_reference : bool, optional
        Whether reference is male (haploid X). Default is False.
    is_sample_female : bool, optional
        Whether sample is female. If None, inferred from data.
    diploid_parx_genome : str, optional
        Reference genome name for pseudo-autosomal region handling
        (e.g., 'grch37', 'grch38').
    location_stats : list of str, optional
        Location statistics to compute: 'mean', 'median', 'mode', 'p_ttest'.
        Default is empty tuple.
    spread_stats : list of str, optional
        Spread statistics to compute: 'stdev', 'mad', 'mse', 'iqr', 'bivar', 'sem'.
        Default is empty tuple.
    interval_stats : list of str, optional
        Interval statistics to compute: 'ci' (confidence interval),
        'pi' (prediction interval). Default is empty tuple.
    alpha : float, optional
        Significance level for confidence/prediction intervals. Default is 0.05.
    bootstraps : int, optional
        Number of bootstrap iterations for confidence intervals. Default is 100.
    smoothed : bool or int, optional
        Smoothed bootstrap threshold for confidence intervals. If bool: True to
        always use smoothed bootstrap, False to never use it. If int: use smoothed
        bootstrap when gene has <= this many bins. Smoothed bootstrap adds
        Gaussian noise to improve CI accuracy for small genes. BCa correction
        is applied when smoothing is not used. Default is 10. Bins without a
        "weight" column have equal weights and no noise estimate, so the
        confidence intervals of smoothed genes are too narrow.

    Returns
    -------
    pd.DataFrame
        Table of genes with copy number alterations, including gene name,
        chromosome, log2 ratio, and probe counts.
    """
    if is_sample_female is None:
        is_sample_female = is_female_default(
            cnarr.guess_xx(
                is_haploid_x_reference=is_haploid_x_reference,
                diploid_parx_genome=diploid_parx_genome,
            )
        )
    cnarr = cnarr.shift_xx(
        is_haploid_x_reference, is_sample_female, diploid_parx_genome
    )
    if segments:
        segments = segments.shift_xx(
            is_haploid_x_reference, is_sample_female, diploid_parx_genome
        )
        rows = gene_metrics_by_segment(
            cnarr,
            segments,
            threshold,
            skip_low,
            location_stats,
            spread_stats,
            interval_stats,
            alpha,
            bootstraps,
            smoothed,
        )
    else:
        rows = gene_metrics_by_gene(
            cnarr,
            threshold,
            skip_low,
            location_stats,
            spread_stats,
            interval_stats,
            alpha,
            bootstraps,
            smoothed,
        )
    rows_list = list(rows)
    columns = rows_list[0].index if len(rows_list) else cnarr._required_columns
    columns = ["gene"] + [col for col in columns if col != "gene"]
    table = pd.DataFrame.from_records(rows_list).reindex(columns=columns)
    if min_probes and len(table):
        n_probes = (
            table.segment_probes if "segment_probes" in table.columns else table.probes
        )
        table = table[n_probes >= min_probes]
    if "ci" in interval_stats and "weight" not in cnarr and len(table):
        n_bins = table.probes - table.low_probes if skip_low else table.probes
        segmetrics.warn_if_unsmoothed(n_bins, smoothed)
    return table


def gene_metrics_by_gene(
    cnarr: CopyNumArray,
    threshold: float,
    skip_low: bool = False,
    location_stats: tuple[()] | list[str] = (),
    spread_stats: tuple[()] | list[str] = (),
    interval_stats: tuple[()] | list[str] = (),
    alpha: float = 0.05,
    bootstraps: int = 100,
    smoothed: bool | int = 10,
) -> Iterator[pd.Series]:
    """Identify genes where average bin copy ratio value exceeds `threshold`.

    NB: Adjust the sample's sex-chromosome log2 values beforehand with shift_xx,
    otherwise all chrX/chrY genes may be reported gained/lost.
    """
    for row in group_by_genes(
        cnarr,
        skip_low,
        location_stats,
        spread_stats,
        interval_stats,
        alpha,
        bootstraps,
        smoothed,
    ):
        if abs(row.log2) >= threshold and row.gene:
            yield row


def gene_metrics_by_segment(
    cnarr: CopyNumArray,
    segments: CopyNumArray,
    threshold: float,
    skip_low: bool = False,
    location_stats: tuple[()] | list[str] = (),
    spread_stats: tuple[()] | list[str] = (),
    interval_stats: tuple[()] | list[str] = (),
    alpha: float = 0.05,
    bootstraps: int = 100,
    smoothed: bool | int = 10,
) -> Iterator[pd.Series]:
    """Identify genes where segmented copy ratio exceeds `threshold`.

    In the output table, show each segment's weight and probes as segment_weight
    and segment_probes, alongside the gene-level weight and probes. Other
    columns of `segments` keep their names, unless the same statistic is
    requested for the genes. The plain name then holds the gene's value, and
    ``segment_<name>`` holds the segment's.

    NB: Adjust the sample's sex-chromosome log2 values beforehand with shift_xx,
    otherwise all chrX/chrY genes may be reported gained/lost.
    """
    stat_cols = _stat_columns(location_stats, spread_stats, interval_stats)
    out_names = {
        col: f"segment_{col}" if col in stat_cols else col
        for col in segments.data.columns
        if col not in cnarr.data.columns and col not in ("depth", "probes", "weight")
    }
    for colname in out_names:
        cnarr[colname] = np.nan
    for segment, subprobes in cnarr.by_ranges(segments):
        if abs(segment.log2) >= threshold:
            for row in group_by_genes(
                subprobes,
                skip_low,
                location_stats,
                spread_stats,
                interval_stats,
                alpha,
                bootstraps,
                smoothed,
            ):
                row["log2"] = segment.log2
                if hasattr(segment, "weight"):
                    row["segment_weight"] = segment.weight
                if hasattr(segment, "probes"):
                    row["segment_probes"] = segment.probes
                for colname, out_name in out_names.items():
                    row[out_name] = getattr(segment, colname)
                yield row


def _stat_columns(
    location_stats: tuple[()] | list[str],
    spread_stats: tuple[()] | list[str],
    interval_stats: tuple[()] | list[str],
) -> list[str]:
    """Name the output columns of the requested statistics.

    The ci and pi bounds are always in this order, not the order of
    `interval_stats`, which follows the command line.
    """
    return [
        *location_stats,
        *spread_stats,
        *(
            f"{name}_{bound}"
            for name in ("ci", "pi")
            if name in interval_stats
            for bound in ("lo", "hi")
        ),
    ]


def compute_gene_stats(
    bins: CopyNumArray,
    gene_log2: float,
    location_stats: tuple[()] | list[str] = (),
    spread_stats: tuple[()] | list[str] = (),
    interval_stats: tuple[()] | list[str] = (),
    alpha: float = 0.05,
    bootstraps: int = 100,
    smoothed: bool | int = 10,
) -> dict:
    """Compute statistics for bins within a gene.

    Similar to segmetrics.do_segmetrics, but for gene-level bins.
    Bins with NaN weights are excluded before computing interval statistics.

    Parameters
    ----------
    bins : CopyNumArray
        Bins within the gene.
    gene_log2 : float
        Gene's mean log2 value.
    location_stats : list of str, optional
        Location statistics to compute.
    spread_stats : list of str, optional
        Spread statistics to compute.
    interval_stats : list of str, optional
        Interval statistics to compute.
    alpha : float, optional
        Significance level for intervals.
    bootstraps : int, optional
        Number of bootstrap iterations.
    smoothed : bool or int, optional
        Smoothed bootstrap threshold for confidence intervals. If bool: True to
        always use smoothed bootstrap, False to never use it. If int: use smoothed
        bootstrap when gene has <= this many bins. Default is 10.

    Returns
    -------
    dict
        The requested statistics by name, with the ci and pi bounds always in
        that order. A statistic is NaN where the gene's bins do not support it,
        as none does for a gene with no usable bins.
    """
    warnings.simplefilter("ignore", RuntimeWarning)

    if not any((location_stats, spread_stats, interval_stats)):
        return {}

    # A gene left with no usable bins reports every requested statistic as
    # NaN, so that each row of the table carries the same fields.
    stats_dict: dict[str, float] = dict.fromkeys(
        _stat_columns(location_stats, spread_stats, interval_stats), np.nan
    )
    bins_log2 = bins["log2"].to_numpy()
    if len(bins_log2) == 0:
        return stats_dict

    stat_funcs = {
        "mean": np.mean,
        "median": np.median,
        "mode": descriptives.modal_location,
        "p_ttest": lambda a: stats.ttest_1samp(a, 0.0, nan_policy="omit")[1],
        "stdev": np.std,
        "mad": descriptives.median_absolute_deviation,
        "mse": descriptives.mean_squared_error,
        "iqr": descriptives.interquartile_range,
        "bivar": descriptives.biweight_midvariance,
        "sem": stats.sem,
        "ci": segmetrics.make_ci_func(alpha, bootstraps, smoothed),
        "pi": segmetrics.make_pi_func(alpha),
    }

    # Location statistics
    for statname in location_stats:
        func = stat_funcs[statname]
        stats_dict[statname] = func(bins_log2)

    # Spread statistics (deviations from gene mean)
    if spread_stats:
        deviations = bins_log2 - gene_log2
        for statname in spread_stats:
            func = stat_funcs[statname]
            stats_dict[statname] = func(deviations)

    # Interval statistics -- filter NaN weights to avoid poisoning np.average
    weights = bins["weight"].to_numpy() if "weight" in bins else np.ones(len(bins_log2))
    valid = ~np.isnan(weights)
    if not valid.all():
        bins_log2 = bins_log2[valid]
        weights = weights[valid]
    if len(bins_log2) == 0:
        return stats_dict
    if "ci" in interval_stats:
        ci_lo, ci_hi = stat_funcs["ci"](bins_log2, weights)
        stats_dict["ci_lo"] = ci_lo
        stats_dict["ci_hi"] = ci_hi
    if "pi" in interval_stats:
        pi_lo, pi_hi = stat_funcs["pi"](bins_log2, weights)
        stats_dict["pi_lo"] = pi_lo
        stats_dict["pi_hi"] = pi_hi

    return stats_dict


def group_by_genes(
    cnarr: CopyNumArray,
    skip_low: bool,
    location_stats: tuple[()] | list[str] = (),
    spread_stats: tuple[()] | list[str] = (),
    interval_stats: tuple[()] | list[str] = (),
    alpha: float = 0.05,
    bootstraps: int = 100,
    smoothed: bool | int = 10,
) -> Iterator[pd.Series]:
    """Group probe and coverage data by gene.

    Bins with NaN weights are excluded from weight sums and depth averages.

    Return an iterator of one row per gene, in chromosomal order.
    """
    ignore = ("", *params.ANTITARGET_ALIASES)
    for gene, rows in cnarr.by_gene():
        if not rows or gene in ignore:
            continue
        # One bin set for the log2 value and every statistic about it
        is_low = rows.low_coverage_mask()
        bins = rows[~is_low] if skip_low else rows
        segmean = segment_mean(bins)
        outrow = rows[0].copy()
        outrow["end"] = rows.end.iat[-1]
        outrow["gene"] = gene
        outrow["log2"] = segmean
        outrow["probes"] = len(rows)
        outrow["low_probes"] = int(is_low.sum())
        if "weight" in rows:
            wt = rows["weight"]
            outrow["weight"] = float(np.nansum(wt.to_numpy()))
            if "depth" in rows:
                valid = ~np.isnan(wt)
                if valid.any():
                    outrow["depth"] = np.average(
                        rows["depth"][valid], weights=wt[valid]
                    )
                else:
                    outrow["depth"] = rows["depth"].mean()
        elif "depth" in rows:
            outrow["depth"] = rows["depth"].mean()

        # Compute statistics if requested
        if any((location_stats, spread_stats, interval_stats)):
            gene_stats = compute_gene_stats(
                bins,
                segmean,
                location_stats,
                spread_stats,
                interval_stats,
                alpha,
                bootstraps,
                smoothed,
            )
            for stat_name, stat_value in gene_stats.items():
                outrow[stat_name] = stat_value

        yield outrow
