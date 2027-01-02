"""Segmentation of copy number values."""

from __future__ import annotations

import locale
import logging
import tempfile
from io import StringIO
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from skgenome import tabio
from skgenome.combiners import join_strings
from skgenome.genomebuild import get_genome_build
from skgenome.intersect import iter_slices

from .. import core, parallel, params, smoothing
from ..cnary import CopyNumArray as CNA
from . import cbs, haar, hmm, none

if TYPE_CHECKING:
    from cnvlib.vary import VariantArray


SEGMENT_METHODS = ("cbs", "haar", "none", "hmm", "hmm-tumor", "hmm-germline")
# HMM method variants, for dispatch (replaces scattered method.startswith("hmm"))
_HMM_METHODS = frozenset({"hmm", "hmm-tumor", "hmm-germline"})

#: Methods that read `threshold` as a significance level (DNAcopy's alpha for
#: 'cbs', the FDR q-value for 'haar'), mapped to the level used when the caller
#: gives none. The HMM methods read `threshold` as a smoothing window width in
#: bins instead, and 'none' ignores it.
DEFAULT_SIGNIFICANCE_THRESHOLDS = {"cbs": 0.0001, "haar": 0.0001}

#: Warn when at least this fraction of autosomal bins have no or near-zero
#: coverage. At 1%, placeholder values injected into a clean WGS profile already
#: shift CBS segment means by about 0.2 log2 and multiply the haar segment count
#: about 80-fold, while the targeted test fixtures stay below 0.3%.
LOW_COVERAGE_WARN_FRACTION = 0.01


def do_segmentation(
    cnarr: CNA,
    method: str,
    diploid_parx_genome: str | None = None,
    threshold: float | None = None,
    variants: VariantArray | None = None,
    skip_low: bool = False,
    skip_outliers: int = 10,
    min_weight: int = 0,
    save_dataframe: bool = False,
    rscript_path: str = "Rscript",
    processes: int = 1,
    smooth_cbs: bool = False,
    centromere_genome: str | None = None,
) -> CNA | tuple[CNA, str]:
    """Infer copy number segments from the given coverage table.

    Parameters
    ----------
    cnarr : CopyNumArray
        Bin-level copy number ratios (.cnr file).
    method : str
        Segmentation algorithm: 'cbs', 'haar', 'none', 'hmm', 'hmm-tumor',
        or 'hmm-germline'.
    diploid_parx_genome : str, optional
        Reference genome name for pseudo-autosomal region handling, as
        registered in `skgenome.genomebuild` (e.g., 'grch38').
    threshold : float, optional
        For 'cbs', the significance level (alpha) passed to DNAcopy; for
        'haar', the false discovery rate (q-value); for the HMM methods, the
        smoothing window width in bins, which must be a finite number of at
        least 2 and is truncated to an integer. Unused by 'none'. If None,
        'cbs' and 'haar' use 0.0001 and the HMM methods estimate the window
        width from the data.
    variants : VariantArray, optional
        Heterozygous SNPs, to segment by allele frequency as well as log2 ratio.
        If none of them is informative, the segments are the same as without
        variants.
    skip_low : bool, optional
        Skip bins with low coverage. Default is False.
    skip_outliers : int, optional
        Skip bins with log2 ratios more than this many standard deviations
        from the chromosome arm mean. Default is 10.
    min_weight : int, optional
        Minimum weight threshold for including bins. Default is 0. Has no effect
        if the bins have no "weight" column.
    save_dataframe : bool, optional
        Return the R dataframe as a string along with segments. Default is False.
    rscript_path : str, optional
        Path to Rscript executable for the CBS method. Default is "Rscript".
    processes : int, optional
        Number of parallel processes to use. Default is 1.
    smooth_cbs : bool, optional
        Apply smoothing to CBS segmentation results. Default is False.
    centromere_genome : str, optional
        Genome build of the bins, as registered in `skgenome.genomebuild` (e.g.,
        'grch38'), to divide chromosomes into arms at its centromeres. If None,
        or for chromosomes without a known centromere, arms are divided at the
        largest gap between bins.

    Returns
    -------
    CopyNumArray or tuple
        Segmented copy number data (.cns format). If save_dataframe=True,
        returns (segments, R dataframe string). With the 'hmm' and 'hmm-tumor'
        methods, ``segments.meta["purity_results"]`` holds the purity and
        ploidy grid search as a DataFrame with the columns purity, ploidy and
        score, best first.

    Raises
    ------
    ValueError
        If method is not one of the supported segmentation methods, or if an
        HMM method is given a smoothing window width that is below 2 bins or
        not finite.
    KeyError
        If centromere_genome is not a registered genome build.
    """
    if method not in SEGMENT_METHODS:
        raise ValueError(
            "'method' must be one of: "
            + ", ".join(SEGMENT_METHODS)
            + "; got: "
            + repr(method)
        )
    if method in _HMM_METHODS and threshold is not None and not 2 <= threshold < np.inf:
        # The window width is truncated to an integer before smoothing, so a
        # significance level such as 1e-6 would arrive there as 0. The chained
        # comparison refuses NaN and infinity as well.
        raise ValueError(
            f"For method {method!r}, 'threshold' is the width in bins of the "
            "log2 smoothing window and must be a finite number of at least 2; "
            f"got {threshold!r}. A significance level applies only to: "
            + ", ".join(DEFAULT_SIGNIFICANCE_THRESHOLDS)
        )

    if centromere_genome is not None:
        build = get_genome_build(centromere_genome)
        # Every later split into arms reads the build from the metadata. Wrap the
        # table again to leave the metadata of the caller's array unchanged.
        cnarr = cnarr.as_dataframe(cnarr.data)
        cnarr.meta["centromere_genome"] = build.name
        if len(cnarr) and not any(
            build.centromere(str(chrom)) for chrom in cnarr.chromosome.unique()
        ):
            logging.warning(
                "No chromosome in the input has a known centromere in %s; "
                "dividing chromosomes at their largest gap instead",
                centromere_genome,
            )

    # Handle empty input (e.g., CNR file with only header row)
    if not len(cnarr):
        if save_dataframe:
            return cnarr, ""
        return cnarr

    if cnarr.sample_id is None:
        logging.warning(
            "Input has no sample_id set; the segmented output will be "
            "unlabeled (CLI usage derives sample_id from the input filename)."
        )
    if not skip_low:
        _warn_low_coverage(cnarr)

    if variants is not None and len(variants):
        # Process variants in genomic order. by_ranges/baf_by_ranges slice via
        # binary search and the HMM expects an ordered observation sequence, so
        # an unsorted input VCF -- which nothing upstream sorts -- is refused
        # outright by skgenome.intersect, and before that check existed it
        # mis-assigned variants to segments (silently wrong BAF) and crashed
        # downstream in variants_in_segment with "Improper post-processing of
        # segment" (#893). Copy first so we don't mutate the caller's array.
        variants = variants.copy()
        variants.sort()

    if threshold is None:
        threshold = DEFAULT_SIGNIFICANCE_THRESHOLDS.get(method)
    msg = "Segmenting with method " + repr(method)
    if threshold is not None:
        if method in _HMM_METHODS:
            msg += f", smoothing window size {int(threshold)},"
        elif method in DEFAULT_SIGNIFICANCE_THRESHOLDS:
            msg += f", significance threshold {threshold},"
        else:
            logging.warning(
                "Method %r ignores the given threshold %s", method, threshold
            )
    msg += f" in {processes} processes"
    logging.info(msg)

    # HMM methods fit a single model across all bins (whole-genome Viterbi
    # decode and parameter estimation), so they run on the full array rather
    # than per chromosome arm in parallel.
    if method in _HMM_METHODS:
        cna = _do_segmentation(
            cnarr,
            method,
            diploid_parx_genome,
            threshold,
            variants,
            skip_low,
            skip_outliers,
            min_weight,
            save_dataframe,
            rscript_path,
            smooth_cbs,
        )
        if save_dataframe:
            cna, rstr = cna  # type: ignore[misc]
            rstr = _to_str(rstr)

    else:
        with parallel.pick_pool(processes) as pool:
            rets = list(
                pool.map(
                    _ds,
                    (
                        (
                            ca,
                            method,
                            diploid_parx_genome,
                            threshold,
                            variants,
                            skip_low,
                            skip_outliers,
                            min_weight,
                            save_dataframe,
                            rscript_path,
                            smooth_cbs,
                        )
                        for _, ca in cnarr.by_arm()
                    ),
                )
            )
        if save_dataframe:
            # rets is a list of (CNA, R dataframe string) -- unpack
            rets, r_dframe_strings = zip(*rets, strict=True)  # type: ignore[assignment]
            # Strip the header line from all but the first dataframe, then combine
            r_dframe_iter = map(_to_str, r_dframe_strings)
            rstr = [next(r_dframe_iter)]  # type: ignore[arg-type]
            rstr.extend(r[r.index("\n") + 1 :] for r in r_dframe_iter)
            rstr = "".join(rstr)
        cna = cnarr.concat(rets)  # type: ignore[arg-type]

    cna.sort_columns()  # type: ignore[union-attr]
    if save_dataframe:
        return cna, rstr  # type: ignore[return-value]
    return cna


def _to_str(s, enc=locale.getpreferredencoding()):  # noqa: B008
    # Evaluate encoding once at function definition for performance
    if isinstance(s, bytes):
        return s.decode(enc)
    return s


def _warn_low_coverage(cnarr: CNA) -> None:
    """Warn when zero-coverage placeholder bins will distort segmentation.

    Without ``skip_low``, bins with no reads are segmented as though their
    placeholder log2 values (near ``params.NULL_LOG2_COVERAGE``) were
    measurements. Only autosomal bins are counted, because a female sample's
    chrY is legitimately at the floor; an input with no recognizable autosomes
    is not assessed. Called once per sample, before the per-arm split, so the
    warning is not repeated for each arm.
    """
    log2 = cnarr["log2"].to_numpy()
    # Non-finite bins are dropped before segmentation whether or not skip_low
    # is set, so they do not distort it.
    is_counted = cnarr.autosome_filter().to_numpy() & np.isfinite(log2)
    is_low = cnarr.low_coverage_mask().to_numpy() & is_counted
    n_low = int(is_low.sum())
    n_counted = int(is_counted.sum())
    # ``not n_low`` also covers n_counted == 0
    if not n_low or n_low < LOW_COVERAGE_WARN_FRACTION * n_counted:
        return
    msg = (
        f"WARNING: {n_low} of {n_counted} autosomal bins "
        f"({n_low / n_counted:.1%}) have no or near-zero coverage, so their "
        "placeholder log2 values will be segmented as measurements."
    )
    if n_low < n_counted:
        is_ok = is_counted & ~is_low
        shift = n_low / n_counted * (log2[is_ok].mean() - log2[is_low].mean())
        if round(shift, 2) > 0:
            msg += (
                f" This lowers segment means by about {shift:.2f} log2 units "
                "on average, which can report copy-neutral regions as losses."
            )
    msg += (
        " Recomputing coverage with larger bins (see the 'autobin' command) "
        "leaves fewer bins without reads. The --drop-low-coverage option "
        "excludes these bins, but also removes genuine homozygous deletions "
        "in germline and high-purity tumor samples."
    )
    logging.warning(msg)


def _ds(
    args: tuple[
        CNA,
        str,
        str | None,
        float | None,
        VariantArray | None,
        bool,
        int,
        int,
        bool,
        str,
        bool,
    ],
) -> CNA | tuple[CNA, str]:
    """Wrapper for parallel map"""
    return _do_segmentation(*args)


def _do_segmentation(
    cnarr: CNA,
    method: str,
    diploid_parx_genome: str | None,
    threshold: float | None,
    variants: VariantArray | None = None,
    skip_low: bool = False,
    skip_outliers: int = 10,
    min_weight: int = 0,
    save_dataframe: bool = False,
    rscript_path: str = "Rscript",
    smooth_cbs: bool = False,
) -> CNA | tuple[CNA, str]:
    """Infer copy number segments from the given coverage table."""
    if not len(cnarr):
        return cnarr

    filtered_cn = cnarr.copy()
    # Drop bins with non-finite log2 (NaN or +/-inf) before any analysis
    # (#881, #508). They carry no signal and cannot be segmented, but a
    # bare comparison treats NaN as False, so without this they survive the
    # gates below and reach either the Savitzky-Golay outlier filter (scipy's
    # lstsq rejects non-finite input with "array must not contain infs or
    # NaNs") or DNAcopy's CBS -- both of which then crash. ``.isna()`` only
    # catches NaN; broadening to ``~np.isfinite`` covers the flat-reference
    # WGS path of #508 where degenerate reference subtraction can yield
    # +/-inf. read_tab drops them on the file path; do it here too for the
    # in-memory/API path (e.g. batch).
    log2_bad = ~np.isfinite(filtered_cn["log2"])
    n_log2_bad = int(log2_bad.sum())
    if n_log2_bad:
        filtered_cn = filtered_cn[~log2_bad]
        logging.info("Dropped %d bins with non-finite log2 values", n_log2_bad)
    # Filter out bins with no or near-zero sequencing coverage
    if skip_low:
        filtered_cn = filtered_cn.drop_low_coverage(verbose=False)
    # Filter by distance from rolling quantiles
    if skip_outliers:
        filtered_cn = drop_outliers(filtered_cn, 50, skip_outliers)
    # Filter by bin weights. Bins without them are weighted equally from here on.
    if "weight" in filtered_cn:
        if min_weight:
            weight_too_low = (filtered_cn["weight"] < min_weight).fillna(True)
        else:
            weight_too_low = (filtered_cn["weight"] == 0).fillna(True)
        n_weight_too_low = weight_too_low.sum() if len(weight_too_low) else 0
        if n_weight_too_low:
            filtered_cn = filtered_cn[~weight_too_low]
            if min_weight:
                logging.debug(
                    "Dropped %d bins with weight below %s", n_weight_too_low, min_weight
                )
            else:
                logging.debug("Dropped %d bins with zero weight", n_weight_too_low)

    if len(filtered_cn) != len(cnarr):
        msg = f"Dropped {len(cnarr) - len(filtered_cn)} / {len(cnarr)} bins"
        if cnarr["chromosome"].iat[0] == cnarr["chromosome"].iat[-1]:
            msg += " on chromosome " + str(cnarr["chromosome"].iat[0])
        logging.info(msg)
    if not len(filtered_cn):
        return filtered_cn

    seg_out = ""
    match method:
        case "haar":
            # With variants, segment jointly on depth+BAF (breakpoint union) to
            # catch copy-neutral LOH; without, depth-only (byte-identical).
            segarr = haar.segment_haar(filtered_cn, threshold, variants)  # type: ignore[arg-type]
        case "none":
            segarr = none.segment_none(filtered_cn)
        case "cbs":
            # Run the R script (DNAcopy CBS) to calculate copy number segments
            rscript = cbs.CBS_RSCRIPT

            filtered_cn["start"] += 1  # Convert to 1-indexed coordinates for R
            with tempfile.NamedTemporaryFile(suffix=".cnr", mode="w+t") as tmp:
                # TODO tabio.write(filtered_cn, tmp, 'seg')
                filtered_cn.data.to_csv(
                    tmp, index=False, sep="\t", float_format="%.6g", mode="w+t"
                )
                tmp.flush()
                with core.temp_write_text(rscript, mode="w+t") as script_fname:
                    # Pass run parameters as positional command-line arguments
                    # (read via commandArgs in the R script) instead of
                    # interpolating them into the script source, so a sample ID
                    # or tempfile path containing quotes or backslashes can't
                    # produce invalid R. call_quiet runs Rscript without a shell,
                    # so the values need no escaping.
                    seg_out = core.call_quiet(
                        rscript_path,
                        "--no-restore",
                        "--no-environ",
                        script_fname,
                        tmp.name,
                        str(cnarr.sample_id),
                        str(threshold),
                        "TRUE" if smooth_cbs else "FALSE",
                    )
            # Convert R dataframe contents (SEG) to a proper CopyNumArray
            # NB: Automatically shifts 'start' back from 1- to 0-indexed
            segarr = tabio.read(StringIO(seg_out.decode()), "seg", into=CNA)  # type: ignore[arg-type,assignment]
        case "hmm" | "hmm-tumor" | "hmm-germline":
            segarr = hmm.segment_hmm(
                filtered_cn,
                method,
                diploid_parx_genome,
                int(threshold) if threshold is not None else None,
                variants,
            )
        case _:
            raise ValueError(f"Unknown method {method!r}")

    # The segments take the bins' sample ID and file name, which the CBS table
    # read from R lacks, and keep any result the method attached, such as the
    # HMM's purity/ploidy grid search.
    segarr.meta = segarr.meta | cnarr.meta
    if not len(segarr):
        # No segments produced -- e.g. every bin in this arm was unsegmentable
        # in R (missing chromosome or non-finite start), so DNAcopy emitted an
        # empty SEG table. Return the empty array rather than crashing in
        # variant re-segmentation or transfer_fields, which both assume at
        # least one segment (#868).
        if save_dataframe:
            return segarr, seg_out
        return segarr
    if variants is not None and method not in _HMM_METHODS:
        # ('hmm*' models BAF jointly in segment_hmm, so it's excluded here.)
        if method != "haar":
            # CBS and 'none': re-segment the variant allele
            # freqs within each segment using a 2-state Viterbi HMM on mirrored
            # BAF (per commit 692d5a5).
            # TODO train on all segments together
            logging.info("Re-segmenting on variant allele frequency")
            newsegs = [
                hmm.variants_in_segment(subvarr, segment)
                for segment, subvarr in variants.by_ranges(segarr)
            ]
            # ignore_index: each variants_in_segment result is indexed from 0,
            # so concatenating them yields duplicate labels. The baf assignment
            # below aligns by label and would broadcast the first segment's BAF
            # to every row sharing a label -- a segmentation result must carry a
            # unique index (#1125).
            segarr = segarr.as_dataframe(pd.concat(newsegs, ignore_index=True))
        # else: 'haar' already incorporated BAF via its depth+BAF breakpoint
        # union, so no re-segmentation -- just attach the per-segment BAF below.
        segarr["baf"] = variants.baf_by_ranges(segarr)

    segarr = transfer_fields(segarr, cnarr)
    if save_dataframe:
        return segarr, seg_out
    return segarr


def drop_outliers(cnarr: CNA, width: int, factor: int) -> CNA:
    """Drop outlier bins with log2 ratios too far from the trend line.

    Outliers are the log2 values whose absolute deviation from the rolling average
    exceeds `factor` times the 95th percentile of such deviations within a window of
    given `width`. The 95th percentile is about 1.96 standard deviations if they are
    Gaussian, so this is similar to calling outliers `factor` * 1.96 standard
    deviations from the rolling mean. For a window size of 50, the breakdown
    point is 2.5 outliers within a window, which is plenty robust for our needs.
    """
    if not len(cnarr):
        return cnarr
    outlier_mask = np.concatenate(
        [
            smoothing.rolling_outlier_quantile(subarr["log2"], width, 0.95, factor)
            for _chrom, subarr in cnarr.by_chromosome()
        ]
    )
    n_outliers = outlier_mask.sum()
    if n_outliers:
        logging.info(
            "Dropped %d outlier bins:\n%s%s",
            n_outliers,
            cnarr[outlier_mask].data.head(20),
            "\n..." if n_outliers > 20 else "",
        )
    return cnarr[~outlier_mask]


def transfer_fields(
    segments: CNA, cnarr: CNA, ignore: tuple[str, ...] = params.IGNORE_GENE_NAMES
) -> CNA:
    """Map gene names, weights, depths from `cnarr` bins to `segarr` segments.

    Segment gene name is the comma-separated list of bin gene names. Segment
    weight is the sum of bin weights, and depth is the (weighted) mean of bin
    depths. Bins with NaN weights are excluded from the sums and averages. A
    segment overlapping no bins takes the placeholder gene "-" and a weight and
    depth of 0; that happens on the CBS/"none" variant re-segmentation path,
    where `variants_in_segment` places a breakpoint midway between two SNVs and
    that midpoint can fall inside a bin-free gap.

    Also post-processes the segmentation: within `cnarr`, each chromosome's
    first and last segment is stretched to span that chromosome's bins, keeping
    log2 as-is. (`cnarr` is one chromosome arm on the per-arm CBS/haar/none
    path, and the whole genome on the HMM path.) A chromosome whose bins were
    all dropped upstream yields no segment at all -- fabricating a null segment
    would report it as neutral, log2=0.

    """

    if not len(cnarr):
        # This Should Never Happen (TM)
        # raise RuntimeError("No bins for:\n" + str(segments.data))
        logging.warning("No bins for:\n%s", segments.data)
        return segments

    # Locate the boundary segments per chromosome, not once for the whole
    # table: the HMM methods segment the whole genome in a single call (only
    # CBS/haar/none run per chromosome arm), so a single global stretch would
    # extend just the genome's very first and last segments.
    # Address by POSITION, not index label: haar concatenates per-arm segment
    # tables whose labels can repeat, and `.loc[label]` would broadcast the
    # write to every row sharing that label, collapsing distinct segments to
    # the full-arm span (#1125).
    start_col = segments.data.columns.get_loc("start")
    end_col = segments.data.columns.get_loc("end")
    seg_chroms = segments.chromosome.to_numpy()
    matched = np.zeros(len(seg_chroms), dtype=bool)
    for chrom, bin_rows in cnarr.by_chromosome():
        seg_pos = np.flatnonzero(seg_chroms == chrom)
        if not len(seg_pos):
            # The bin filters in _do_segmentation (non-finite log2, low
            # coverage, outliers, zero weight) dropped every bin of this
            # chromosome, so it has no segments to stretch.
            continue
        matched[seg_pos] = True
        segments.data.iloc[seg_pos[0], start_col] = bin_rows.start.iat[0]
        segments.data.iloc[seg_pos[-1], end_col] = bin_rows.end.iat[-1]
    if not matched.all():
        # The bins are the source of these segments, so a segment on an unknown
        # chromosome means the name was mangled in transit -- e.g. DNAcopy
        # renders a zero-padded contig '01' as '1'. Fail loudly: the segment
        # would otherwise silently take the empty aggregate -- gene '-' and
        # weight/depth 0 -- since the aggregation matches on chromosome name too.
        raise ValueError(
            "Segments on chromosomes absent from the input bins: "
            + ", ".join(sorted(set(seg_chroms[~matched])))
        )

    # Aggregate segment depths, weights, gene names
    # ENH refactor so that np/CNA.data access is encapsulated in skgenome
    ignore += params.ANTITARGET_ALIASES
    # reset_index so the index labels `iter_slices` yields are also positions
    # into the numpy arrays extracted below, which the loop indexes directly.
    cdata = cnarr.data.reset_index(drop=True)
    if "depth" not in cdata.columns:
        cdata["depth"] = np.exp2(cnarr["log2"].to_numpy())
    bin_genes = cdata["gene"].to_numpy()
    bin_depths = cdata["depth"].to_numpy()
    bin_weights = (
        cdata["weight"].to_numpy()
        if "weight" in cdata.columns
        # No weight column means equal weighting, so the sum below is the bin
        # count and the weighted mean is the plain mean.
        else np.ones(len(cdata))
    )
    seg_genes: list[str] = []
    seg_weights: list[float] = []
    seg_depths: list[float] = []

    # keep_empty=True is what makes `iter_slices` yield one index array per
    # segment row (the order is always the segments' row order): a segment
    # spanning no bins must still take a slot, or every later row would take
    # its successor's bins. A dropped slot then fails loudly on the `assign`
    # below, which rejects a length mismatch; the ordering half of the
    # correspondence is `iter_slices`' responsibility.
    for bin_idx in iter_slices(cdata, segments.data, "outer", keep_empty=True):
        wt = bin_weights[bin_idx]
        # Use nansum so NaN weights don't propagate into .cns output
        seg_wt = float(np.nansum(wt))
        if seg_wt > 0:
            valid = ~np.isnan(wt)
            seg_dp = np.average(bin_depths[bin_idx][valid], weights=wt[valid])
        else:
            # No overlapping bins, or every one weightless: no depth evidence
            seg_dp = 0.0
        seg_genes.append(join_strings(bin_genes[bin_idx], ignore=ignore))
        seg_weights.append(seg_wt)
        seg_depths.append(float(seg_dp))

    segments.data = segments.data.assign(
        gene=seg_genes, weight=seg_weights, depth=seg_depths
    )
    return segments
