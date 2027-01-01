"""Call copy number variants from segmented log2 ratios."""

from __future__ import annotations

import logging
from typing import TYPE_CHECKING, Any

import numpy as np

from . import segfilters

if TYPE_CHECKING:
    from numpy import ndarray
    from pandas.core.frame import DataFrame
    from pandas.core.series import Series

    from cnvlib.cnary import CopyNumArray
    from cnvlib.vary import VariantArray

# Filters/merges applied before copy number calling (operate on log2 values)
PRE_CN_FILTERS = ("ci", "sem")
PRE_CN_MERGES = ("bic",)
# Filters/merges applied after copy number calling (require 'cn' column)
POST_CN_FILTERS = ("cn", "ampdel")
POST_CN_MERGES = ("cn",)

# Default log2 cutoffs of the 'threshold' method, for diploid genomes
DIPLOID_THRESHOLDS = (-1.1, -0.25, 0.2, 0.7)

# Tolerance for detecting BAF values genuinely outside [0, 1] vs. float-arithmetic
# noise at the boundary. Real out-of-range values from a wrong purity estimate
# are orders of magnitude larger than this.
_BAF_RANGE_TOL = 1e-9


def do_call(
    cnarr: CopyNumArray,
    variants: VariantArray | None = None,
    method: str = "threshold",
    ploidy: float = 2,
    purity: float | None = None,
    is_haploid_x_reference: bool = False,
    is_sample_female: bool = False,
    diploid_parx_genome: str | None = None,
    filters: list[str] | None = None,
    merges: list[str] | None = None,
    thresholds: tuple[float, ...] | ndarray | None = None,
    tumor_ploidy: float | None = None,
) -> CopyNumArray:
    """Assign absolute integer copy number to each segment.

    This is the main API function for calling absolute copy numbers from
    segmented log2 ratios. It supports multiple calling methods and can
    optionally incorporate variant allele frequencies and tumor purity
    information.

    Parameters
    ----------
    cnarr : CopyNumArray
        Segmented copy number data (.cns file), typically from the segment
        command. Should contain 'log2' column with copy ratio values.
    variants : VariantArray, optional
        Variant allele frequency data from VCF, used to call allele-specific
        copy numbers. If provided, 'baf' (median B-allele frequency) and
        'nbaf' (count of heterozygous SNPs supporting the BAF) are added to
        each segment, and 'cn1'/'cn2' (major/minor allele copy numbers) are
        calculated. These are missing (NaN), and 'nbaf' is 0, for segments
        without heterozygous SNPs of known allele frequency, also if the whole
        array has none. Both allele copy numbers of a segment with zero copies
        are 0, however, and if rescaled for purity, its 'baf' is missing.
    method : str, optional
        Calling method to use. Options:
        - 'threshold': Apply log2 ratio thresholds (default)
        - 'clonal': Assume pure/clonal sample, infer from ploidy
        - 'none': Skip copy number calling, only apply filters
        Default: 'threshold'
    ploidy : float, optional
        Ploidy of the normal cells: the neutral copy number of the autosomes,
        which log2 ratios are relative to unless `tumor_ploidy` is given.
        Usually 2 for diploid.
        Default: 2
    purity : float, optional
        Estimated tumor purity (0.0 to 1.0). If provided and < 1.0, log2
        ratios and B-allele frequencies will be rescaled to account for
        normal cell contamination.
        Default: None (assume pure sample)
    is_haploid_x_reference : bool, optional
        Whether the reference sample is male (haploid X chromosome).
        Affects X chromosome copy number interpretation.
        Default: False
    is_sample_female : bool, optional
        Whether the test sample is female. Used by the 'threshold' method if the
        reference has a diploid X chromosome, by purity rescaling, and by the 'ci',
        'sem' and 'cn' filters.
        Default: False
    diploid_parx_genome : str, optional
        Reference genome name for pseudo-autosomal region handling
        (e.g., 'grch37', 'grch38'). Gives these regions the copy number of the
        autosomes on chromosome X, also in male samples, and 0 on chromosome Y.
        Default: None
    filters : list of str, optional
        Segment filters to apply. Options: 'ci' (confidence interval),
        'sem' (standard error), 'cn' (merge copy-neutral segments),
        'ampdel' (keep only amplifications/deletions).
        With 'ci' and 'sem', a segment whose interval includes the log2 ratio
        expected of its chromosome without a copy number change is assigned the
        neutral copy number. Its log2 ratio is not changed. Adjacent segments that
        are neutral by the same filter are merged, unless their neutral log2 ratios
        or copy numbers differ, or their allele frequencies would give them
        different allele-specific copy numbers. A segment that `method` (or
        'threshold', if it is 'none') calls as 0 copies is neither merged nor
        assigned the neutral copy number.
        Default: None
    merges : list of str, optional
        Merge strategies for over-segmented segments. Options:
        'bic' (Bayesian Information Criterion, pre-CN),
        'cn' (merge adjacent same-CN segments, post-CN).
        With 'bic', a segment that `method` (or 'threshold', if it is 'none') calls
        as 0 copies is merged only with others like it.
        Default: None
    thresholds : tuple of floats or ndarray, optional
        Log2 ratio thresholds for calling copy numbers when method='threshold'.
        With method='none', they only determine which segments the 'ci' and 'sem'
        filters and the 'bic' merge treat as 0 copies.
        Values up to the first threshold are assigned 0 copies, up to the second
        1 copy, and so on, at any ploidy.
        Default: None. If the ploidy (`tumor_ploidy`, if given) is 1.9 to 2.1, this
        is the same as (-1.1, -0.25, 0.2, 0.7), for copy numbers [0, 1, 2, 3, 4+].
        At any other ploidy, each segment is assigned the nearest integer copy
        number. On chromosome X in a male sample with a diploid X reference, the
        thresholds are compared with the log2 ratio plus 1.
    tumor_ploidy : float, optional
        Copy number of the tumor cells' autosomes at log2 = 0, if it was
        estimated together with `purity`, as by `do_purity`. The normal cells
        still have the copy number given by `ploidy`.
        Default: None (same as `ploidy`)

    Returns
    -------
    CopyNumArray
        Copy of input array with added 'cn' column (absolute copy number).
        If variants provided, also includes:
        - 'baf': Median B-allele frequency per segment
        - 'nbaf': Count of heterozygous SNPs supporting the BAF per segment
        - 'cn1': Major allele copy number (>= cn2)
        - 'cn2': Minor allele copy number (<= cn1)

    Raises
    ------
    ValueError
        If method is not one of 'threshold', 'clonal', or 'none'.

    See Also
    --------
    absolute_clonal : Calculate absolute copy numbers, given the purity
    absolute_pure : Calculate absolute copy numbers for pure samples
    absolute_threshold : Apply log2 thresholds to call copy numbers
    rescale_baf : Rescale B-allele frequencies for tumor purity

    Examples
    --------
    Basic threshold calling:
    >>> calls = do_call(segments, method='threshold')

    With tumor purity and variants:
    >>> calls = do_call(segments, variants=vcf, purity=0.7, ploidy=2)

    With custom thresholds:
    >>> calls = do_call(segments, thresholds=(-1.5, -0.3, 0.3, 1.0))
    """
    if method not in ("threshold", "clonal", "none"):
        raise ValueError("Argument `method` must be one of: clonal, threshold, none")

    if method == "none":
        post_cn_requested: list[str] = []
        if filters:
            post_cn_requested.extend(f for f in filters if f in POST_CN_FILTERS)
        if merges:
            post_cn_requested.extend(m for m in merges if m in POST_CN_MERGES)
        if post_cn_requested:
            raise ValueError(
                f"Post-CN operations {post_cn_requested} require copy number "
                "calling; cannot be used with method='none'"
            )

    if tumor_ploidy is None:
        tumor_ploidy = ploidy
    if thresholds is None and 1.9 <= tumor_ploidy <= 2.1:
        thresholds = DIPLOID_THRESHOLDS

    def is_deep_deletion(segarr: CopyNumArray) -> ndarray:
        """Segments called as 0 copies, which averaging with others would hide."""
        absolutes, _ = _call_absolutes(
            segarr.copy(),
            "threshold" if method == "none" else method,
            ploidy,
            purity,
            is_haploid_x_reference,
            diploid_parx_genome,
            is_sample_female,
            thresholds,
            tumor_ploidy,
        )
        mask: ndarray = np.asarray(round_half_down(absolutes)) == 0
        return mask

    outarr = cnarr.copy()
    # Apply pre-CN filters that use segmetrics but not cn fields
    interval_filters = [filt for filt in PRE_CN_FILTERS if filters and filt in filters]
    for filt in interval_filters:
        logging.info("Applying filter '%s'", filt)
        neutral_copies = _expected_copies(
            outarr, tumor_ploidy, diploid_parx_genome, is_sample_female
        )
        neutral_log2 = _neutral_log2(
            outarr, is_haploid_x_reference, diploid_parx_genome, is_sample_female
        )
        # A deep deletion is not compared with a neutral value, and so not merged
        neutral_log2[is_deep_deletion(outarr)] = np.nan
        outarr = getattr(segfilters, filt)(
            outarr,
            neutral_log2=neutral_log2,
            neutral_copies=neutral_copies.to_numpy(),
            major_copies=_neutral_major_copies(
                outarr,
                neutral_copies,
                variants,
                purity,
                ploidy,
                diploid_parx_genome,
                is_sample_female,
            ),
        )

    if merges:
        # Apply pre-CN merges (operate on log2 values)
        for merge in PRE_CN_MERGES:
            if merge in merges:
                logging.info("Applying merge '%s'", merge)
                levels = is_deep_deletion(outarr).astype(int)
                if diploid_parx_genome is not None:
                    # The log2 cutoff for 0 copies can differ in these regions from
                    # that on the rest of the chromosome
                    levels[outarr.parx_filter(diploid_parx_genome)] *= 2
                    levels[outarr.pary_filter(diploid_parx_genome)] *= 2
                outarr = getattr(segfilters, merge)(outarr, levels)

    # The intervals correspond to log2 before it is rescaled for purity
    is_neutral = np.zeros(len(outarr), dtype=bool)
    for filt in interval_filters:
        is_neutral |= segfilters.overlaps_neutral(
            outarr,
            filt,
            _neutral_log2(
                outarr, is_haploid_x_reference, diploid_parx_genome, is_sample_female
            ),
        )

    if variants is not None:
        outarr["baf"] = variants.baf_by_ranges(outarr)
        # Persist the het-SNP count per segment alongside the median BAF.
        # `export vcf` surfaces this as the BAFN INFO field so downstream
        # consumers can weight LOH evidence by sample support. Like the median,
        # it leaves out SNPs without a known allele frequency.
        if "alt_freq" in variants:
            hets = variants.heterozygous()
            hets = hets.add_columns(_known=hets["alt_freq"].notna().astype(int))
            outarr["nbaf"] = hets.into_ranges(outarr, "_known", 0, np.sum)
        else:
            outarr["nbaf"] = 0

    if purity and purity < 1.0:
        if method == "clonal":
            logging.info(
                "Calling copy number with clonal ploidy %g, rescaled for purity %g",
                tumor_ploidy,
                purity,
            )
        else:
            logging.info(
                "Rescaling sample with purity %g, ploidy %g", purity, tumor_ploidy
            )
    elif method == "clonal":
        logging.info("Calling copy number with clonal ploidy %g", tumor_ploidy)
    if method == "threshold":
        if thresholds is None:
            logging.info(
                "Calling copy number by rounding to integers at ploidy %g; "
                "the default thresholds are for diploid genomes",
                tumor_ploidy,
            )
        else:
            tokens = ["%g => %d" % (thr, i) for i, thr in enumerate(thresholds)]
            logging.info("Calling copy number with thresholds: %s", ", ".join(tokens))
    absolutes, tumor_copies = _call_absolutes(
        outarr,
        method,
        ploidy,
        purity,
        is_haploid_x_reference,
        diploid_parx_genome,
        is_sample_female,
        thresholds,
        tumor_ploidy,
    )

    if method != "none" and is_neutral.any():
        neutral_copies = _expected_copies(
            outarr, tumor_ploidy, diploid_parx_genome, is_sample_female
        )
        neutral_cn = round_half_down(neutral_copies).to_numpy()
        called_cn = np.asarray(round_half_down(absolutes))
        # As in merging, a deep deletion is not neutral, however wide its interval
        is_neutral &= called_cn > 0
        logging.info(
            "Calling %d segment(s) as copy-neutral by interval, not by log2 ratio",
            (is_neutral & (called_cn != neutral_cn)).sum(),
        )
        absolutes = np.where(is_neutral, neutral_cn, absolutes)
        if tumor_copies is not None:
            tumor_copies = tumor_copies.where(~is_neutral, neutral_copies)

    if purity and tumor_copies is not None and variants is not None:
        # Rescale b-allele frequencies for purity
        outarr["baf"] = rescale_baf(
            purity,
            outarr["baf"],
            tumor_copies=tumor_copies,
            normal_copies=_expected_copies(
                outarr, ploidy, diploid_parx_genome, is_sample_female
            ),
        )

    if method != "none":
        outarr["cn"] = round_half_down(absolutes).astype("int")
        if "baf" in outarr:
            # Calculate major and minor allelic copy numbers (s.t. cn1 >= cn2)
            outarr["cn1"] = _major_copies(absolutes, outarr["baf"])
            outarr["cn2"] = outarr["cn"] - outarr["cn1"]
            is_null = outarr["baf"].isna() & (outarr["cn"] > 0)
            outarr[is_null, "cn1"] = np.nan
            outarr[is_null, "cn2"] = np.nan

    if filters:
        # Apply post-CN filters
        for filt in POST_CN_FILTERS:
            if filt not in filters:
                continue
            if not outarr.data.index.is_unique:
                logging.warning("Resetting index")
                outarr.data = outarr.data.reset_index(drop=True)
            if filt == "cn":
                # Merge only adjacent copy-neutral segments
                logging.info("Applying filter 'cn' (neutral only)")
                expected_cn = absolute_expect(
                    outarr, tumor_ploidy, diploid_parx_genome, is_sample_female
                )
                outarr = segfilters.cn_neutral(outarr, expected_cn)
            else:
                logging.info("Applying filter '%s'", filt)
                outarr = getattr(segfilters, filt)(outarr)

    if merges:
        # Apply post-CN merges
        for merge in POST_CN_MERGES:
            if merge not in merges:
                continue
            if not outarr.data.index.is_unique:
                logging.warning("Resetting index")
                outarr.data = outarr.data.reset_index(drop=True)
            logging.info("Applying merge '%s' (all same-CN)", merge)
            outarr = segfilters.cn(outarr)

    outarr.sort_columns()
    return outarr


def _call_absolutes(
    segarr: CopyNumArray,
    method: str,
    ploidy: float,
    purity: float | None,
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
    is_sample_female: bool,
    thresholds: tuple[float, ...] | ndarray | None,
    tumor_ploidy: float,
) -> tuple[Any, Series | None]:
    """Copy number of each segment by the given method, without regard to intervals.

    If `purity` is below 1, "log2" is rescaled in place, and the second value is the
    tumor cells' copy number that it corresponds to, not rounded; otherwise it is
    None. With the method 'none', only this rescaling is done. If `thresholds` is
    None, the 'threshold' method rounds to the nearest integer.
    """
    tumor_copies = None
    if purity and purity < 1.0:
        tumor_copies = absolute_clonal(
            segarr,
            ploidy,
            purity,
            is_haploid_x_reference,
            diploid_parx_genome,
            is_sample_female,
            tumor_ploidy,
        )
        segarr["log2"] = log2_ratios(
            segarr,
            tumor_copies,
            tumor_ploidy,
            is_haploid_x_reference,
            diploid_parx_genome,
        )
    absolutes: Any = tumor_copies
    if method == "threshold":
        if thresholds is None:
            # The allele copy numbers split this integer, as with thresholds
            absolutes = round_half_down(
                absolute_pure(
                    segarr, tumor_ploidy, is_haploid_x_reference, diploid_parx_genome
                )
            )
        else:
            absolutes = absolute_threshold(
                segarr,
                tumor_ploidy,
                thresholds,
                is_haploid_x_reference,
                diploid_parx_genome,
                is_sample_female,
            )
    elif method == "clonal" and tumor_copies is None:
        absolutes = absolute_pure(
            segarr, tumor_ploidy, is_haploid_x_reference, diploid_parx_genome
        )
    return absolutes, tumor_copies


def _neutral_log2(
    cnarr: CopyNumArray,
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
    is_sample_female: bool,
) -> ndarray:
    """Log2 ratio expected of each segment if its copy number is neutral.

    This is 0 on the autosomes. On X it can be 1 or -1, if the sample's sex and the
    reference differ. It does not depend on the ploidy or purity. Where no copies are
    expected, the value is not finite.
    """
    df = get_as_dframe_and_set_reference_and_expect_copies(
        cnarr, 2, is_haploid_x_reference, diploid_parx_genome, is_sample_female
    )
    with np.errstate(divide="ignore"):
        ratios: ndarray = np.log2((df["expect"] / df["reference"]).to_numpy())
    return ratios


def _neutral_major_copies(
    cnarr: CopyNumArray,
    neutral_copies: Series,
    variants: VariantArray | None,
    purity: float | None,
    ploidy: float,
    diploid_parx_genome: str | None,
    is_sample_female: bool,
) -> ndarray | None:
    """Major allele copy number of each segment if its total is copy-neutral.

    At 2 copies, this is 2 if one allele is lost, and otherwise 1. It is NaN for
    segments without an allele frequency. The result is None if `variants` have no
    allele frequencies or, without `variants`, if there is no "baf" column.
    """
    has_baf = "baf" in cnarr if variants is None else "alt_freq" in variants
    if not has_baf:
        return None
    if variants is None:
        # From an earlier call, and already rescaled
        baf = cnarr["baf"]
    else:
        baf = variants.baf_by_ranges(cnarr)
        if purity and purity < 1.0:
            baf = _unmix_baf(
                purity,
                baf,
                0.5,
                neutral_copies,
                _expected_copies(cnarr, ploidy, diploid_parx_genome, is_sample_female),
            )
    major: ndarray = np.where(
        baf.isna(), np.nan, _major_copies(round_half_down(neutral_copies), baf)
    )
    return major


def _major_copies(absolutes: Series | ndarray, baf: Series) -> ndarray:
    """Split total copy numbers by allele frequency; get the larger, rounded part.

    A missing allele frequency is treated as the loss of one allele.
    """
    copies = np.asarray(absolutes)
    total = round_half_down(copies)
    upper_baf = ((baf - 0.5).abs() + 0.5).fillna(1.0).to_numpy()
    major: ndarray = (
        (copies * upper_baf).round().clip((total + 1) // 2, total).astype("int")
    )
    return major


def log2_ratios(
    cnarr: CopyNumArray,
    absolutes: Series,
    ploidy: float,
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
    min_abs_val: float = 1e-3,
) -> Series:
    """Convert absolute copy numbers to log2 ratios.

    Account for reference sex & ploidy of sex chromosomes.
    """
    # Avoid a logarithm domain error
    ratios = np.log2(np.maximum(absolutes / ploidy, min_abs_val))
    # Adjust sex chromosomes to be relative to the reference
    if is_haploid_x_reference:
        ratios[(cnarr.chr_x_filter(diploid_parx_genome)).to_numpy()] += 1.0
    ratios[(cnarr.chr_y_filter(diploid_parx_genome)).to_numpy()] += 1.0
    return ratios


def absolute_threshold(
    cnarr: CopyNumArray,
    ploidy: float,
    thresholds: tuple[float, ...] | ndarray,
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
    is_sample_female: bool,
) -> ndarray:
    """Call integer copy number using hard thresholds for each level.

    Integer values are assigned for log2 ratio values up to each given
    threshold value in sequence, counting up from zero.
    Above the last threshold value, integer copy numbers are called assuming
    full purity, and rounded up.

    The thresholds are for chromosomes with `ploidy` copies in the reference. For
    those with fewer, i.e. Y, and X with a haploid X reference, the integer value is
    scaled by the reference copy number and truncated; above the last threshold, it
    is rounded to the nearest integer instead of up, so that noise around the log2
    ratio of 1 expected for 2 copies of X is not called as a gain. It is never less
    than the value just below the last threshold.

    X in a male sample is always called as with a haploid X reference. With a diploid
    X reference, 1 is therefore added to its log2 ratios first, so that its neutral
    copy number is expected at 0 instead of -1, which is close to the first threshold.

    `DIPLOID_THRESHOLDS` follow this heuristic for calling CNAs in a tumor sample:
    assume a diploid tumor at 50% tumor cell clonality (including normal cell
    contamination), so that tumor copy number 0 through 4 is expected at::

        R> log2(2:6 / 4)
        -1.0  -0.4150375  0.0  0.3219281  0.5849625

    Allowing for random noise of about +/- 0.1, the cutoffs are::

        DEL(0)  <= -1.1
        LOSS(1) <= -0.25
        GAIN(3) >   +0.2
        AMP(4)  >   +0.7

    For germline samples, better precision could be achieved with::

        LOSS(1) <= -0.4
        GAIN(3) >   +0.3

    """
    absolutes = np.zeros(len(cnarr), dtype=np.float64)
    log2_values = cnarr["log2"].to_numpy()
    if not (is_sample_female or is_haploid_x_reference):
        is_haploid_x_reference = True
        log2_values = log2_values + cnarr.chr_x_filter(diploid_parx_genome).to_numpy()
    references = absolute_reference(
        cnarr, ploidy, diploid_parx_genome, is_haploid_x_reference
    )
    for idx, (log2, ref_copies) in enumerate(zip(log2_values, references, strict=True)):
        if np.isnan(log2):
            # A NaN log2 (malformed input) is replaced with the neutral
            # reference copy number, consistent with absolute_pure and
            # absolute_clonal, rather than emitting a garbage integer.
            logging.warning(
                "log2=nan found; replacing with neutral copy number %g", ref_copies
            )
            absolutes[idx] = ref_copies
            continue
        cnum = 0
        for cnum, thresh in enumerate(thresholds):
            if log2 <= thresh:
                if ref_copies != ploidy:
                    cnum = int(cnum * (ref_copies / ploidy))
                break
        else:
            copies = _log2_ratio_to_absolute_pure(log2, ref_copies)
            if ref_copies == ploidy:
                cnum = int(np.ceil(copies))
            else:
                # At least the value just below the last threshold
                cnum = max(
                    int(cnum * (ref_copies / ploidy)), int(round_half_down(copies))
                )
        absolutes[idx] = cnum
    return absolutes


def absolute_clonal(
    cnarr: CopyNumArray,
    ploidy: float,
    purity: float,
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
    is_sample_female: bool,
    tumor_ploidy: float | None = None,
) -> Series:
    """Calculate absolute copy number values from segment or bin log2 ratios."""
    df = absolute_dataframe(
        cnarr,
        ploidy,
        purity,
        is_haploid_x_reference,
        diploid_parx_genome,
        is_sample_female,
        tumor_ploidy,
    )

    return df["absolute"]


def absolute_pure(
    cnarr: CopyNumArray,
    ploidy: float,
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
) -> ndarray:
    """Calculate absolute copy number values from segment or bin log2 ratios."""
    absolutes = np.zeros(len(cnarr), dtype=np.float64)
    references = absolute_reference(
        cnarr, ploidy, diploid_parx_genome, is_haploid_x_reference
    )
    for i, (log2, ref_copies) in enumerate(zip(cnarr["log2"], references, strict=True)):
        if np.isnan(log2):
            logging.warning(
                "log2=nan found; replacing with neutral copy number %g", ref_copies
            )
            absolutes[i] = ref_copies
            continue
        absolutes[i] = _log2_ratio_to_absolute_pure(log2, ref_copies)
    return absolutes


def absolute_dataframe(
    cnarr: CopyNumArray,
    ploidy: float,
    purity: float,
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
    is_sample_female: bool,
    tumor_ploidy: float | None = None,
) -> DataFrame:
    """Absolute, expected and reference copy number in a DataFrame.

    By default the autosomes have `ploidy` copies at log2 = 0 in normal and tumor
    cells alike. If `tumor_ploidy` is given, it replaces `ploidy` in the tumor
    cells, to which "absolute" and "reference" then refer.
    """
    df = get_as_dframe_and_set_reference_and_expect_copies(
        cnarr, ploidy, is_haploid_x_reference, diploid_parx_genome, is_sample_female
    )
    tumor_scale = mixture_scale = 1.0
    if tumor_ploidy is not None:
        # Copies at log2 = 0, relative to normal cells: in the tumor cells, and in
        # the average cell of the sample
        tumor_scale = tumor_ploidy / ploidy
        mixture_scale = 1 + purity * (tumor_scale - 1)
    df["absolute"] = df.apply(
        lambda row: _log2_ratio_to_absolute(
            row["log2"], row["reference"] * mixture_scale, row["expect"], purity
        ),
        axis=1,
    )
    df["reference"] *= tumor_scale
    nan_mask = df["log2"].isna()
    if nan_mask.any():
        logging.warning(
            "log2=nan found in %d segment(s); replacing with neutral copy number",
            int(nan_mask.sum()),
        )
        df.loc[nan_mask, "absolute"] = df.loc[nan_mask, "reference"]
    return df[["absolute", "expect", "reference"]]


def absolute_expect(
    cnarr: CopyNumArray,
    ploidy: float,
    diploid_parx_genome: str | None,
    is_sample_female: bool,
) -> Series:
    """Absolute integer number of expected copies in each bin.

    I.e. the given ploidy for autosomes, and XY or XX sex chromosome counts
    according to the sample's specified chromosomal sex. These are rounded like
    the called copy numbers, to be comparable with them.
    """
    exp_copies: Series = round_half_down(
        _expected_copies(cnarr, ploidy, diploid_parx_genome, is_sample_female)
    ).astype("int")
    return exp_copies


def _expected_copies(
    cnarr: CopyNumArray,
    ploidy: float,
    diploid_parx_genome: str | None,
    is_sample_female: bool,
) -> Series:
    """Like `absolute_expect`, but not rounded."""
    is_haploid_x_reference = (
        True  # the reference sex doesn't matter for the expect column calculation
    )
    df = get_as_dframe_and_set_reference_and_expect_copies(
        cnarr, ploidy, is_haploid_x_reference, diploid_parx_genome, is_sample_female
    )
    return df["expect"]


def absolute_reference(
    cnarr: CopyNumArray,
    ploidy: float,
    diploid_parx_genome: str | None,
    is_haploid_x_reference: bool,
) -> Series:
    """Absolute number of reference copies in each bin, not rounded.

    I.e. the given ploidy for autosomes, the same or half of it for X according
    to the reference sex, and always half of it for Y. If `diploid_parx_genome` is
    given, the pseudoautosomal regions have the ploidy of the autosomes on X, and
    0 copies on Y.
    """
    is_sample_female = (
        True  # the sample sex doesn't matter for the reference column calculation
    )
    df = get_as_dframe_and_set_reference_and_expect_copies(
        cnarr, ploidy, is_haploid_x_reference, diploid_parx_genome, is_sample_female
    )
    ref_copies = df["reference"]
    return ref_copies


def get_as_dframe_and_set_reference_and_expect_copies(
    cnarr: CopyNumArray,
    ploidy: float,
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
    is_sample_female: bool,
) -> DataFrame:
    """Determine the number copies of a chromosome expected and in reference.

    For sex chromosomes, these values may not be the same ploidy as the
    autosomes. The "reference" number is the chromosome's ploidy in the
    CNVkit reference, while "expect" is the chromosome's neutral ploidy in the
    given sample, based on the specified sex of each. E.g., given a diploid female
    sample and a male reference, on chromosome X the "reference" value is 1 but
    "expect" is 2. Note that the "reference" value for chromosome Y is always
    `ploidy / 2` to avoid divide-by-zero problems, except in its pseudoautosomal
    regions if `diploid_parx_genome` is given, where both values are 0. The default
    reference is thus XXY (i.e. Klinefelter syndrome).

    Returns
    -------
    DataFrame
        The input table with the columns "reference" and "expect", which are not
        rounded to integers.
    """
    df = cnarr.copy().data

    # Set all to default value (i.e. for autsosomes):
    df["reference"] = float(ploidy)
    df["expect"] = float(ploidy)

    df.loc[cnarr.chr_x_filter(diploid_parx_genome), "reference"] = (
        ploidy / 2 if is_haploid_x_reference else ploidy
    )
    df.loc[cnarr.chr_x_filter(diploid_parx_genome), "expect"] = (
        ploidy if is_sample_female else ploidy / 2
    )

    df.loc[cnarr.chr_y_filter(diploid_parx_genome), "reference"] = ploidy / 2
    df.loc[cnarr.chr_y_filter(diploid_parx_genome), "expect"] = (
        0 if is_sample_female else ploidy / 2
    )
    if diploid_parx_genome is not None:
        # PAR1/2 are not covered on Y at all.
        df.loc[cnarr.pary_filter(diploid_parx_genome), "reference"] = 0
        df.loc[cnarr.pary_filter(diploid_parx_genome), "expect"] = 0
    return df


def round_half_down(copies: Any) -> Any:
    """Round to the nearest integer, and halves down.

    This matches `absolute_threshold`, where a log2 ratio equal to a threshold is
    assigned the lower copy number.
    """
    return np.ceil(copies - 0.5)


def _log2_ratio_to_absolute(
    log2_ratio: float,
    ref_copies: float,
    normal_copies: float,
    purity: float | None = None,
) -> float:
    """Transform a log2 ratio to absolute linear scale (for an impure sample).

    Does not round to an integer absolute value here.

    Math::

        log2_ratio = log2(ncopies / ploidy)
        2^log2_ratio = ncopies / ploidy
        ncopies = ploidy * 2^log2_ratio

    With rescaling for purity::

        let v = log2 ratio value, p = tumor purity,
            r = copies in the average cell of the sample at v = 0,
            x = copies in a normal cell,
            n = copies in a tumor cell ("ncopies" above);

        v = log_2(p*n/r + (1-p)*x/r)
        2^v = p*n/r + (1-p)*x/r
        n*p/r = 2^v - (1-p)*x/r
        n = (r*2^v - x*(1-p)) / p

    If purity adjustment is skipped (p=1; e.g. if germline or if scaling for
    heterogeneity was done beforehand)::

        n = r*2^v
    """
    if purity and purity < 1.0:
        ncopies = (ref_copies * 2**log2_ratio - normal_copies * (1 - purity)) / purity
        # Absolute copy number is physically >= 0. For a segment deleted below
        # the (1 - purity) normal-contamination floor (e.g. a homozygous
        # deletion, or the NULL_LOG2_COVERAGE sentinel from zero-coverage bins),
        # this formula extrapolates to a negative count; clamp it to 0 so the
        # 'call' command never emits a nonsensical negative copy number (#503).
        # A NaN log2 (malformed input) yields NaN here; skip the clamp so it
        # stays NaN and the caller (absolute_clonal/absolute_dataframe) can
        # substitute the neutral reference copy number -- matching the np.isnan
        # guard in absolute_threshold rather than emitting a false deletion.
        if not np.isnan(ncopies):
            ncopies = max(0.0, ncopies)
    else:
        ncopies = _log2_ratio_to_absolute_pure(log2_ratio, ref_copies)
    return ncopies


def _log2_ratio_to_absolute_pure(log2_ratio: float, ref_copies: float) -> float:
    """Transform a log2 ratio to absolute linear scale (for a pure sample).

    Purity adjustment is skipped. This is appropriate if the sample is germline
    or if scaling for tumor heterogeneity was done beforehand.

    .. math :: n = r*2^v
    """
    ncopies = ref_copies * 2**log2_ratio
    return ncopies


def rescale_baf(
    purity: float,
    observed_baf: Series,
    normal_baf: float = 0.5,
    tumor_copies: Series | float = 2,
    normal_copies: Series | float = 2,
) -> Series:
    """Adjust B-allele frequencies for sample purity.

    Tumor and normal cells contribute DNA to a segment in proportion to their
    copy numbers of it, `tumor_copies` (which need not be integers) and
    `normal_copies`. Where these are equal, as by default, the tumor's share of
    the DNA is the purity.

    Math::

        share = purity*tumor_copies
                / (purity*tumor_copies + (1-purity)*normal_copies)
        t_baf*share + n_baf*(1-share) = obs_baf
        t_baf = (obs_baf - n_baf * (1-share))/share

    Where `tumor_copies` rounds to 0, the reads come from the normal cells, and
    the result is NaN.

    Values outside [0, 1] indicate the purity estimate is inconsistent with
    the observed allele frequencies (e.g. purity is too low, the tumor has
    undergone whole-genome duplication, or the input VCF contains somatic
    rather than heterozygous germline variants).
    Out-of-range values are clamped to [0, 1]; a warning logs the count of
    affected segments. NaN values pass through unchanged.
    """
    # ENH: use normal_baf array if available
    tumor_baf = _unmix_baf(
        purity, observed_baf, normal_baf, tumor_copies, normal_copies
    )
    # NaN comparisons yield False, so NaN segments are not counted or clamped.
    # The tolerance avoids spurious warnings for values within float noise of 0/1.
    n_bad = int(
        ((tumor_baf < -_BAF_RANGE_TOL) | (tumor_baf > 1.0 + _BAF_RANGE_TOL)).sum()
    )
    if n_bad:
        logging.warning(
            "%d segment(s) had tumor BAF outside [0, 1] after purity "
            "rescaling (purity=%g); values clamped. The purity estimate "
            "may be too low, or the input VCF may contain somatic variants.",
            n_bad,
            purity,
        )
    return tumor_baf.clip(lower=0.0, upper=1.0)


def _unmix_baf(
    purity: float,
    observed_baf: Series,
    normal_baf: float,
    tumor_copies: Series | float,
    normal_copies: Series | float,
) -> Series:
    """Calculate `rescale_baf` without limiting the values to [0, 1].

    For copy numbers that are only assumed, a value outside this range does not
    indicate a wrong purity, and needs no warning.
    """
    tumor_dna = purity * tumor_copies
    total_dna = tumor_dna + (1 - purity) * normal_copies
    share = np.where(np.round(tumor_copies) > 0, tumor_dna / total_dna, np.nan)
    tumor_baf: Series = (observed_baf - normal_baf * (1 - share)) / share
    return tumor_baf
