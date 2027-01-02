"""The 'batch' command."""

from __future__ import annotations

import logging
import math
import os

from matplotlib import pyplot

from skgenome import GenomicArray as GA
from skgenome import tabio

from . import (
    access,
    antitarget,
    autobin,
    bintest,
    call,
    core,
    coverage,
    diagram,
    fix,
    parallel,
    reference,
    scatter,
    segmentation,
    segmetrics,
    target,
)
from .cmdutil import read_cna, verify_sample_sex


def batch_make_reference(
    normal_fnames: list[str],
    target_bed: str | None,
    antitarget_bed: str | None,
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
    fasta: str | None,
    annotate: str | None,
    short_names: bool,
    target_avg_size: int,
    access_bed: str | None,
    antitarget_avg_size: int | None,
    antitarget_min_size: int | None,
    output_reference: str | None,
    output_dir: str,
    processes: int,
    by_count: bool,
    min_mapq: int,
    method: str,
    do_cluster: bool,
    cluster_method: str = "hierarchical",
    bias_smoother: str = "median",
    smoothing_window_fraction: float | None = None,
    no_overlap: bool = False,
    zero_coverage_floor: str = "fixed",
    intergenic_bin_scale: float | None = None,
    genic_regions: str | None = None,
) -> tuple[str, str, str]:
    """Build a complete copy number reference from normal samples.

    This is the high-level workflow function used by the `batch` command to
    create a reference. It coordinates target/antitarget preparation, coverage
    calculation across normal samples, and reference construction.

    The function handles three sequencing methods: hybrid capture (default),
    whole genome sequencing (WGS), and targeted amplicon sequencing.

    Parameters
    ----------
    normal_fnames : list of str
        Paths to BAM or .bed.gz files from normal/control samples. If empty, creates a
        "flat" reference with uniform expected coverage.
    target_bed : str, optional
        Path to BED file defining target/baited regions. Required for hybrid
        capture and amplicon. Optional for WGS (can be auto-generated).
    antitarget_bed : None
        Path to pre-computed antitarget BED file. If None (typical), antitargets
        are automatically generated for hybrid capture.
    is_haploid_x_reference : bool
        True if reference samples are male (haploid X chromosome).
    diploid_parx_genome : str, optional
        Reference genome name (e.g., 'grch37', 'grch38') for pseudo-autosomal region
        handling on X/Y chromosomes.
    fasta : str
        Path to reference genome FASTA file. Required for GC/RepeatMasker
        calculations and for auto-generating WGS targets.
    annotate : str, optional
        Path to gene annotation file (e.g., refFlat.txt) to add gene names
        to targets. Recommended for WGS.
    short_names : bool
        Shorten target names to gene symbols when possible.
    target_avg_size : int
        Target average bin size in base pairs. If 0 or None, automatically
        determined. For WGS, defaults to 5000 bp bins.
    access_bed : None
        Path to sequencing-accessible regions BED file (e.g., from `access`
        command). Used for WGS to exclude low-mappability regions.
    antitarget_avg_size : int, optional
        Average size for antitarget bins in bp (hybrid capture only).
    antitarget_min_size : int, optional
        Minimum size for antitarget bins in bp (hybrid capture only).
    output_reference : None
        Path for output reference file. If None, writes to
        "{output_dir}/reference.cnn".
    output_dir : str
        Directory for output files (intermediate coverage files, reference).
    processes : int
        Number of parallel processes for coverage calculation.
        0 = use all available CPUs.
    by_count : bool
        Calculate coverage by read count instead of read depth.
    method : str
        Sequencing protocol: 'hybrid' (default), 'wgs', or 'amplicon'.
        Determines target/antitarget handling and default parameters.
    do_cluster : bool
        Apply hierarchical clustering to identify and separate reference
        sample subgroups (useful for heterogeneous normal cohorts).
    no_overlap : bool, optional
        Count each mate-pair fragment's overlapping bases once (avoids FFPE
        short-insert double-counting), for every normal sample's coverage.
        Default is False.
    zero_coverage_floor : str, optional
        The log2 value recorded for a bin that no read overlaps, in every
        normal sample's coverage: 'fixed' (default) or 'half-read'. See
        `coverage.do_coverage`.
    intergenic_bin_scale : float, optional
        WGS only. Bin the genome finely near genes and coarsely between them:
        intergenic bins are this many times the size of the bins in and near
        genic regions. Requires `genic_regions` or `annotate`. By default all
        bins have the same size.
    genic_regions : str, optional
        Path to the regions binned finely when `intergenic_bin_scale` is
        given (BED, interval list, refFlat, GFF, etc.), e.g. the genes of a
        cancer gene panel. Default: every gene in `annotate`.

    Returns
    -------
    tuple of (str, str, str)
        Paths to: (reference .cnn file, targets .bed file, antitargets .bed file)

    Notes
    -----
    The reference creation workflow:

    1. **Target preparation** (protocol-dependent):

       - **Hybrid capture**: Uses provided target_bed, generates antitargets
       - **WGS**: Auto-generates genome-wide bins, no antitargets
       - **Amplicon**: Uses provided target_bed, no antitargets

    2. **Coverage calculation** (parallel across normal samples):

       - Runs `coverage` command on each normal BAM
       - Creates .targetcoverage.cnn and .antitargetcoverage.cnn files
       - Parallelized across samples and within each coverage calculation

    3. **Reference construction**:

       - Pools coverage across normal samples
       - Calculates GC content, RepeatMasker, edge effects from FASTA
       - Optionally clusters samples and creates sub-references
       - Outputs reference.cnn file

    **Flat reference**: If no normal BAMs provided, creates a uniform reference
    assuming equal coverage in all bins. Less accurate but useful when no
    normals are available.

    **Protocol differences**:

    - **hybrid**: Uses both targets and antitargets, edge correction enabled
    - **wgs**: Large genome-wide bins, no antitargets, no edge correction
    - **amplicon**: Uses only targets, no antitargets, no edge correction

    Raises
    ------
    ValueError
        If method='wgs' or 'amplicon' but antitargets are specified.
        If method='wgs' and neither targets, access, nor fasta provided.
        If method='wgs' and targets != access (when both given).
        If intergenic_bin_scale is given with a method other than 'wgs', is
        not greater than 1, or has neither genic_regions nor annotate.
        If genic_regions is given without intergenic_bin_scale.

    See Also
    --------
    do_reference : Creates reference from coverage files
    do_reference_flat : Creates flat reference without normal samples
    batch_write_coverage : Calculates coverage for a single BAM
    autobin : Automatically determines optimal bin size

    Examples
    --------
    Hybrid capture with normal samples:
    >>> ref, tgt, anti = batch_make_reference(
    ...     normal_fnames=['N1.bam', 'N2.bam', 'N3.bam'],
    ...     target_bed='baits.bed',
    ...     antitarget_bed=None,  # Auto-generate
    ...     is_haploid_x_reference=False,
    ...     diploid_parx_genome='grch38',
    ...     fasta='hg38.fa',
    ...     annotate='refFlat.txt',
    ...     short_names=True,
    ...     target_avg_size=0,  # Auto-determine
    ...     access_bed=None,
    ...     antitarget_avg_size=None,
    ...     antitarget_min_size=None,
    ...     output_reference=None,
    ...     output_dir='output/',
    ...     processes=8,
    ...     by_count=False,
    ...     min_mapq=0,
    ...     method='hybrid',
    ...     do_cluster=False
    ... )

    WGS without normal samples (flat reference):
    >>> ref, tgt, anti = batch_make_reference(
    ...     normal_fnames=[],
    ...     target_bed=None,  # Auto-generate from FASTA
    ...     antitarget_bed=None,
    ...     is_haploid_x_reference=True,
    ...     diploid_parx_genome='grch37',
    ...     fasta='hg19.fa',
    ...     annotate='refFlat.txt',
    ...     short_names=False,
    ...     target_avg_size=5000,
    ...     access_bed='access-5k-mappable.hg19.bed',
    ...     antitarget_avg_size=None,
    ...     antitarget_min_size=None,
    ...     output_reference='flat_reference.cnn',
    ...     output_dir='wgs_ref/',
    ...     processes=1,
    ...     by_count=False,
    ...     min_mapq=0,
    ...     method='wgs',
    ...     do_cluster=False
    ... )
    """
    if method in ("wgs", "amplicon"):
        if antitarget_bed:
            raise ValueError(
                f"{method!r} protocol: antitargets should not be given/specified."
            )
        if access_bed and target_bed and access_bed != target_bed:
            raise ValueError(
                f"{method!r} protocol: targets and access should not be different."
            )

    if intergenic_bin_scale is not None:
        if method != "wgs":
            raise ValueError(
                f"{method!r} protocol: intergenic bin scaling applies only to 'wgs'."
            )
        if not 1 < intergenic_bin_scale < math.inf:
            raise ValueError(
                "Intergenic bin scale must be a finite number greater than 1, "
                f"not {intergenic_bin_scale}."
            )
        if not (genic_regions or annotate):
            raise ValueError(
                "Intergenic bin scaling needs genic regions or a gene annotation "
                "(--annotate) to locate the genes."
            )
    elif genic_regions:
        raise ValueError("Genic regions are used only with intergenic bin scaling.")

    bait_arr = None
    access_arr = None
    if method == "wgs":
        if not annotate:
            # TODO check if target_bed has gene names
            logging.warning(
                "WGS protocol: recommend '--annotate' option "
                "(e.g. refFlat.txt) to help locate genes "
                "in output files."
            )
        if not target_bed:
            # TODO - drop weird contigs before writing, see antitargets.py
            if access_bed:
                target_bed = access_bed
            elif fasta:
                # Run 'access' on the fly
                access_arr = access.do_access(fasta)
                # Take filename base from FASTA, lacking any other clue
                target_bed = core.fbase(fasta) + ".bed"
                if output_dir:
                    target_bed = os.path.join(output_dir, target_bed)

                tabio.write(access_arr, target_bed, "bed3")
            else:
                raise ValueError(
                    "WGS protocol: need to provide --targets, --access, or "
                    "--fasta options."
                )

        # Tweak default parameters
        if not target_avg_size:
            if normal_fnames:
                # Calculate bin size from the BAM index or bedGraph, & access
                if fasta and not access_arr:
                    # Calculate wgs depth from all
                    # sequencing-accessible area (it doesn't take that long
                    # compared to WGS coverage); user-provided access might be
                    # something else that excludes a significant number of
                    # mapped reads.
                    access_arr = access.do_access(fasta)
                if access_arr:
                    autobin_args = ["wgs", None, access_arr]
                else:
                    # Don't assume the given targets/access covers the whole
                    # genome; use autobin sampling to estimate bin size, as we
                    # do for amplicon
                    bait_arr = tabio.read_auto(target_bed)
                    autobin_args = ["amplicon", bait_arr]
                # Choose median-size normal or tumor sample file
                bam_fname = autobin.midsize_file(normal_fnames)
                (wgs_depth, target_avg_size), _ = autobin.do_autobin(  # type: ignore[assignment,misc]
                    bam_fname,
                    *autobin_args,  # type: ignore[arg-type]
                    bp_per_bin=50000.0,
                    fasta=fasta,
                )
                logging.info(
                    "WGS average depth %.2f --> using bin size %d",
                    wgs_depth,
                    target_avg_size,
                )
            else:
                # This bin size is OK down to 10x
                target_avg_size = 5000

    elif method == "hybrid":
        if (not target_avg_size or not antitarget_avg_size) and normal_fnames:
            # Calculate bin sizes from read depths in the median-size normal
            assert target_bed is not None
            bait_arr = tabio.read_auto(target_bed)
            access_arr = tabio.read_auto(access_bed) if access_bed else None
            bam_fname = autobin.midsize_file(normal_fnames)
            if not access_arr and fasta and coverage.is_bedgraph_format(bam_fname):
                # A bedGraph has no chromosome lengths, which bound the
                # off-target regions of a BAM; take accessible regions from FASTA
                access_arr = access.do_access(fasta)
            (tgt_depth, tgt_bin_size), (anti_depth, anti_bin_size) = autobin.do_autobin(
                bam_fname,
                "hybrid",
                targets=bait_arr,
                access=access_arr,
                fasta=fasta,
            )
            if not target_avg_size and tgt_bin_size is not None:
                target_avg_size = tgt_bin_size
                logging.info(
                    "Hybrid target depth %.2f --> target bin size %d",
                    tgt_depth,
                    target_avg_size,
                )
            if not antitarget_avg_size and anti_bin_size is not None:
                antitarget_avg_size = anti_bin_size
                logging.info(
                    "Hybrid antitarget depth %.2f --> antitarget bin size %d",
                    anti_depth,
                    antitarget_avg_size,
                )

    # To make temporary filenames for processed targets or antitargets
    assert target_bed is not None
    tgt_name_base = core.fbase(target_bed)
    if output_dir:
        tgt_name_base = os.path.join(output_dir, tgt_name_base)

    # Pre-process baits/targets
    new_target_fname = tgt_name_base + ".target.bed"
    if bait_arr is None:
        bait_arr = tabio.read_auto(target_bed)
    target_arr = target.do_target(
        bait_arr,
        annotate,
        short_names,
        do_split=True,
        **({"avg_size": target_avg_size} if target_avg_size else {}),
        intergenic_bin_scale=intergenic_bin_scale,
        genic=tabio.read_auto(genic_regions) if genic_regions else None,
    )
    tabio.write(target_arr, new_target_fname, "bed4")
    target_bed = new_target_fname

    if not antitarget_bed:
        # Devise a temporary antitarget filename
        antitarget_bed = tgt_name_base + ".antitarget.bed"
        if method == "hybrid":
            # Build antitarget BED from the given targets
            anti_kwargs: dict = {}
            if access_bed:
                anti_kwargs["access"] = tabio.read_auto(access_bed)
            if antitarget_avg_size:
                anti_kwargs["avg_bin_size"] = antitarget_avg_size
            if antitarget_min_size:
                anti_kwargs["min_bin_size"] = antitarget_min_size
            anti_arr = antitarget.do_antitarget(target_arr, **anti_kwargs)  # type: ignore[arg-type]
        else:
            # No antitargets for wgs, amplicon
            anti_arr = GA([])
        tabio.write(anti_arr, antitarget_bed, "bed4")

    assert antitarget_bed is not None
    if len(normal_fnames) == 0:
        logging.info("Building a flat reference...")
        ref_arr = reference.do_reference_flat(
            target_bed,
            antitarget_bed,
            fasta,
            is_haploid_x_reference,
            diploid_parx_genome,
        )
    else:
        logging.info("Building a copy number reference from normal samples...")
        # Run coverage on all normals
        with parallel.pick_pool(processes) as pool:
            tgt_futures = []
            anti_futures = []
            procs_per_cnn = max(1, processes // (2 * len(normal_fnames)))
            for nbam in normal_fnames:
                sample_id = core.fbase(nbam)
                sample_pfx = os.path.join(output_dir, sample_id)
                tgt_futures.append(
                    pool.submit(
                        batch_write_coverage,
                        target_bed,
                        nbam,
                        sample_pfx + ".targetcoverage.cnn",
                        by_count,
                        min_mapq,
                        procs_per_cnn,
                        fasta,
                        no_overlap=no_overlap,
                        zero_coverage_floor=zero_coverage_floor,
                    )
                )
                anti_futures.append(
                    pool.submit(
                        batch_write_coverage,
                        antitarget_bed,
                        nbam,
                        sample_pfx + ".antitargetcoverage.cnn",
                        by_count,
                        min_mapq,
                        procs_per_cnn,
                        fasta,
                        no_overlap=no_overlap,
                        zero_coverage_floor=zero_coverage_floor,
                    )
                )

        target_fnames = [tf.result() for tf in tgt_futures]
        antitarget_fnames = [af.result() for af in anti_futures]
        # Build reference from *.cnn
        ref_arr = reference.do_reference(
            target_fnames,
            antitarget_fnames,
            fasta,
            is_haploid_x_reference,
            diploid_parx_genome,
            None,
            do_gc=True,
            do_edge=(method == "hybrid"),
            do_rmask=True,
            do_cluster=do_cluster,
            cluster_method=cluster_method,
            bias_smoother=bias_smoother,
            smoothing_window_fraction=smoothing_window_fraction,
        )
    if not output_reference:
        output_reference = os.path.join(output_dir, "reference.cnn")
    core.ensure_path(output_reference)
    tabio.write(ref_arr, output_reference)
    return output_reference, target_bed, antitarget_bed


def batch_write_coverage(
    bed_fname: str,
    sample_fname: str,
    out_fname: str,
    by_count: bool,
    min_mapq: int,
    processes: int,
    fasta: str | None,
    no_overlap: bool,
    zero_coverage_floor: str,
) -> str:
    """Run coverage on one sample (BAM or bedGraph), write to file."""
    cnarr = coverage.do_coverage(
        bed_fname,
        sample_fname,
        by_count,
        min_mapq,
        processes,
        fasta,
        no_overlap,
        zero_coverage_floor,
    )
    tabio.write(cnarr, out_fname)
    return out_fname


def batch_run_sample(
    sample_fname: str,
    target_bed: str,
    antitarget_bed: str,
    ref_fname: str,
    output_dir: str,
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
    plot_scatter: bool,
    plot_diagram: bool,
    rscript_path: str,
    by_count: bool,
    min_mapq: int,
    skip_low: bool,
    seq_method: str,
    segment_method: str,
    processes: int,
    do_cluster: bool,
    fasta: str | None = None,
    sample_sex: str | None = None,
    bias_smoother: str = "median",
    smoothing_window_fraction: float | None = None,
    reuse_coverage: bool = False,
    no_overlap: bool = False,
    zero_coverage_floor: str = "fixed",
    centromere_genome: str | None = None,
) -> None:
    """Run the pipeline on one sample (BAM or bedGraph file).

    ``sample_sex``, when given, overrides per-sample sex inference from
    coverage and is passed through to copy-number calling and (if enabled)
    diagram plotting; it accepts the same strings as ``--sample-sex`` on
    the ``call`` / ``diagram`` / ``genemetrics`` subcommands.

    ``reuse_coverage`` indicates this sample's (anti)target coverage was already
    computed and written to ``{output_dir}/{sample_id}.*coverage.cnn`` earlier in
    the same run (the self-reference workflow where the sample is also a normal,
    #48); when True the existing files are read back instead of recomputed.

    ``no_overlap`` counts each fragment's mate-overlap bases once instead of once
    per mate when computing this sample's (anti)target coverage; see
    ``--no-overlap`` on the ``coverage`` subcommand (#999).

    ``zero_coverage_floor`` selects the log2 value recorded for a bin that no
    read overlaps in this sample's (anti)target coverage; see
    ``--zero-coverage-floor`` on the ``coverage`` subcommand.

    ``centromere_genome`` names the genome build whose centromeres divide the
    chromosomes into arms; see ``--centromere-genome`` on the ``segment``
    subcommand.
    """
    # ENH - return probes, segments (cnarr, segarr)
    logging.info("Running the CNVkit pipeline on %s ...", sample_fname)
    sample_id = core.fbase(sample_fname)
    sample_pfx = os.path.join(output_dir, sample_id)

    tgt_cnn = sample_pfx + ".targetcoverage.cnn"
    anti_cnn = sample_pfx + ".antitargetcoverage.cnn"
    if reuse_coverage and os.path.isfile(tgt_cnn) and os.path.isfile(anti_cnn):
        logging.info("Reusing existing coverage for %s", sample_fname)
        raw_tgt = read_cna(tgt_cnn)
        raw_anti = read_cna(anti_cnn)
    else:
        raw_tgt = coverage.do_coverage(
            target_bed,
            sample_fname,
            by_count,
            min_mapq,
            processes,
            fasta,
            no_overlap=no_overlap,
            zero_coverage_floor=zero_coverage_floor,
        )
        tabio.write(raw_tgt, tgt_cnn)

        raw_anti = coverage.do_coverage(
            antitarget_bed,
            sample_fname,
            by_count,
            min_mapq,
            processes,
            fasta,
            no_overlap=no_overlap,
            zero_coverage_floor=zero_coverage_floor,
        )
        tabio.write(raw_anti, anti_cnn)

    cnarr = fix.do_fix(
        raw_tgt,
        raw_anti,
        read_cna(ref_fname),
        diploid_parx_genome,
        do_gc=True,
        do_edge=(seq_method == "hybrid"),
        do_rmask=True,
        do_cluster=do_cluster,
        smoothing_window_fraction=smoothing_window_fraction,
        bias_smoother=bias_smoother,
    )
    tabio.write(cnarr, sample_pfx + ".cnr")

    # Resolve per-sample sex once: user-supplied --sample-sex wins, otherwise
    # infer from chrX/chrY coverage. Used by both do_call invocations below
    # AND by the diagram path -- previously the do_call calls silently used
    # ``False`` defaults, so ``batch -y`` produced incorrect chrX cn in
    # ``.call.cns`` and ``batch -x`` would have been ignored (had it existed).
    is_sample_female = verify_sample_sex(
        cnarr, sample_sex, is_haploid_x_reference, diploid_parx_genome
    )

    logging.info("Segmenting %s.cnr ...", sample_pfx)
    # Whole-genome data is segmented at a stricter significance level than the
    # method default. Only methods that read the threshold as a significance
    # level receive it; the HMM methods read it as a smoothing window width.
    segment_threshold = (
        1e-6
        if seq_method == "wgs"
        and segment_method in segmentation.DEFAULT_SIGNIFICANCE_THRESHOLDS
        else None
    )
    segments = segmentation.do_segmentation(
        cnarr,
        segment_method,
        diploid_parx_genome,
        threshold=segment_threshold,
        rscript_path=rscript_path,
        skip_low=skip_low,
        processes=processes,
        centromere_genome=centromere_genome,
    )

    logging.info("Post-processing %s.cns ...", sample_pfx)
    seg_metrics = segmetrics.do_segmetrics(
        cnarr,
        segments,  # type: ignore[arg-type]
        interval_stats=["ci"],
        alpha=0.5,
        skip_low=skip_low,
    )
    tabio.write(seg_metrics, sample_pfx + ".cns")

    # Remove likely false-positive breakpoints. The "ci" filter compares chrX
    # with the log2 ratio that is neutral for the sample's sex, and does not merge
    # segments that the default thresholds would call as 0 copies.
    seg_call = call.do_call(
        seg_metrics,
        method="none",
        filters=["ci"],
        is_haploid_x_reference=is_haploid_x_reference,
        is_sample_female=is_sample_female,
        diploid_parx_genome=diploid_parx_genome,
    )
    # Assign absolute copy number values to each segment. The intervals are tested
    # again, because centering shifts them.
    seg_centered = seg_call.copy()
    seg_centered.center_all("median", diploid_parx_genome=diploid_parx_genome)
    seg_final = call.do_call(
        seg_centered,
        method="threshold",
        filters=["ci"],
        is_haploid_x_reference=is_haploid_x_reference,
        is_sample_female=is_sample_female,
        diploid_parx_genome=diploid_parx_genome,
    )
    # Finally, calculate another segment-level test p-value for the merged segments
    seg_final = segmetrics.do_segmetrics(
        cnarr, seg_final, location_stats=["p_ttest"], skip_low=skip_low
    )
    seg_final.sort_columns()
    tabio.write(seg_final, sample_pfx + ".call.cns")

    # Test for single-bin CNVs separately
    seg_bintest = bintest.do_bintest(cnarr, seg_call, target_only=True)
    tabio.write(seg_bintest, sample_pfx + ".bintest.cns")

    if plot_scatter:
        scatter.do_scatter(cnarr, seg_final)
        pyplot.savefig(sample_pfx + "-scatter.png", format="png", bbox_inches="tight")
        logging.info("Wrote %s-scatter.png", sample_pfx)

    if plot_diagram:
        # Reuse the per-sample sex already resolved above (which honors
        # ``--sample-sex``); previously the diagram path ran ``guess_xx``
        # again, ignoring the user's override.
        outfname = sample_pfx + "-diagram.pdf"
        diagram.create_diagram(
            cnarr.shift_xx(
                is_haploid_x_reference, is_sample_female, diploid_parx_genome
            ),
            seg_final.shift_xx(
                is_haploid_x_reference, is_sample_female, diploid_parx_genome
            ),
            0.5,
            3,
            outfname,
        )
        logging.info("Wrote %s", outfname)
