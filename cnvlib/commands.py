"""Command-line interface and corresponding API for CNVkit."""

# NB: argparse CLI definitions and API functions are interwoven:
#   "_cmd_*" handles I/O and arguments processing for the command
#   "do_*" runs the command's functionality as an API
from __future__ import annotations

import argparse
import logging
import os
import sys
import warnings
from typing import TYPE_CHECKING

# Filter spurious Cython warnings re: numpy
# https://github.com/numpy/numpy/pull/432
warnings.filterwarnings("ignore", message="numpy.dtype size changed")
warnings.filterwarnings("ignore", message="numpy.ufunc size changed")

# Choose a safe plotting backend supported by the current platform
import matplotlib

if not os.environ.get("DISPLAY"):
    # If running headless, use a GUI-less backend
    matplotlib.use("Agg")
elif sys.platform == "darwin":
    # Prevent crash on OS X
    # https://github.com/MTG/sms-tools/issues/36
    matplotlib.use("TkAgg")

from matplotlib import pyplot
from matplotlib.backends.backend_pdf import PdfPages

pyplot.ioff()

import pandas as pd

from skgenome import GenomicArray as _GA
from skgenome import tabio
from skgenome.genomebuild import BUILDS_BY_NAME
from skgenome.rangelabel import to_label

from . import (
    access,
    antitarget,
    autobin,
    batch,
    bintest,
    call,
    cmdutil,
    core,
    coverage,
    diagram,
    export,
    fix,
    heatmap,
    import_rna,
    importers,
    metrics,
    parallel,
    params,
    purity,
    reference,
    reports,
    scatter,
    segmentation,
    segmetrics,
    target,
)
from ._version import __version__
from .cmdutil import (
    load_het_snps,
    read_cna,
    verify_sample_sex,
    write_dataframe,
    write_text,
    write_tsv,
)
from .cnary import CopyNumArray as _CNA

if TYPE_CHECKING:
    from collections.abc import Callable

    from cnvlib.cnary import CopyNumArray


__all__: list[str] = []


def public(fn: Callable) -> Callable:
    __all__.append(fn.__name__)
    return fn


AP = argparse.ArgumentParser(
    description="CNVkit, a command-line toolkit for copy number analysis.",
    epilog="See the online manual for details: https://cnvkit.readthedocs.io",
)
# Print help and exit if run without arguments
AP.set_defaults(func=lambda args: AP.print_help())
AP_subparsers = AP.add_subparsers(help="Sub-commands (use with -h for more info)")


# _____________________________________________________________________________
# Shared parameters
def add_diploid_parx_genome(P: argparse._ActionsContainer) -> None:
    P.add_argument(
        "--diploid-parx-genome",
        type=str,
        help="Considers the given human genome's PAR of chromosome X as autosomal. Example: 'grch38' (or the UCSC name 'hg38')",
    )


def add_centromere_genome(P: argparse._ActionsContainer) -> None:
    P.add_argument(
        "--centromere-genome",
        type=str.lower,
        choices=sorted(BUILDS_BY_NAME),
        help="""Divide chromosomes into arms at the centromeres of this human genome
            build, which must be the build that the bins come from. Without this
            option, and for chromosomes without a known centromere, arms are divided
            at the largest gap between bins.""",
    )


def window_fraction_value(text: str) -> float:
    """Argparse type: smoothing window as a fraction of the bins, in (0, 1)."""
    value = float(text)
    if not 0.0 < value < 1.0:
        raise argparse.ArgumentTypeError(
            f"window fraction must be in (0, 1), got {value}"
        )
    return value


def add_smoothing_window_fraction(P: argparse._ActionsContainer) -> None:
    P.add_argument(
        "--smoothing-window-fraction",
        type=window_fraction_value,
        metavar="FRACTION",
        help=(
            "Width of the smoothing window for the bias corrections, as a "
            "fraction of the number of bins, between 0 and 1. Use the same "
            "value to build a reference and to fix samples with it. Default: "
            "the larger of 0.01 and 1/sqrt(number of bins), calculated "
            "separately for target and antitarget bins. The window holds "
            "at least 7 bins, or 10 with '--bias-smoother loess', or all of the "
            "bins if there are fewer."
        ),
    )


def add_haploid_x_reference(P: argparse._ActionsContainer) -> None:
    P.add_argument(
        "-y",
        "--male-reference",
        "--haploid-x-reference",
        action="store_true",
        help="""Assume inputs were normalized to a male reference (i.e. female samples
                will have +1 log-CNR of chrX; otherwise male samples would have -1
                chrX).""",
    )


_SAMPLE_SEX_CHOICES = ("m", "y", "male", "Male", "f", "x", "female", "Female")


def add_sample_sex(P: argparse._ActionsContainer) -> None:
    P.add_argument(
        "-x",
        "--sample-sex",
        "-g",
        "--gender",
        dest="sample_sex",
        choices=_SAMPLE_SEX_CHOICES,
        help="""Specify the sample's chromosomal sex as male or female. (Otherwise
                guessed from X and Y coverage).""",
    )


def add_fasta(P: argparse._ActionsContainer) -> None:
    P.add_argument(
        "-f",
        "--fasta",
        metavar="FILENAME",
        help="""Reference genome, FASTA format (e.g. UCSC hg19.fa).
            Required for building a new reference and for reading CRAM files.""",
    )


def add_processes(P: argparse._ActionsContainer) -> None:
    P.add_argument(
        "-p",
        "--processes",
        nargs="?",
        type=int,
        const=0,
        default=1,
        help="""Number of subprocesses to use in parallel. Without an argument, use the
                maximum number of available CPUs. [Default: use 1 process]""",
    )


def add_min_mapq(P: argparse._ActionsContainer) -> None:
    P.add_argument(
        "-q",
        "--min-mapq",
        type=int,
        default=0,
        help="""Minimum mapping quality score (phred scale 0-60) to count a read for
                coverage depth. [Default: %(default)s]""",
    )


def add_no_overlap(P: argparse._ActionsContainer) -> None:
    # Unlike the --no-gc/--no-edge/--no-rmask family, this flag switches a
    # correction ON rather than disabling a default-on step, so the polarity is
    # store_true with a negative dest -- deliberate, matching `samtools depth -s`
    # and the option name users asked for in #999.
    P.add_argument(
        "--no-overlap",
        action="store_true",
        help="""Count each mate-pair fragment's overlapping bases once instead of
                once per mate (samtools depth -s semantics), avoiding inflated
                depth from short-insert fragments (e.g. FFPE). Implies the
                by-count coverage algorithm, since samtools bedcov has no
                overlap-aware mode: bases spanned by a read deletion are not
                counted, and the output column order follows the --count path.""",
    )


def add_zero_coverage_floor(P: argparse._ActionsContainer) -> None:
    P.add_argument(
        "--zero-coverage-floor",
        choices=params.ZERO_COVERAGE_FLOORS,
        default="fixed",
        help="""The log2 value recorded for a bin that no read overlaps.
                'fixed': the placeholder -20. 'half-read': the log2 depth that
                half of one read aligned across the bin would give, so that an
                empty bin lies one log2 unit below a bin holding a single read
                at any bin size and sequencing depth. Applies to BAM/CRAM
                input only. [Default: %(default)s]""",
    )


def add_snp_vcf_args(
    P: argparse._ActionsContainer, *, short_min_depth: bool = False
) -> None:
    """Add --normal-id, --min-variant-depth, and --zygosity-freq arguments."""
    P.add_argument(
        "-n",
        "--normal-id",
        help="Corresponding normal sample ID in the input VCF.",
    )
    min_depth_flags = (
        ["-m", "--min-variant-depth"] if short_min_depth else ["--min-variant-depth"]
    )
    P.add_argument(
        *min_depth_flags,
        type=int,
        default=20,
        help="""Minimum read depth for a SNV to be used in the b-allele frequency
                calculation. [Default: %(default)s]""",
    )
    P.add_argument(
        "-z",
        "--zygosity-freq",
        metavar="ALT_FREQ",
        nargs="?",
        type=float,
        const=0.25,
        help="""Ignore VCF's genotypes (GT field) and instead infer zygosity from allele
                frequencies, except for variants without allele read counts.
                [Default if used without a number: %(const)s]""",
    )


# _____________________________________________________________________________
# Core pipeline

# batch -----------------------------------------------------------------------


def _resolve_batch_sample_ids(
    sample_fnames: list[str], normal_fnames: list[str], building_reference: bool
) -> set[str]:
    """Validate sample-ID uniqueness; return tumor IDs reusable from the reference.

    A sample ID (``core.fbase`` of the filename) names the per-sample outputs
    (``{output_dir}/{sample_id}.*``), so two distinct inputs sharing an ID would
    silently overwrite each other. A repeated ID *within* either the tumor set
    or the normal set is therefore always an error.

    The same file legitimately appearing in *both* sets is the intentional
    self-reference workflow (#48): run presumed-normal samples against a
    reference built from themselves. The reference build then already computed
    that sample's (anti)target coverage to the very path ``batch_run_sample``
    would write, so the tumor run can reuse it instead of recomputing. Such IDs
    are returned for reuse, but only when a reference is being built this run
    (with ``-r/--reference`` no coverage was precomputed).
    """

    def first_paths(fnames: list[str]) -> dict[str, str]:
        seen: dict[str, str] = {}
        for fname in fnames:
            sid = core.fbase(fname)
            if sid in seen:
                sys.exit(f"Duplicate sample ID {sid!r} (from {fname} and {seen[sid]})")
            seen[sid] = fname
        return seen

    tumor_paths = first_paths(sample_fnames)
    normal_paths = first_paths(normal_fnames)

    reusable: set[str] = set()
    for sid, tumor_fname in tumor_paths.items():
        normal_fname = normal_paths.get(sid)
        if normal_fname is None:
            continue
        if os.path.realpath(tumor_fname) != os.path.realpath(normal_fname):
            sys.exit(
                f"Duplicate sample ID {sid!r} from different files "
                f"({tumor_fname} and {normal_fname}); rename one to avoid "
                "overwriting outputs."
            )
        if building_reference:
            reusable.add(sid)
    return reusable


def _cmd_batch(args: argparse.Namespace) -> None:
    """Run the complete CNVkit pipeline on one or more BAM, CRAM, or bedGraph files."""
    logging.info("CNVkit %s", __version__)
    # Validate/restrict options, beyond what argparse mutual exclusion can do
    bad_args_msg = ""
    if args.reference:
        bad_flags = [
            flag
            for is_used, flag in (
                (args.normal is not None, "-n/--normal"),
                (args.targets, "-t/--targets"),
                (args.antitargets, "-a/--antitargets"),
                (args.access, "-g/--access"),
                (args.annotate, "--annotate"),
                (args.short_names, "--short-names"),
                (args.target_avg_size, "--target-avg-size"),
                (args.intergenic_bin_scale, "--intergenic-bin-scale"),
                (args.genic_regions, "--genic-regions"),
                (args.antitarget_avg_size, "--antitarget-avg-size"),
                (args.antitarget_min_size, "--antitarget-min-size"),
            )
            if is_used
        ]
        if bad_flags:
            bad_args_msg = (
                "If -r/--reference is given, options to construct "
                "a new reference (%s) should not be used." % ", ".join(bad_flags)
            )
    elif args.normal is None:
        bad_args_msg = (
            "Option -n/--normal must be given to build a new "
            "reference if -r/--reference is not used."
        )
    elif args.seq_method in ("hybrid", "amplicon") and not args.targets:
        bad_args_msg = (
            "For the '%r' sequencing method, option -t/--targets "
            "(at least) must be given to build a new reference if "
            "-r/--reference is not used." % args.seq_method
        )
    if bad_args_msg:
        sys.exit(bad_args_msg + "\n(See: cnvkit.py batch -h)")

    # Ensure sample IDs are unique to avoid overwriting outputs, allowing the
    # same file in both the tumor and normal sets (self-reference, #48).
    reusable_sids = _resolve_batch_sample_ids(
        args.sample_fnames or [],
        args.normal or [],
        building_reference=not args.reference,
    )

    if args.processes < 1:
        args.processes = parallel.available_cpus()

    if not args.reference:
        # Build a copy number reference; update (anti)targets upon request
        args.reference, args.targets, args.antitargets = batch.batch_make_reference(
            args.normal,
            args.targets,
            args.antitargets,
            args.male_reference,
            args.diploid_parx_genome,
            args.fasta,
            args.annotate,
            args.short_names,
            args.target_avg_size,
            args.access,
            args.antitarget_avg_size,
            args.antitarget_min_size,
            args.output_reference,
            args.output_dir,
            args.processes,
            args.count_reads,
            args.min_mapq,
            args.seq_method,
            args.cluster,
            args.cluster_method,
            bias_smoother=args.bias_smoother,
            smoothing_window_fraction=args.smoothing_window_fraction,
            no_overlap=args.no_overlap,
            zero_coverage_floor=args.zero_coverage_floor,
            intergenic_bin_scale=args.intergenic_bin_scale,
            genic_regions=args.genic_regions,
        )
    elif args.targets is None and args.antitargets is None:
        # Extract (anti)target BEDs from the given, existing CN reference
        ref_arr = read_cna(args.reference)
        targets, antitargets = reference.reference2regions(ref_arr)
        ref_pfx = os.path.join(args.output_dir, core.fbase(args.reference))
        args.targets = ref_pfx + ".target-tmp.bed"
        args.antitargets = ref_pfx + ".antitarget-tmp.bed"
        tabio.write(targets, args.targets, "bed4")
        tabio.write(antitargets, args.antitargets, "bed4")

    if args.sample_fnames:
        if args.processes == 1:
            procs_per_sample = 1
            logging.info("Running %d samples in serial", len(args.sample_fnames))
        else:
            procs_per_sample = max(1, args.processes // len(args.sample_fnames))
            logging.info(
                "Running %d samples in %d processes (that's %d processes per sample)",
                len(args.sample_fnames),
                args.processes,
                procs_per_sample,
            )

        with parallel.pick_pool(args.processes) as pool:
            futures = []
            for bam in args.sample_fnames:
                future = pool.submit(
                    batch.batch_run_sample,
                    bam,
                    args.targets,
                    args.antitargets,
                    args.reference,
                    args.output_dir,
                    args.male_reference,
                    args.diploid_parx_genome,
                    args.scatter,
                    args.diagram,
                    args.rscript_path,
                    args.count_reads,
                    args.min_mapq,
                    args.drop_low_coverage,
                    args.seq_method,
                    args.segment_method,
                    procs_per_sample,
                    args.cluster,
                    fasta=args.fasta,
                    sample_sex=args.sample_sex,
                    bias_smoother=args.bias_smoother,
                    smoothing_window_fraction=args.smoothing_window_fraction,
                    reuse_coverage=core.fbase(bam) in reusable_sids,
                    no_overlap=args.no_overlap,
                    zero_coverage_floor=args.zero_coverage_floor,
                    centromere_genome=args.centromere_genome,
                )
                futures.append((bam, future))
            # Wait for all tasks to complete and raise any exceptions
            for bam, future in futures:
                try:
                    future.result()
                except Exception as exc:
                    # Log original exception details for debugging
                    logging.error(
                        "Sample %s failed with %s: %s",
                        bam,
                        type(exc).__name__,
                        exc,
                    )
                    raise RuntimeError(f"Processing failed for sample: {bam}") from exc
    else:
        logging.info(
            "No tumor/test samples (but %d normal/control samples) "
            "specified on the command line.",
            len(args.normal),
        )


P_batch = AP_subparsers.add_parser("batch", help=_cmd_batch.__doc__)
P_batch.add_argument(
    "sample_fnames",
    nargs="*",
    help="""Mapped sequence reads (.bam or .cram) or pre-computed per-base depth
            (bedGraph .bed.gz with tabix index .tbi or .csi)""",
)
P_batch.add_argument(
    "-m",
    "--seq-method",
    "--method",
    choices=("hybrid", "amplicon", "wgs"),
    default="hybrid",
    help="""Sequencing assay type: hybridization capture ('hybrid'), targeted amplicon
            sequencing ('amplicon'), or whole genome sequencing ('wgs'). Determines
            whether and how to use antitarget bins. [Default: %(default)s]""",
)
P_batch.add_argument(
    "--segment-method",
    choices=segmentation.SEGMENT_METHODS,
    default="cbs",
    help="""Method used in the 'segment' step. [Default: %(default)s]""",
)
add_haploid_x_reference(P_batch)
# ``-g`` on batch is already taken by ``--access`` (see below); register
# only the long form here. The legacy ``-g/--gender`` aliases supplied by
# ``add_sample_sex`` are intentionally omitted on this subcommand.
P_batch.add_argument(
    "-x",
    "--sample-sex",
    dest="sample_sex",
    choices=_SAMPLE_SEX_CHOICES,
    help="""Specify the sample's chromosomal sex as male or female; passed
            through to copy-number calling and (if --diagram is set) to the
            diagram. Otherwise inferred from chrX/chrY coverage.""",
)
P_batch.add_argument(
    "-c",
    "--count-reads",
    action="store_true",
    help="""Get read depths by counting the bases that each read aligns within each
            bin, instead of using a samtools pileup.""",
)
P_batch.add_argument(
    "--drop-low-coverage",
    action="store_true",
    help="""Ignore very-low-coverage bins in segmentation and in the segment
            statistics, to avoid false-positive deletions in poor-quality tumor
            samples.""",
)
add_processes(P_batch)
add_min_mapq(P_batch)
add_no_overlap(P_batch)
add_zero_coverage_floor(P_batch)
P_batch.add_argument(
    "--rscript-path",
    metavar="PATH",
    default="Rscript",
    help="""Path to the Rscript executable to use for running R code. Use this option
            to specify a non-default R installation. [Default: %(default)s]""",
)
add_diploid_parx_genome(P_batch)
add_centromere_genome(P_batch)


# Reference-building options
P_batch_newref = P_batch.add_argument_group("To construct a new copy number reference")
P_batch_newref.add_argument(
    "-n",
    "--normal",
    nargs="*",
    metavar="FILES",
    help="""Normal samples (.bam, .cram, or bedGraph .bed.gz) used to construct the
            pooled, paired, or flat reference. If this option is used but no filenames
            are given, a "flat" reference will be built. Otherwise, all filenames
            following this option will be used.""",
)
add_fasta(P_batch_newref)
P_batch_newref.add_argument(
    "-t", "--targets", metavar="FILENAME", help="Target intervals (.bed or .list)"
)
P_batch_newref.add_argument(
    "-a",
    "--antitargets",
    metavar="FILENAME",
    help="Antitarget intervals (.bed or .list)",
)
# For pre-processing targets
P_batch_newref.add_argument(
    "--annotate",
    metavar="FILENAME",
    help="""Use gene models from this file to assign names to the target regions.
            Format: UCSC refGene.txt, refFlat.txt or ensFlat.txt (preferred), or
            BED, interval list, GFF, or similar.""",
)
P_batch_newref.add_argument(
    "--short-names",
    action="store_true",
    help="Reduce multi-accession bait labels to be short and consistent.",
)
P_batch_newref.add_argument(
    "--target-avg-size",
    type=int,
    help="Average size of split target bins (results are approximate).",
)
P_batch_newref.add_argument(
    "--intergenic-bin-scale",
    metavar="N",
    type=float,
    help="""For '-m wgs': make bins between genes N times the average size of
            the bins in and near genes (e.g. 10), so that fewer bins cover the
            intergenic genome. Genes are taken from --genic-regions if given,
            else from --annotate. [Default: same size everywhere]""",
)
P_batch_newref.add_argument(
    "--genic-regions",
    metavar="FILENAME",
    help="""With --intergenic-bin-scale, the regions to bin at the finer size
            (.bed, refFlat, GFF, or similar), e.g. a set of cancer-related genes.
            [Default: every gene in --annotate]""",
)
# For antitargets:
P_batch_newref.add_argument(
    "-g",
    "--access",
    metavar="FILENAME",
    help="""Regions of accessible sequence on chromosomes (.bed), as output by the
            'access' command.""",
)
P_batch_newref.add_argument(
    "--antitarget-avg-size",
    type=int,
    help="Average size of antitarget bins (results are approximate).",
)
P_batch_newref.add_argument(
    "--antitarget-min-size",
    type=int,
    help="Minimum size of antitarget bins (smaller regions are dropped).",
)
P_batch_newref.add_argument(
    "--output-reference",
    metavar="FILENAME",
    help="""Output filename/path for the new reference file being created. (If given,
            ignores the -o/--output-dir option and will write the file to the given
            path. Otherwise, \"reference.cnn\" will be created in the current directory
            or specified output directory.)""",
)
P_batch_newref.add_argument(
    "--cluster",
    action="store_true",
    help="""Calculate and use cluster-specific summary stats in the reference pool to
            normalize samples.""",
)
P_batch_newref.add_argument(
    "--cluster-method",
    choices=("hierarchical", "kmedoids"),
    default="hierarchical",
    help="""Clustering algorithm for grouping normal samples.
            [Default: %(default)s]""",
)

P_batch_oldref = P_batch.add_argument_group("To reuse an existing reference")
P_batch_oldref.add_argument(
    "-r",
    "--reference",
    help="Copy number reference file (.cnn).",  # required=True,
)

# Reporting options
P_batch_report = P_batch.add_argument_group("Output options")
P_batch_report.add_argument(
    "-d", "--output-dir", metavar="DIRECTORY", default=".", help="Output directory."
)
P_batch_report.add_argument(
    "--scatter",
    action="store_true",
    help="Create a whole-genome copy ratio profile as a PNG scatter plot.",
)
P_batch_report.add_argument(
    "--diagram",
    action="store_true",
    help="Create an ideogram of copy ratios on chromosomes as a PDF.",
)
P_batch.add_argument(
    "--bias-smoother",
    choices=("median", "loess"),
    default="median",
    help=(
        "Smoother used for trait-based bias correction during reference "
        "construction and `fix`. 'median' is the historical default; 'loess' "
        "(locally weighted regression) retains the trend slope at the "
        "boundaries of the sort axis rather than plateauing at the extremes, "
        "addressing the under-correction described in GitHub issue #1028. "
        "Default: median. Unlike the protocol-specific --no-gc / --no-edge / "
        "--no-rmask family (which `batch` sets automatically based on "
        "seq-method), the smoother choice is orthogonal to protocol and is "
        "useful to evaluate on any pipeline."
    ),
)
add_smoothing_window_fraction(P_batch)

P_batch.set_defaults(func=_cmd_batch)


# target ----------------------------------------------------------------------

do_target = public(target.do_target)


def _cmd_target(args: argparse.Namespace) -> None:
    """Transform bait intervals into targets more suitable for CNVkit."""
    regions = tabio.read_auto(args.interval)
    regions = target.do_target(
        regions, args.annotate, args.short_names, args.split, args.avg_size
    )
    tabio.write(regions, args.output, "bed4")


P_target = AP_subparsers.add_parser("target", help=_cmd_target.__doc__)
P_target.add_argument(
    "interval", help="""BED or interval file listing the targeted regions."""
)
P_target.add_argument(
    "--annotate",
    help="""Use gene models from this file to assign names to the target regions.
            Format: UCSC refGene.txt, refFlat.txt or ensFlat.txt (preferred), or
            BED, interval list, GFF, or similar.""",
)
P_target.add_argument(
    "--short-names",
    action="store_true",
    help="Reduce multi-accession bait labels to be short and consistent.",
)
P_target.add_argument(
    "--split",
    action="store_true",
    help="""Split large tiled intervals into smaller, consecutive targets.
            Contiguous intervals are joined first, then divided evenly, so
            existing bin boundaries are not preserved.""",
)
# Exons: [114--188==203==292--21750], mean=353 -> outlier=359, extreme=515
#   NV2:  [65--181==190==239--12630], mean=264 -> outlier=277, extreme=364
# Default avg_size chosen s.t. minimum bin size after split is ~= median
P_target.add_argument(
    "-a",
    "--avg-size",
    type=int,
    default=200 / 0.75,
    help="""Average size of split target bins (results are approximate).
            [Default: %(default)s]""",
)
P_target.add_argument(
    "-o", "--output", metavar="FILENAME", help="""Output file name."""
)
P_target.set_defaults(func=_cmd_target)


# access ----------------------------------------------------------------------

do_access = public(access.do_access)


def _cmd_access(args: argparse.Namespace) -> None:
    """List the locations of accessible sequence regions in a FASTA file."""
    access_arr = access.do_access(args.fa_fname, args.exclude, args.min_gap_size)
    tabio.write(access_arr, args.output, "bed3")


P_access = AP_subparsers.add_parser("access", help=_cmd_access.__doc__)
P_access.add_argument(
    "fa_fname", help="Genome FASTA file name, optionally gzip-compressed."
)
P_access.add_argument(
    "-s",
    "--min-gap-size",
    type=int,
    default=5000,
    help="""Minimum gap size between accessible sequence regions. Regions separated by
            less than this distance will be joined together. [Default: %(default)s]""",
)
P_access.add_argument(
    "-x",
    "--exclude",
    action="append",
    default=[],
    help="""Additional regions to exclude, in BED format, optionally
            gzip-compressed. Can be used multiple times.""",
)
P_access.add_argument(
    "-o",
    "--output",
    metavar="FILENAME",
    help="Output file name (default: stdout)",
)
P_access.set_defaults(func=_cmd_access)


# antitarget ------------------------------------------------------------------

do_antitarget = public(antitarget.do_antitarget)


def _cmd_antitarget(args: argparse.Namespace) -> None:
    """Derive off-target ("antitarget") bins from target regions."""
    targets = tabio.read_auto(args.targets)
    access = tabio.read_auto(args.access) if args.access else None
    out_arr = antitarget.do_antitarget(targets, access, args.avg_size, args.min_size)
    if not args.output:
        base, ext = args.targets.rsplit(".", 1)
        args.output = base + ".antitarget." + ext
    tabio.write(out_arr, args.output, "bed4")


P_anti = AP_subparsers.add_parser("antitarget", help=_cmd_antitarget.__doc__)
P_anti.add_argument(
    "targets", help="""BED or interval file listing the targeted regions."""
)
P_anti.add_argument(
    "-g",
    "--access",
    metavar="FILENAME",
    help="""Regions of accessible sequence on chromosomes (.bed), as output by
            the 'access' command.""",
)
P_anti.add_argument(
    "-a",
    "--avg-size",
    type=int,
    default=150000,
    help="""Average size of antitarget bins (results are approximate).
            [Default: %(default)s]""",
)
P_anti.add_argument(
    "-m",
    "--min-size",
    type=int,
    help="""Minimum size of antitarget bins (smaller regions are dropped).
            [Default: 1/16 avg size, calculated]""",
)
P_anti.add_argument("-o", "--output", metavar="FILENAME", help="""Output file name.""")
P_anti.set_defaults(func=_cmd_antitarget)


# autobin ---------------------------------------------------------------------

do_autobin = public(autobin.do_autobin)


def _cmd_autobin(args: argparse.Namespace) -> None:
    """Quickly calculate reasonable bin sizes from BAM, CRAM, or bedGraph depths."""
    if args.method in ("hybrid", "amplicon") and not args.targets:
        raise RuntimeError(f"Sequencing method {args.method!r} requires targets (-t)")
    if args.method == "wgs":
        if not args.access:
            raise RuntimeError(
                "Sequencing method 'wgs' requires accessible regions (-g)"
            )
        if args.targets:
            logging.warning("Targets will be ignored: %s", args.targets)
    if args.method == "amplicon" and args.access:
        logging.warning(
            "Sequencing-accessible regions will be ignored: %s", args.access
        )

    def read_regions(bed_fname):
        if bed_fname:
            regions = tabio.read_auto(bed_fname)
            if len(regions):
                return regions
            logging.warning(
                "No regions to estimate depth from %s",
                regions.meta.get("filename", ""),
            )
        return None

    tgt_arr = read_regions(args.targets)
    access_arr = read_regions(args.access)
    bam_fname = autobin.midsize_file(args.bams)
    fields = autobin.do_autobin(
        bam_fname,
        args.method,
        tgt_arr,
        access_arr,
        args.bp_per_bin,
        args.target_min_size,
        args.target_max_size,
        args.antitarget_min_size,
        args.antitarget_max_size,
        args.fasta,
    )
    (_tgt_depth, tgt_bin_size), (_anti_depth, anti_bin_size) = fields

    # Create & write BED files
    target_out_arr = target.do_target(
        access_arr if args.method == "wgs" else tgt_arr,
        args.annotate,
        args.short_names,
        do_split=True,
        avg_size=tgt_bin_size,  # type: ignore[arg-type]
    )
    tgt_name_base = tgt_arr.sample_id if tgt_arr else core.fbase(bam_fname)
    target_bed = args.target_output_bed or tgt_name_base + ".target.bed"
    tabio.write(target_out_arr, target_bed, "bed4")
    if args.method == "hybrid" and anti_bin_size:
        # Build antitarget BED from the given targets
        anti_arr = antitarget.do_antitarget(
            target_out_arr,
            access=access_arr,
            avg_bin_size=anti_bin_size,
            min_bin_size=args.antitarget_min_size,
        )
    else:
        # No antitargets for wgs, amplicon
        anti_arr = _GA([])
    antitarget_bed = args.antitarget_output_bed or tgt_name_base + ".antitarget.bed"
    tabio.write(anti_arr, antitarget_bed, "bed4")

    # Print depths & bin sizes as a table on stdout
    labels = ("Target", "Antitarget")
    width = max(map(len, labels)) + 1
    print(" " * width, "Depth", "Bin size", sep="\t")
    for label, (depth, binsize) in zip(labels, fields, strict=True):
        if depth is not None:
            print((label + ":").ljust(width), format(depth, ".3f"), binsize, sep="\t")


P_autobin = AP_subparsers.add_parser("autobin", help=_cmd_autobin.__doc__)
P_autobin.add_argument(
    "bams",
    nargs="+",
    help="""Sample BAM or CRAM file(s), or bedGraph file(s) (.bed.gz with tabix index
            .tbi or .csi), to test for target coverage""",
)
add_fasta(P_autobin)
P_autobin.add_argument(
    "-m",
    "--method",
    choices=("hybrid", "amplicon", "wgs"),
    default="hybrid",
    help="""Sequencing protocol: hybridization capture ('hybrid'), targeted amplicon
            sequencing ('amplicon'), or whole genome sequencing ('wgs'). Determines
            whether and how to use antitarget bins. [Default: %(default)s]""",
)
P_autobin.add_argument(
    "-g",
    "--access",
    metavar="FILENAME",
    help="""Sequencing-accessible genomic regions, as output by the 'access' command.
            For bedGraph input, read depth is
            measured in these regions for 'wgs' (required) and outside the targets
            for the 'hybrid' antitarget bin size.""",
)
P_autobin.add_argument(
    "-t",
    "--targets",
    help="""Potentially targeted genomic regions, e.g. all possible exons for the
            reference genome. Format: BED, interval list, etc.""",
)
P_autobin.add_argument(
    "-b",
    "--bp-per-bin",
    type=float,
    default=100000.0,
    help="""Desired average number of sequencing read bases mapped to each bin.
            [Default: %(default)s]""",
)

P_autobin.add_argument(
    "--target-max-size",
    metavar="BASES",
    type=int,
    default=20000,
    help="Maximum size of target bins. [Default: %(default)s]",
)
P_autobin.add_argument(
    "--target-min-size",
    metavar="BASES",
    type=int,
    default=20,
    help="Minimum size of target bins. [Default: %(default)s]",
)
P_autobin.add_argument(
    "--antitarget-max-size",
    metavar="BASES",
    type=int,
    default=500000,
    help="Maximum size of antitarget bins. [Default: %(default)s]",
)
P_autobin.add_argument(
    "--antitarget-min-size",
    metavar="BASES",
    type=int,
    default=500,
    help="Minimum size of antitarget bins. [Default: %(default)s]",
)

P_autobin.add_argument(
    "--annotate",
    metavar="FILENAME",
    help="""Use gene models from this file to assign names to the target regions.
            Format: UCSC refGene.txt, refFlat.txt or ensFlat.txt (preferred), or
            BED, interval list, GFF, or similar.""",
)
P_autobin.add_argument(
    "--short-names",
    action="store_true",
    help="Reduce multi-accession bait labels to be short and consistent.",
)
P_autobin.add_argument(
    "--target-output-bed",
    metavar="FILENAME",
    help="Filename for target BED output. If not specified, constructed from the input file basename.",
)
P_autobin.add_argument(
    "--antitarget-output-bed",
    metavar="FILENAME",
    help="Filename for antitarget BED output. If not specified, constructed from the input file basename.",
)
# Option: --dry-run to not write BED files?
P_autobin.set_defaults(func=_cmd_autobin)


# coverage --------------------------------------------------------------------

do_coverage = public(coverage.do_coverage)


def _cmd_coverage(args: argparse.Namespace) -> None:
    """Calculate coverage in the given regions from BAM/CRAM read depths or bedGraph."""
    pset = coverage.do_coverage(
        args.interval,
        args.bam_or_bg_file,
        args.count,
        args.min_mapq,
        args.processes,
        args.fasta,
        no_overlap=args.no_overlap,
        zero_coverage_floor=args.zero_coverage_floor,
    )
    if not args.output:
        # Create an informative but unique name for the coverage output file
        bambase = core.fbase(args.bam_or_bg_file)
        bedbase = core.fbase(args.interval)
        tgtbase = (
            "antitargetcoverage" if "anti" in bedbase.lower() else "targetcoverage"
        )
        args.output = f"{bambase}.{tgtbase}.cnn"
        if os.path.exists(args.output):
            args.output = f"{bambase}.{bedbase}.cnn"
    core.ensure_path(args.output)
    tabio.write(pset, args.output)


P_coverage = AP_subparsers.add_parser("coverage", help=_cmd_coverage.__doc__)
P_coverage.add_argument(
    "bam_or_bg_file",
    metavar="input_file",
    help="""Mapped sequence reads (.bam or .cram) or pre-computed per-base depth
            (bedGraph .bed.gz with tabix index .tbi or .csi)""",
)
P_coverage.add_argument("interval", help="Intervals (.bed or .list)")
add_fasta(P_coverage)
P_coverage.add_argument(
    "-c",
    "--count",
    action="store_true",
    help="""Get read depths by counting the bases that each read aligns within each
            bin, instead of using a samtools pileup.""",
)
add_min_mapq(P_coverage)
add_no_overlap(P_coverage)
add_zero_coverage_floor(P_coverage)
P_coverage.add_argument(
    "-o", "--output", metavar="FILENAME", help="""Output file name."""
)
add_processes(P_coverage)
P_coverage.set_defaults(func=_cmd_coverage)


# reference -------------------------------------------------------------------

do_reference = public(reference.do_reference)
do_reference_flat = public(reference.do_reference_flat)


def _cmd_reference(args: argparse.Namespace) -> None:
    """Compile a coverage reference from the given files (normal samples)."""
    usage_err_msg = "Give .cnn samples OR targets and (optionally) antitargets."
    if args.targets:
        # Flat reference
        assert not args.references, usage_err_msg
        ref_probes = reference.do_reference_flat(
            args.targets, args.antitargets, args.fasta, args.male_reference
        )
    elif args.references:
        # Pooled reference
        assert not args.targets and not args.antitargets, usage_err_msg
        filenames: list[str] = []
        for path in args.references:
            if os.path.isdir(path):
                filenames.extend(
                    os.path.join(path, f)
                    for f in os.listdir(path)
                    if f.endswith("targetcoverage.cnn")
                )
            else:
                filenames.append(path)
        targets = [f for f in filenames if "antitarget" not in f]
        antitargets = [f for f in filenames if "antitarget" in f]
        logging.info(
            "Number of target and antitarget files: %d, %d",
            len(targets),
            len(antitargets),
        )
        female_samples = (
            (args.sample_sex.lower() not in ["y", "m", "male"])
            if args.sample_sex
            else None
        )
        ref_probes = reference.do_reference(
            targets,
            antitargets,
            args.fasta,
            args.male_reference,
            args.diploid_parx_genome,
            female_samples,
            args.do_gc,
            args.do_edge,
            args.do_rmask,
            args.cluster,
            args.min_cluster_size,
            args.cluster_method,
            bias_smoother=args.bias_smoother,
            smoothing_window_fraction=args.smoothing_window_fraction,
        )
    else:
        raise ValueError(usage_err_msg)

    ref_fname = args.output or "cnv_reference.cnn"
    core.ensure_path(ref_fname)
    tabio.write(ref_probes, ref_fname)


P_reference = AP_subparsers.add_parser("reference", help=_cmd_reference.__doc__)
P_reference.add_argument(
    "references",
    nargs="*",
    help="""Normal-sample target or antitarget .cnn files, or the directory that
            contains them.""",
)
add_fasta(P_reference)
P_reference.add_argument("-o", "--output", metavar="FILENAME", help="Output file name.")
P_reference.add_argument(
    "-c",
    "--cluster",
    action="store_true",
    help="""Calculate and store summary stats for clustered subsets of the normal
            samples with similar coverage profiles.""",
)
P_reference.add_argument(
    "--min-cluster-size",
    metavar="NUM",
    type=int,
    default=4,
    help="""Minimum cluster size to keep in reference profiles. [Default: %(default)s]""",
)
P_reference.add_argument(
    "--cluster-method",
    choices=("hierarchical", "kmedoids"),
    default="hierarchical",
    help="""Clustering algorithm for grouping normal samples.
            [Default: %(default)s]""",
)
add_sample_sex(P_reference)
P_reference.add_argument(
    "-y",
    "--male-reference",
    "--haploid-x-reference",
    action="store_true",
    help="""Create a male reference: shift female samples' chrX log-coverage by -1, so
            the reference chrX average is -1. Otherwise, shift male samples' chrX by +1,
            so the reference chrX average is 0.""",
)
add_diploid_parx_genome(P_reference)

P_reference_flat = P_reference.add_argument_group(
    'To construct a generic, "flat" copy number reference with neutral '
    "expected coverage"
)
P_reference_flat.add_argument(
    "-t", "--targets", help="Target intervals (.bed or .list)"
)
P_reference_flat.add_argument(
    "-a", "--antitargets", help="Antitarget intervals (.bed or .list)"
)

P_reference_bias = P_reference.add_argument_group(
    "To disable specific automatic bias corrections"
)
P_reference_bias.add_argument(
    "--no-gc", dest="do_gc", action="store_false", help="Skip GC correction."
)
P_reference_bias.add_argument(
    "--no-edge",
    dest="do_edge",
    action="store_false",
    help="Skip edge-effect correction.",
)
P_reference_bias.add_argument(
    "--no-rmask",
    dest="do_rmask",
    action="store_false",
    help="Skip RepeatMasker correction.",
)
P_reference_bias.add_argument(
    "--bias-smoother",
    choices=("median", "loess"),
    default="median",
    help=(
        "Smoother used for trait-based bias correction. 'median' is the "
        "historical default; 'loess' (locally weighted regression) retains "
        "the trend slope at the boundaries of the sort axis rather than "
        "plateauing at the extremes, addressing the under-correction "
        "described in GitHub issue #1028. Default: median."
    ),
)
add_smoothing_window_fraction(P_reference_bias)
P_reference.set_defaults(func=_cmd_reference)


# fix -------------------------------------------------------------------------

do_fix = public(fix.do_fix)


def _cmd_fix(args: argparse.Namespace) -> None:
    """Combine target and antitarget coverages and correct for biases.

    Adjust raw coverage data according to the given reference, correct potential
    biases and re-center.
    """
    # Resolve the reference from -r/--reference (preferred) or the legacy
    # positional. The positional is deprecated and will be removed in CNVkit 1.0.
    if args.reference is not None and args.reference_arg is not None:
        sys.exit(
            "Specify the reference once: either with -r/--reference or as the "
            "positional argument, not both.\n(See: cnvkit.py fix -h)"
        )
    reference_fname = (
        args.reference if args.reference is not None else args.reference_arg
    )
    if reference_fname is None:
        sys.exit(
            "No reference specified. Provide one with -r/--reference, e.g.\n"
            "    cnvkit.py fix Sample.targetcoverage.cnn -r reference.cnn\n"
            "(See: cnvkit.py fix -h)"
        )
    if args.reference_arg is not None:
        # DeprecationWarning is silent under CPython's default filters when
        # raised from a library module, so routine pipeline runs stay quiet; it
        # surfaces for anyone who opts in (python -W, PYTHONWARNINGS, pytest/CI).
        warnings.warn(
            "Passing the reference to `cnvkit.py fix` as a positional argument "
            "is deprecated and will be removed in CNVkit 1.0; use -r/--reference "
            "instead.",
            DeprecationWarning,
            stacklevel=2,
        )
    # Verify that target and antitarget are from the same sample
    tgt_raw = read_cna(args.target, sample_id=args.sample_id)
    if args.antitarget is not None:
        anti_raw = read_cna(args.antitarget, sample_id=args.sample_id)
    else:
        # WGS/amplicon samples may have no antitarget bins; do_fix tolerates an
        # empty antitarget array (the established blank-CNA idiom, cf. batch.py).
        anti_raw = _CNA([])
    if len(anti_raw) and tgt_raw.sample_id != anti_raw.sample_id:
        raise ValueError(
            "Sample IDs do not match: "
            + f"'{tgt_raw.sample_id}' (target) vs. '{anti_raw.sample_id}' (antitarget)"
        )
    target_table = fix.do_fix(
        tgt_raw,
        anti_raw,
        read_cna(reference_fname),
        args.diploid_parx_genome,
        args.do_gc,
        args.do_edge,
        args.do_rmask,
        args.cluster,
        args.smoothing_window_fraction,
        bias_smoother=args.bias_smoother,
    )
    tabio.write(target_table, args.output or tgt_raw.sample_id + ".cnr")


P_fix = AP_subparsers.add_parser("fix", help=_cmd_fix.__doc__)
P_fix.add_argument("target", help="Target coverage file (.targetcoverage.cnn).")
P_fix.add_argument(
    "antitarget",
    nargs="?",
    default=None,
    help="Antitarget coverage file (.antitargetcoverage.cnn). "
    "Omit for WGS/amplicon samples with no antitarget bins.",
)
P_fix.add_argument(
    "reference_arg",
    metavar="reference",
    nargs="?",
    default=None,
    help="Reference coverage (.cnn). Deprecated positional form; prefer "
    "-r/--reference. Will be removed in CNVkit 1.0.",
)
P_fix.add_argument(
    "-r",
    "--reference",
    default=None,
    help="Reference coverage (.cnn). Preferred over the positional form.",
)
P_fix.add_argument(
    "-c",
    "--cluster",
    action="store_true",
    help="""Compare and use cluster-specific values present in the reference profile.
            (Requires that the reference profile was built with the --cluster
            option.)""",
)
P_fix.add_argument(
    "-i",
    "--sample-id",
    help="Sample ID for target/antitarget files. Otherwise inferred from file names.",
)
P_fix.add_argument(
    "--no-gc", dest="do_gc", action="store_false", help="Skip GC correction."
)
P_fix.add_argument(
    "--no-edge",
    dest="do_edge",
    action="store_false",
    help="Skip edge-effect correction.",
)
P_fix.add_argument(
    "--no-rmask",
    dest="do_rmask",
    action="store_false",
    help="Skip RepeatMasker correction.",
)
P_fix.add_argument(
    "--bias-smoother",
    choices=("median", "loess"),
    default="median",
    help=(
        "Smoother used for trait-based bias correction (see --no-gc, --no-edge, "
        "--no-rmask). 'median' is the historical default; 'loess' (locally "
        "weighted regression) retains the trend slope at the boundaries of the "
        "sort axis rather than plateauing at the extremes, addressing the "
        "under-correction described in GitHub issue #1028. Default: median."
    ),
)
P_fix.add_argument("-o", "--output", metavar="FILENAME", help="Output file name.")
add_diploid_parx_genome(P_fix)
add_smoothing_window_fraction(P_fix)
P_fix.set_defaults(func=_cmd_fix)


# segment ---------------------------------------------------------------------

do_segmentation = public(segmentation.do_segmentation)


def _cmd_segment(args: argparse.Namespace) -> None:
    """Infer copy number segments from the given coverage table."""
    cnarr = read_cna(args.filename)
    variants = load_het_snps(
        args.vcf,
        args.sample_id,
        args.normal_id,
        args.min_variant_depth,
        args.zygosity_freq,
    )
    results = segmentation.do_segmentation(
        cnarr,
        args.method,
        args.diploid_parx_genome,
        args.threshold,
        variants=variants,
        skip_low=args.drop_low_coverage,
        skip_outliers=args.drop_outliers,
        save_dataframe=bool(args.dataframe),
        rscript_path=args.rscript_path,
        processes=args.processes,
        smooth_cbs=args.smooth_cbs,
        centromere_genome=args.centromere_genome,
    )

    if args.dataframe:
        segments, dframe = results
        with open(args.dataframe, "w") as handle:
            handle.write(dframe)
        logging.info("Wrote %s", args.dataframe)
    else:
        segments = results
    tabio.write(segments, args.output or segments.sample_id + ".cns")
    if args.purity_output:
        purity_results = segments.meta.get("purity_results")
        if purity_results is None:
            logging.warning(
                "Not writing --purity-output %s: segmentation with method %r "
                "made no purity/ploidy estimate.",
                args.purity_output,
                args.method,
            )
        else:
            # Written to 6 significant digits, like the 'purity' command's
            # output. At full precision, floating-point residue in the grid can
            # put a purity just above 1 (1.0000000000000002), which
            # 'call --purity-file' rejects.
            write_dataframe(args.purity_output, purity_results)
            logging.info("Wrote purity/ploidy estimates to %s", args.purity_output)


P_segment = AP_subparsers.add_parser("segment", help=_cmd_segment.__doc__)
P_segment.add_argument(
    "filename", help="Bin-level log2 ratios (.cnr file), as produced by 'fix'."
)
P_segment.add_argument(
    "-o",
    "--output",
    metavar="FILENAME",
    help="Output table file name (CNR-like table of segments, .cns).",
)
P_segment.add_argument(
    "-d",
    "--dataframe",
    help="""File name to save the raw R dataframe emitted by CBS. (Useful
            for debugging.)""",
)
P_segment.add_argument(
    "-m",
    "--method",
    choices=segmentation.SEGMENT_METHODS,
    default="cbs",
    help="""Segmentation method (see docs), or 'none' for chromosome arm-level averages
            as segments. [Default: %(default)s]""",
)
P_segment.add_argument(
    "-t",
    "--threshold",
    type=float,
    help="""Method-specific sensitivity parameter for segmentation. For 'cbs', it
            is the significance level (alpha) of DNAcopy's test for accepting a
            breakpoint, and for 'haar', the false discovery rate (q-value); for
            both, smaller values yield fewer, larger segments. CBS output often
            changes little at values below 0.01. For the HMM methods, it is the
            width in bins of the smoothing window applied to log2 ratios, an
            integer of at least 2. This option is unrelated to the log2 ratio
            cutoffs of 'call --thresholds'. [Default: 0.0001 for 'cbs' and
            'haar'; estimated from the data for the HMM methods]""",
)
P_segment.add_argument(
    "--drop-low-coverage",
    action="store_true",
    help="""Drop very-low-coverage bins before segmentation to avoid false-positive
            deletions in poor-quality tumor samples.""",
)
P_segment.add_argument(
    "--drop-outliers",
    metavar="FACTOR",
    type=float,
    default=10,
    help="""Drop outlier bins more than this many multiples of the 95th quantile away
            from the average within a rolling window. Set to 0 for no outlier filtering.
            [Default: %(default)g]""",
)
P_segment.add_argument(
    "--rscript-path",
    metavar="PATH",
    default="Rscript",
    help="""Path to the Rscript executable to use for running R code. Use this option
            to specify a non-default R installation. [Default: %(default)s]""",
)
add_processes(P_segment)
P_segment.add_argument(
    "--smooth-cbs",
    action="store_true",
    help="""Perform an additional smoothing before CBS segmentation, which in some cases
            may increase the sensitivity. Used only for CBS method.""",
)
P_segment.add_argument(
    "--purity-output",
    metavar="FILENAME",
    help="""Output file for the purity/ploidy grid search (TSV). Columns:
            purity, ploidy, score. Rows are sorted best first, and 'call
            --purity-file' reads the first row. Only the 'hmm' and 'hmm-tumor'
            methods estimate purity and ploidy.""",
)
add_diploid_parx_genome(P_segment)
add_centromere_genome(P_segment)

P_segment_vcf = P_segment.add_argument_group(
    "To additionally segment SNP b-allele frequencies"
)
P_segment_vcf.add_argument(
    "-v",
    "--vcf",
    metavar="FILENAME",
    help="""VCF file name containing variants for segmentation by allele
            frequencies.""",
)
P_segment_vcf.add_argument(
    "-i",
    "--sample-id",
    help="""Specify the name of the sample in the VCF (-v/--vcf) to use for b-allele
            frequency extraction.""",
)
add_snp_vcf_args(P_segment_vcf)

P_segment.set_defaults(func=_cmd_segment)


# call ------------------------------------------------------------------------

do_call = public(call.do_call)


def _cmd_call(args: argparse.Namespace) -> None:
    """Call copy number variants from segmented log2 ratios."""
    tumor_ploidy = None
    if args.purity_file:
        args.purity, tumor_ploidy = purity.read_purity_tsv(args.purity_file)
        logging.info(
            "Using purity %.4f and tumor ploidy %g from %s",
            args.purity,
            tumor_ploidy,
            args.purity_file,
        )

    cnarr = read_cna(args.filename)
    if args.center_at:
        logging.info("Shifting log2 ratios by %f", -args.center_at)
        cnarr.shift_log2(-args.center_at)
    elif args.center:
        cnarr.center_all(
            args.center,
            skip_low=args.drop_low_coverage,
            verbose=True,
            diploid_parx_genome=args.diploid_parx_genome,
        )

    varr = load_het_snps(
        args.vcf,
        args.sample_id,
        args.normal_id,
        args.min_variant_depth,
        args.zygosity_freq,
    )
    # Resolve per-sample sex unconditionally so the VCF het-density confirmer
    # (#341) and the audit log line ("Treating sample X as ...") apply
    # uniformly, not only on the purity-rescaled path. The threshold method
    # needs it, too, to call chrX in a male with a diploid X reference.
    is_sample_female = verify_sample_sex(
        cnarr,
        args.sample_sex,
        args.male_reference,
        args.diploid_parx_genome,
        variants=varr,
    )
    cnarr = call.do_call(
        cnarr,
        varr,
        args.method,
        args.ploidy,
        args.purity,
        args.male_reference,
        is_sample_female,  # type: ignore[arg-type]
        args.diploid_parx_genome,
        args.filters,
        args.merges,
        args.thresholds,
        tumor_ploidy,
    )
    tabio.write(cnarr, args.output or cnarr.sample_id + ".call.cns")


def csvstring(text):
    return tuple(map(float, text.split(",")))


def purity_value(text: str) -> float:
    """Argparse type: tumor purity/cellularity, must be in (0, 1]."""
    value = float(text)
    if not 0.0 < value <= 1.0:
        raise argparse.ArgumentTypeError(f"purity must be in (0, 1], got {value}")
    return value


def ploidy_value(text: str) -> float:
    """Argparse type: sample ploidy, must be >= 1."""
    value = float(text)
    if value < 1:
        raise argparse.ArgumentTypeError(f"ploidy must be >= 1, got {value}")
    return value


P_call = AP_subparsers.add_parser("call", help=_cmd_call.__doc__)
P_call.add_argument("filename", help="Copy ratios (.cnr or .cns).")
P_call.add_argument(
    "--center",
    nargs="?",
    const="median",
    choices=("mean", "median", "mode", "biweight"),
    help="""Re-center the log2 ratio values using this estimator of the center or
            average value. ('median' if no argument given.)""",
)
P_call.add_argument(
    "--center-at",
    type=float,
    help="""Subtract a constant number from all log2 ratios. For "manual" re-centering,
            in case the --center option gives unsatisfactory results.""",
)
P_call.add_argument(
    "--filter",
    action="append",
    default=[],
    dest="filters",
    choices=(
        "ampdel",
        "cn",
        "ci",
        "sem",
    ),
    help="""Merge or drop segments that do not support a copy number change.
            'ci' and 'sem' call segments as copy-neutral if their confidence
            interval includes the neutral log2 ratio, and merge them if they are
            adjacent, except segments called as 0 copies. The log2 ratios are not
            set to neutral. 'cn' merges adjacent segments with copy-neutral CN
            (expected ploidy). 'ampdel' keeps only segments with 0 copies or with
            5 or more.""",
)
P_call.add_argument(
    "--merge",
    action="append",
    default=[],
    dest="merges",
    choices=(
        "bic",
        "cn",
    ),
    help="""Merge over-segmented adjacent segments. 'bic' uses the Bayesian
            Information Criterion on log2 values (pre-CN), but does not merge a
            segment called as 0 copies with one that is not. 'cn' merges any
            adjacent segments with the same integer copy number (post-CN).""",
)
P_call.add_argument(
    "-m",
    "--method",
    choices=("threshold", "clonal", "none"),
    default="threshold",
    help="""Calling method. [Default: %(default)s]""",
)
P_call.add_argument(
    "-t",
    "--thresholds",
    type=csvstring,
    help="""Hard thresholds for calling each integer copy number, separated by commas.
            Use the '=' sign on the command line, e.g.: -t=-1,0,1
            On chromosome X in a male sample with a diploid X reference, they are
            compared with the log2 ratio plus 1.
            [Default: -1.1,-0.25,0.2,0.7 at ploidy 1.9 to 2.1; at any other ploidy,
            round to the nearest integer copy number]""",
)
P_call.add_argument(
    "--ploidy",
    type=ploidy_value,
    default=2,
    help="""Ploidy of the normal cells, i.e. the neutral copy number of the
            autosomes. The tumor cells are assumed to have the same ploidy, unless
            --purity-file is used. [Default: %(default)g]""",
)
P_call.add_argument(
    "--purity",
    type=purity_value,
    help="Estimated tumor cell fraction, a.k.a. purity or cellularity.",
)
P_call.add_argument(
    "--purity-file",
    metavar="FILENAME",
    help="""Tab-separated file with the columns 'purity' and 'ploidy'
            (e.g. output of the 'purity' command or of 'segment
            --purity-output'). Uses values from the first data row. The purity
            overrides --purity. The ploidy is that of the tumor cells only;
            the normal cells have the ploidy given by --ploidy.""",
)
P_call.add_argument(
    "--drop-low-coverage",
    action="store_true",
    help="""Ignore very-low-coverage rows when calculating the center for --center.
            The rows remain in the output.""",
)
add_sample_sex(P_call)
add_haploid_x_reference(P_call)
P_call.add_argument(
    "-o",
    "--output",
    metavar="FILENAME",
    help="Output table file name (CNR-like table of segments, .cns).",
)

P_call_vcf = P_call.add_argument_group(
    "To additionally process SNP b-allele frequencies for allelic copy number"
)
P_call_vcf.add_argument(
    "-v",
    "--vcf",
    metavar="FILENAME",
    help="""VCF file name containing variants for calculation of b-allele
            frequencies.""",
)
P_call_vcf.add_argument(
    "-i",
    "--sample-id",
    help="""Name of the sample in the VCF (-v/--vcf) to use for b-allele
            frequency extraction.""",
)
add_snp_vcf_args(P_call_vcf)
add_diploid_parx_genome(P_call)
P_call.set_defaults(func=_cmd_call)


# _____________________________________________________________________________
# Plots and graphics

# diagram ---------------------------------------------------------------------


def _cmd_diagram(args: argparse.Namespace) -> None:
    """Draw copy number (log2 coverages, segments) on chromosomes as a diagram.

    If both the raw probes and segments are given, show them side-by-side on
    each chromosome (segments on the left side, probes on the right side).
    """
    if not args.filename and not args.segment:
        raise ValueError(
            "Must specify a filename as an argument or with "
            "the '-s' option, or both. You did neither."
        )

    # Directional thresholds (--threshold-low/--threshold-high) are mutually
    # exclusive with the symmetric -t/--threshold. -t defaults to None so an
    # explicit value can be distinguished from the documented 0.5 default.
    threshold = args.threshold if args.threshold is not None else 0.5
    if args.threshold_low is not None or args.threshold_high is not None:
        if args.threshold is not None:
            raise ValueError(
                "-t/--threshold (symmetric) is mutually exclusive with the "
                "directional --threshold-low/--threshold-high options."
            )
        # Directional bounds drive labeling; the symmetric `threshold` is unused.
        threshold_low = args.threshold_low
        threshold_high = args.threshold_high
    else:
        threshold_low = threshold_high = None
    gene_names = _split_gene_names(args.gene)

    cnarr = read_cna(args.filename) if args.filename else None
    segarr = read_cna(args.segment) if args.segment else None
    if args.adjust_xy:
        assert cnarr is not None or segarr is not None
        is_sample_female = verify_sample_sex(
            cnarr or segarr,  # type: ignore[arg-type]
            args.sample_sex,
            args.male_reference,
            args.diploid_parx_genome,
        )
        if cnarr:
            cnarr = cnarr.shift_xx(
                args.male_reference, is_sample_female, args.diploid_parx_genome
            )
        if segarr:
            segarr = segarr.shift_xx(
                args.male_reference, is_sample_female, args.diploid_parx_genome
            )
    outfname = diagram.create_diagram(
        cnarr,  # type: ignore[arg-type]
        segarr,  # type: ignore[arg-type]
        threshold,
        args.min_probes,
        args.output,
        args.chromosome,
        args.title,
        args.show_labels,
        threshold_low=threshold_low,
        threshold_high=threshold_high,
        gene_names=gene_names,
        squash_genes=args.squash_genes,
    )
    logging.info("Wrote %s", outfname)


def _split_gene_names(gene: str | None) -> list[str] | None:
    """Split the --gene value (comma-separated) into a list of gene names."""
    if not gene:
        return None
    names = [name.strip() for name in gene.split(",") if name.strip()]
    return names or None


P_diagram = AP_subparsers.add_parser("diagram", help=_cmd_diagram.__doc__)
P_diagram.add_argument(
    "filename",
    nargs="?",
    help="""Processed coverage data file (*.cnr), the output of the 'fix'
            sub-command.""",
)
P_diagram.add_argument(
    "-s",
    "--segment",
    help="Segmentation calls (.cns), the output of the 'segment' command.",
)
P_diagram.add_argument(
    "-c",
    "--chromosome",
    help="""Chromosome to display, e.g. 'chr1' (no chromosomal range allowed)""",
)
P_diagram.add_argument(
    "-t",
    "--threshold",
    type=float,
    default=None,
    help="""Symmetric copy number change threshold to label genes: label when
            abs(log2) is at or above this value. [Default: 0.5]""",
)
P_diagram.add_argument(
    "--threshold-high",
    type=float,
    metavar="LOG2",
    help="""Label only gain segments with log2 ratio at or above this value.
            Directional; mutually exclusive with -t/--threshold.""",
)
P_diagram.add_argument(
    "--threshold-low",
    type=float,
    metavar="LOG2",
    help="""Label only loss segments with log2 ratio at or below this value
            (typically negative). Directional; mutually exclusive with
            -t/--threshold.""",
)
P_diagram.add_argument(
    "--gene",
    metavar="GENE",
    help="""Name of gene or genes (comma-separated) to label, among those passing
            the threshold. Restricts diagram's default behavior of labeling every
            gene that meets the threshold. (Note: -g is the deprecated alias for
            --sample-sex, so --gene has no short form here, unlike scatter.)""",
)
P_diagram.add_argument(
    "-m",
    "--min-probes",
    type=int,
    default=3,
    help="""Minimum number of covered probes to label a gene. [Default: %(default)d]""",
)
add_haploid_x_reference(P_diagram)
add_sample_sex(P_diagram)
P_diagram.add_argument(
    "--no-shift-xy",
    dest="adjust_xy",
    action="store_false",
    help="Don't adjust the X and Y chromosomes according to sample sex.",
)
P_diagram.add_argument(
    "-o", "--output", metavar="FILENAME", help="Output PDF file name."
)
P_diagram_aes = P_diagram.add_argument_group("Plot aesthetics")
P_diagram_aes.add_argument(
    "--title", help="Plot title. [Default: sample ID, from filename or -i]"
)
P_diagram_aes.add_argument(
    "--no-gene-labels",
    dest="show_labels",
    action="store_false",
    help="""Disable gene_name labels on plot (useful when a lot of CNV were called).""",
)
P_diagram_aes.add_argument(
    "--squash-genes",
    dest="squash_genes",
    action="store_true",
    default=True,
    help="""Draw the bin-level half of each chromosome one feature per gene,
            and one feature per drawn point everywhere the bins are not named.
            [Default]""",
)
P_diagram_aes.add_argument(
    "--no-squash-genes",
    dest="squash_genes",
    action="store_false",
    help="""Draw one feature per bin instead. Legible only where a chromosome
            carries few enough bins to tell apart, e.g. a small genome or a
            short contig; on a panel or exome the bins overdraw each other.""",
)
add_diploid_parx_genome(P_diagram)
P_diagram.set_defaults(func=_cmd_diagram)


# scatter ---------------------------------------------------------------------

do_scatter = public(scatter.do_scatter)


def _cmd_scatter(args: argparse.Namespace) -> None:
    """Plot probe log2 coverages and segmentation calls together."""
    cnarr = read_cna(args.filename, sample_id=args.sample_id) if args.filename else None
    segarr = read_cna(args.segment, sample_id=args.sample_id) if args.segment else None
    # --show-snvs selects which SNV subsets to surface. The default ``het``
    # path goes through load_het_snps so the result is byte-identical to
    # historical scatter behavior. The other modes load LOH-evidence
    # (tumor-homozygous) and/or somatic loci as separate overlays (#290).
    show_snvs = args.show_snvs
    loh_varr = None
    som_varr = None
    if args.vcf and show_snvs != "het":
        include_loh = show_snvs in ("with-loh", "all")
        include_somatic = show_snvs in ("with-somatic", "all")
        varr, loh_varr, som_varr = cmdutil.load_snp_subsets(
            args.vcf,
            args.sample_id,
            args.normal_id,
            args.min_variant_depth,
            args.zygosity_freq,
            include_loh=include_loh,
            include_somatic=include_somatic,
        )
    else:
        varr = load_het_snps(
            args.vcf,
            args.sample_id,
            args.normal_id,
            args.min_variant_depth,
            args.zygosity_freq,
        )
    scatter_opts = {
        k: v
        for k, v in (
            ("do_trend", args.trend),
            ("by_bin", args.by_bin),
            ("window_width", args.width),
            ("y_min", args.y_min),
            ("y_max", args.y_max),
            ("fig_size", args.fig_size),
            ("antitarget_marker", args.antitarget_marker),
            ("segment_color", args.segment_color),
            ("loh_variants", loh_varr),
            ("somatic_variants", som_varr),
        )
        if v is not None
    }

    if args.range_list:
        with PdfPages(args.output) as pdf_out:
            for region in tabio.read_auto(args.range_list).coords():
                try:
                    if args.title is not None:
                        scatter_opts["title"] = f"{args.title} {region.chromosome}"
                    scatter.do_scatter(
                        cnarr,  # type: ignore[arg-type]
                        segarr,
                        varr,  # type: ignore[arg-type]
                        show_range=region,
                        **scatter_opts,  # type: ignore[arg-type]
                    )
                except ValueError as exc:
                    # Probably no bins in the selected region
                    logging.warning("Not plotting region %r: %s", to_label(region), exc)
                pdf_out.savefig()
                pyplot.close()
    else:
        if args.title is not None:
            scatter_opts["title"] = args.title
        scatter.do_scatter(
            cnarr,  # type: ignore[arg-type]
            segarr,
            varr,  # type: ignore[arg-type]
            args.chromosome,
            args.gene,
            **scatter_opts,  # type: ignore[arg-type]
        )
        if args.output:
            oformat = os.path.splitext(args.output)[-1].removeprefix(".")
            pyplot.savefig(args.output, format=oformat, bbox_inches="tight")
            logging.info("Wrote %s", args.output)
        else:
            pyplot.show()


P_scatter = AP_subparsers.add_parser("scatter", help=_cmd_scatter.__doc__)
P_scatter.add_argument(
    "filename",
    nargs="?",
    help="""Processed bin-level copy ratios (*.cnr), the output of the 'fix'
            sub-command.""",
)
P_scatter.add_argument(
    "-s",
    "--segment",
    metavar="FILENAME",
    help="Segmentation calls (.cns), the output of the 'segment' command.",
)
P_scatter.add_argument(
    "-c",
    "--chromosome",
    metavar="RANGE",
    help="""Chromosome or chromosomal range, e.g. 'chr1' or 'chr1:2333000-2444000', to
            display. If a range is given, all targeted genes in this range will be
            shown, unless -g/--gene is also given.""",
)
P_scatter.add_argument(
    "-g", "--gene", help="Name of gene or genes (comma-separated) to display."
)
P_scatter.add_argument(
    "-l",
    "--range-list",
    help="""File listing the chromosomal ranges to display, as BED, interval list or
            'chr:start-end' text. Creates focal plots similar to -c/--chromosome for
            each listed region, combined into a multi-page PDF.  The output filename
            must also be specified (-o/--output).""",
)
P_scatter.add_argument(
    "-w",
    "--width",
    type=float,
    default=1e6,
    help="""Width of margin to show around the selected gene(s) (-g/--gene) or small
            chromosomal region (-c/--chromosome). [Default: %(default)d]""",
)
P_scatter.add_argument(
    "-o", "--output", metavar="FILENAME", help="Output PDF file name."
)

P_scatter_aes = P_scatter.add_argument_group("Plot aesthetics")
P_scatter_aes.add_argument(
    "-a",
    "--antitarget-marker",
    metavar="CHARACTER",
    dest="antitarget_marker",
    default=None,
    help="""Plot antitargets using this symbol when plotting in a selected chromosomal
            region (-g/--gene or -c/--chromosome). [Default: same as targets]""",
)
P_scatter_aes.add_argument(
    "--by-bin",
    action="store_true",
    help="""Plot data x-coordinates by bin indices instead of genomic coordinates. All
            bins will be shown with equal width, no blank regions will be shown, and
            x-axis values indicate bin number (within chromosome) instead of genomic
            position.""",
)
P_scatter_aes.add_argument(
    "--segment-color",
    default=scatter.SEG_COLOR,
    help="""Plot segment lines in this color. Value can be any string accepted by
            matplotlib, e.g. 'red' or '#CC0000'.""",
)
P_scatter_aes.add_argument(
    "--title", help="Plot title. [Default: sample ID, from filename or -i]"
)
P_scatter_aes.add_argument(
    "-t",
    "--trend",
    action="store_true",
    help="Draw a smoothed local trendline on the scatter plot.",
)
P_scatter_aes.add_argument("--y-max", type=float, help="y-axis upper limit.")
P_scatter_aes.add_argument("--y-min", type=float, help="y-axis lower limit.")
P_scatter_aes.add_argument(
    "--fig-size",
    nargs=2,
    metavar=("WIDTH", "HEIGHT"),
    type=float,
    help="""Width and height of the plot in inches. [Default: Pre-defined in Matplotlib
            'rcParams' variable (most of the time: '6.4 4.8')]""",
)

P_scatter_vcf = P_scatter.add_argument_group("To plot SNP b-allele frequencies")
P_scatter_vcf.add_argument(
    "-v",
    "--vcf",
    metavar="FILENAME",
    help="""VCF file name containing variants to plot for SNV b-allele frequencies.""",
)
P_scatter_vcf.add_argument(
    "-i",
    "--sample-id",
    help="""Name of the sample in the VCF to use for b-allele frequency extraction and
            as the default plot title.""",
)
P_scatter_vcf.add_argument(
    "--show-snvs",
    choices=("het", "with-loh", "with-somatic", "all"),
    default="het",
    help="""Which SNV subsets to plot in the VAF panel. ``het`` (default) shows only
            heterozygous germline SNPs. ``with-loh`` overlays tumor-homozygous loci
            as LOH evidence; ``with-somatic`` overlays SOMATIC-flagged loci; ``all``
            overlays both. The median VAF of each segment is always calculated from
            the heterozygous SNPs only.""",
)
add_snp_vcf_args(P_scatter_vcf, short_min_depth=True)

P_scatter.set_defaults(func=_cmd_scatter)


# heatmap ---------------------------------------------------------------------

do_heatmap = public(heatmap.do_heatmap)


def _cmd_heatmap(args: argparse.Namespace) -> None:
    """Plot copy number for multiple samples as a heatmap."""
    cnarrs = []
    for fname in args.filenames:
        cnarr = read_cna(fname)
        if args.adjust_xy:
            is_sample_female = verify_sample_sex(
                cnarr, args.sample_sex, args.male_reference, args.diploid_parx_genome
            )
            cnarr = cnarr.shift_xx(
                args.male_reference,
                is_sample_female,  # type: ignore[arg-type]
                args.diploid_parx_genome,
            )
        cnarrs.append(cnarr)
    heatmap.do_heatmap(
        cnarrs,
        args.chromosome,
        args.desaturate,
        args.by_bin,
        args.delim_sampl,
        args.vertical,
        args.title,
    )
    if args.output:
        oformat = os.path.splitext(args.output)[-1].removeprefix(".")
        pyplot.savefig(args.output, format=oformat, bbox_inches="tight")
        logging.info("Wrote %s", args.output)
    else:
        pyplot.show()


P_heatmap = AP_subparsers.add_parser("heatmap", help=_cmd_heatmap.__doc__)
P_heatmap.add_argument(
    "filenames",
    nargs="+",
    help="Sample coverages as raw probes (.cnr) or segments (.cns).",
)
P_heatmap.add_argument(
    "-c",
    "--chromosome",
    help="""Chromosome (e.g. 'chr1') or chromosomal range (e.g. 'chr1:2333000-2444000')
            to display. If a range is given, all targeted genes in this range will be
            shown, unless '--gene'/'-g' is already given.""",
)
add_haploid_x_reference(P_heatmap)
add_sample_sex(P_heatmap)
P_heatmap.add_argument(
    "--no-shift-xy",
    dest="adjust_xy",
    action="store_false",
    help="Don't adjust the X and Y chromosomes according to sample sex.",
)
P_heatmap.add_argument(
    "-o", "--output", metavar="FILENAME", help="Output PDF file name."
)
# P_heatmap.add_argument('-g', '--gene',
#         help="Name of gene to display.")

P_heatmap_aes = P_heatmap.add_argument_group("Plot aesthetics")
P_heatmap_aes.add_argument(
    "-b",
    "--by-bin",
    action="store_true",
    help="""Plot data x-coordinates by bin indices instead of genomic coordinates. All
            bins will be shown with equal width, no blank regions will be shown, and
            x-axis values indicate bin number (within chromosome) instead of genomic
            position.""",
)
P_heatmap_aes.add_argument(
    "-d",
    "--desaturate",
    action="store_true",
    help="Tweak color saturation to focus on significant changes.",
)
P_heatmap_aes.add_argument(
    "-v",
    "--vertical",
    action="store_true",
    help="Plot heatmap with samples as X-axis (instead of Y-axis).",
)
P_heatmap_aes.add_argument(
    "--delimit-samples",
    action="store_true",
    dest="delim_sampl",
    help="Add an horizontal delimitation line between each sample.",
)
P_heatmap_aes.add_argument(
    "-t", "--title", help="Plot title. [Default: Range if provided, otherwise none]"
)
add_diploid_parx_genome(P_heatmap)
P_heatmap.set_defaults(func=_cmd_heatmap)


# _____________________________________________________________________________
# Tabular outputs

# breaks ----------------------------------------------------------------------

do_breaks = public(reports.do_breaks)


def _cmd_breaks(args: argparse.Namespace) -> None:
    """List the targeted genes in which a copy number breakpoint occurs."""
    cnarr = read_cna(args.filename)
    segarr = read_cna(args.segment)
    bpoints = do_breaks(cnarr, segarr, args.min_probes)
    logging.info("Found %d gene breakpoints", len(bpoints))
    write_dataframe(args.output, bpoints)


P_breaks = AP_subparsers.add_parser("breaks", help=_cmd_breaks.__doc__)
P_breaks.add_argument(
    "filename",
    help="""Processed sample coverage data file (*.cnr), the output of the 'fix'
            sub-command.""",
)
P_breaks.add_argument(
    "segment", help="Segmentation calls (.cns), the output of the 'segment' command)."
)
P_breaks.add_argument(
    "-m",
    "--min-probes",
    type=int,
    default=1,
    help="""Minimum number of within-gene probes on both sides of a breakpoint to report
            it. [Default: %(default)d]""",
)
P_breaks.add_argument(
    "-o", "--output", metavar="FILENAME", help="Output table file name."
)
P_breaks.set_defaults(func=_cmd_breaks)


# genemetrics/gainloss --------------------------------------------------------

do_genemetrics = public(reports.do_genemetrics)


def _cmd_genemetrics(args) -> None:
    """Identify targeted genes with copy number gain or loss."""
    if args.alpha and not 0.0 < args.alpha <= 1.0:
        raise RuntimeError("alpha must be between 0 and 1.")

    cnarr = read_cna(args.filename)
    segarr = read_cna(args.segment) if args.segment else None
    is_sample_female = verify_sample_sex(
        cnarr, args.sample_sex, args.male_reference, args.diploid_parx_genome
    )
    table = do_genemetrics(
        cnarr,
        segarr,
        args.threshold,
        args.min_probes,
        args.drop_low_coverage,
        args.male_reference,
        is_sample_female,
        args.diploid_parx_genome,
        args.location_stats,
        args.spread_stats,
        args.interval_stats,
        args.alpha,
        args.bootstrap,
        args.smooth_bootstrap,
    )
    logging.info("Found %d gene-level gains and losses", len(table))
    write_dataframe(args.output, table)


P_genemetrics = AP_subparsers.add_parser("genemetrics", help=_cmd_genemetrics.__doc__)
P_genemetrics.add_argument(
    "filename",
    help="""Processed sample coverage data file (*.cnr), the output of the 'fix'
            sub-command.""",
)
P_genemetrics.add_argument(
    "-s",
    "--segment",
    help="Segmentation calls (.cns), the output of the 'segment' command).",
)
P_genemetrics.add_argument(
    "-t",
    "--threshold",
    type=float,
    default=0.2,
    help="""Copy number change threshold to report a gene gain/loss.
            [Default: %(default)s]""",
)
P_genemetrics.add_argument(
    "-m",
    "--min-probes",
    type=int,
    default=3,
    help="""Minimum number of covered probes to report a gain/loss.
            [Default: %(default)d]""",
)
P_genemetrics.add_argument(
    "--drop-low-coverage",
    action="store_true",
    help="""Exclude very-low-coverage bins from each gene's optional
            statistics, and from its log2 value where no segments are given, to
            avoid false-positive deletions in poor-quality tumor samples.""",
)
add_haploid_x_reference(P_genemetrics)
add_sample_sex(P_genemetrics)
P_genemetrics.add_argument(
    "-o", "--output", metavar="FILENAME", help="Output table file name."
)
add_diploid_parx_genome(P_genemetrics)

P_genemetrics_stats = P_genemetrics.add_argument_group("Statistics available")
# Location statistics
P_genemetrics_stats.add_argument(
    "--mean",
    action="append_const",
    dest="location_stats",
    const="mean",
    help="Mean log2-ratio (unweighted).",
)
P_genemetrics_stats.add_argument(
    "--median",
    action="append_const",
    dest="location_stats",
    const="median",
    help="Median.",
)
P_genemetrics_stats.add_argument(
    "--mode",
    action="append_const",
    dest="location_stats",
    const="mode",
    help="Mode (i.e. peak density of log2 ratios).",
)
P_genemetrics_stats.add_argument(
    "--ttest",
    action="append_const",
    dest="location_stats",
    const="p_ttest",
    help="One-sample t-test of bin log2 ratios versus 0.0.",
)
# Dispersion statistics
P_genemetrics_stats.add_argument(
    "--stdev",
    action="append_const",
    dest="spread_stats",
    const="stdev",
    help="Standard deviation.",
)
P_genemetrics_stats.add_argument(
    "--sem",
    action="append_const",
    dest="spread_stats",
    const="sem",
    help="Standard error of the mean.",
)
P_genemetrics_stats.add_argument(
    "--mad",
    action="append_const",
    dest="spread_stats",
    const="mad",
    help="Median absolute deviation (standardized).",
)
P_genemetrics_stats.add_argument(
    "--mse",
    action="append_const",
    dest="spread_stats",
    const="mse",
    help="Mean squared error.",
)
P_genemetrics_stats.add_argument(
    "--iqr",
    action="append_const",
    dest="spread_stats",
    const="iqr",
    help="Inter-quartile range.",
)
P_genemetrics_stats.add_argument(
    "--bivar",
    action="append_const",
    dest="spread_stats",
    const="bivar",
    help="Tukey's biweight midvariance.",
)
# Interval statistics
P_genemetrics_stats.add_argument(
    "--ci",
    action="append_const",
    dest="interval_stats",
    const="ci",
    help="Confidence interval (by bootstrap).",
)
P_genemetrics_stats.add_argument(
    "--pi",
    action="append_const",
    dest="interval_stats",
    const="pi",
    help="Prediction interval.",
)
P_genemetrics_stats.add_argument(
    "-a",
    "--alpha",
    type=float,
    default=0.05,
    help="""Level to estimate confidence and prediction intervals; use with --ci and
            --pi. [Default: %(default)s]""",
)
P_genemetrics_stats.add_argument(
    "-b",
    "--bootstrap",
    type=int,
    default=100,
    help="""Number of bootstrap iterations to estimate confidence interval; use with
        --ci. [Default: %(default)d]""",
)
P_genemetrics_stats.add_argument(
    "--smooth-bootstrap",
    type=int,
    default=10,
    metavar="N",
    help="""Number of bins (probes) at or below which to use smoothed bootstrap
            for confidence interval estimation. Smoothed bootstrap adds Gaussian
            noise to improve CI accuracy for small genes/segments. Use with --ci.
            Set to 0 to disable. [Default: %(default)d]""",
)
P_genemetrics_stats.set_defaults(location_stats=[], spread_stats=[], interval_stats=[])
P_genemetrics.set_defaults(func=_cmd_genemetrics)

# Shims
AP_subparsers._name_parser_map["gainloss"] = P_genemetrics
do_gainloss = public(do_genemetrics)


# sex/gender ------------------------------------------------------------------


def _cmd_sex(args: argparse.Namespace) -> None:
    """Guess samples' sex from the relative coverage of chromosomes X and Y."""
    cnarrs = map(read_cna, args.filenames)
    table = do_sex(cnarrs, args.male_reference, args.diploid_parx_genome)
    write_dataframe(args.output, table, header=True)


@public
def do_sex(
    cnarrs: list[CopyNumArray],
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
) -> pd.DataFrame:
    """Guess samples' sex from the relative coverage of chromosomes X and Y.

    Parameters
    ----------
    cnarrs : list of CopyNumArray
        Copy number data for one or more samples.
    is_haploid_x_reference : bool
        Whether the reference sample is male (haploid X chromosome).
    diploid_parx_genome : str, optional
        Reference genome name for pseudo-autosomal region handling
        (e.g., 'grch37', 'grch38').

    Returns
    -------
    pd.DataFrame
        Table with columns: sample, sex, X_logratio, Y_logratio.
        Sex is inferred from X and Y chromosome coverage patterns.
    """

    def strsign(num) -> str:
        if num > 0:
            return "+%.3g" % num
        return "%.3g" % num

    def guess_and_format(cna):
        is_xy, stats = cna.compare_sex_chromosomes(
            is_haploid_x_reference, diploid_parx_genome
        )
        if is_xy is None:
            # Indeterminate -- e.g. an assembly with no chrX (#669). Report
            # 'Unknown' honestly rather than collapsing to the safe female
            # default at the reporting layer; consumers that need a concrete
            # bool still get one via `cnary.is_female_default`.
            sex = "Unknown"
        else:
            sex = "Male" if is_xy else "Female"
        return (
            cna.meta["filename"] or cna.sample_id,
            sex,
            strsign(stats["chrx_ratio"]) if stats else "NA",
            strsign(stats["chry_ratio"]) if stats else "NA",
        )

    rows = (guess_and_format(cna) for cna in cnarrs)
    columns = ["sample", "sex", "X_logratio", "Y_logratio"]
    return pd.DataFrame.from_records(rows, columns=columns)


P_sex = AP_subparsers.add_parser("sex", help=_cmd_sex.__doc__)
P_sex.add_argument(
    "filenames", nargs="+", help="Copy number or copy ratio files (*.cnn, *.cnr)."
)
add_haploid_x_reference(P_sex)
P_sex.add_argument("-o", "--output", metavar="FILENAME", help="Output table file name.")
add_diploid_parx_genome(P_sex)
P_sex.set_defaults(func=_cmd_sex)

# Shims
AP_subparsers._name_parser_map["gender"] = P_sex
do_gender = public(do_sex)


# metrics ---------------------------------------------------------------------

do_metrics = public(metrics.do_metrics)


def _cmd_metrics(args: argparse.Namespace) -> None:
    """Compute coverage deviations and other metrics for self-evaluation."""
    if (
        len(args.cnarrays) > 1
        and args.segments
        and len(args.segments) > 1
        and len(args.cnarrays) != len(args.segments)
    ):
        raise ValueError(
            "Number of coverage/segment filenames given must be "
            "equal, if more than 1 segment file is given."
        )

    cnarrs = map(read_cna, args.cnarrays)
    if args.segments:
        args.segments = map(read_cna, args.segments)
    table = metrics.do_metrics(cnarrs, args.segments, args.drop_low_coverage)  # type: ignore[arg-type]
    write_dataframe(args.output, table)


P_metrics = AP_subparsers.add_parser("metrics", help=_cmd_metrics.__doc__)
P_metrics.add_argument(
    "cnarrays",
    nargs="+",
    help="""One or more bin-level coverage data files (*.cnn, *.cnr).""",
)
P_metrics.add_argument(
    "-s",
    "--segments",
    nargs="+",
    help="""One or more segmentation data files (*.cns, output of the 'segment'
            command). If more than one file is given, the number must match the coverage
            data files, in which case the input files will be paired together in the
            given order. Otherwise, the same segments will be used for all coverage
            files.""",
)
P_metrics.add_argument(
    "--drop-low-coverage",
    action="store_true",
    help="""Drop very-low-coverage bins before calculations to reduce negative "fat
            tail" of bin log2 values in poor-quality tumor samples.""",
)
P_metrics.add_argument(
    "-o", "--output", metavar="FILENAME", help="Output table file name."
)
P_metrics.set_defaults(func=_cmd_metrics)


# segmetrics ------------------------------------------------------------------

do_segmetrics = public(segmetrics.do_segmetrics)


def _cmd_segmetrics(args: argparse.Namespace) -> None:
    """Compute segment-level metrics from bin-level log2 ratios."""
    if not 0.0 < args.alpha <= 1.0:
        raise RuntimeError("alpha must be between 0 and 1.")

    if not any((args.location_stats, args.spread_stats, args.interval_stats)):
        logging.info("No stats specified")
        return

    # Calculate all metrics
    cnarr = read_cna(args.cnarray)
    segarr = read_cna(args.segments)
    segarr = do_segmetrics(
        cnarr,
        segarr,
        args.location_stats,
        args.spread_stats,
        args.interval_stats,
        args.alpha,
        args.bootstrap,
        args.smooth_bootstrap,
        skip_low=args.drop_low_coverage,
    )
    tabio.write(segarr, args.output or segarr.sample_id + ".segmetrics.cns")


P_segmetrics = AP_subparsers.add_parser("segmetrics", help=_cmd_segmetrics.__doc__)
P_segmetrics.add_argument(
    "cnarray", help="""Bin-level copy ratio data file (*.cnn, *.cnr)."""
)
P_segmetrics.add_argument(
    "-s",
    "--segments",
    required=True,
    help="Segmentation data file (*.cns, output of the 'segment' command).",
)
P_segmetrics.add_argument(
    "--drop-low-coverage",
    action="store_true",
    help="""Drop very-low-coverage bins before calculations to avoid negative bias in
            poor-quality tumor samples.""",
)
P_segmetrics.add_argument(
    "-o", "--output", metavar="FILENAME", help="Output table file name."
)

P_segmetrics_stats = P_segmetrics.add_argument_group("Statistics available")
# Location statistics
P_segmetrics_stats.add_argument(
    "--mean",
    action="append_const",
    dest="location_stats",
    const="mean",
    help="Mean log2 ratio (unweighted).",
)
P_segmetrics_stats.add_argument(
    "--median",
    action="append_const",
    dest="location_stats",
    const="median",
    help="Median.",
)
P_segmetrics_stats.add_argument(
    "--mode",
    action="append_const",
    dest="location_stats",
    const="mode",
    help="Mode (i.e. peak density of bin log2 ratios).",
)
P_segmetrics_stats.add_argument(
    "--t-test",
    action="append_const",
    dest="location_stats",
    const="p_ttest",
    help="One-sample t-test of bin log2 ratios versus 0.0.",
)
# Dispersion statistics
P_segmetrics_stats.add_argument(
    "--stdev",
    action="append_const",
    dest="spread_stats",
    const="stdev",
    help="Standard deviation.",
)
P_segmetrics_stats.add_argument(
    "--sem",
    action="append_const",
    dest="spread_stats",
    const="sem",
    help="Standard error of the mean.",
)
P_segmetrics_stats.add_argument(
    "--mad",
    action="append_const",
    dest="spread_stats",
    const="mad",
    help="Median absolute deviation (standardized).",
)
P_segmetrics_stats.add_argument(
    "--mse",
    action="append_const",
    dest="spread_stats",
    const="mse",
    help="Mean squared error.",
)
P_segmetrics_stats.add_argument(
    "--iqr",
    action="append_const",
    dest="spread_stats",
    const="iqr",
    help="Inter-quartile range.",
)
P_segmetrics_stats.add_argument(
    "--bivar",
    action="append_const",
    dest="spread_stats",
    const="bivar",
    help="Tukey's biweight midvariance.",
)
# Interval statistics
P_segmetrics_stats.add_argument(
    "--ci",
    action="append_const",
    dest="interval_stats",
    const="ci",
    help="Confidence interval (by bootstrap).",
)
P_segmetrics_stats.add_argument(
    "--pi",
    action="append_const",
    dest="interval_stats",
    const="pi",
    help="Prediction interval.",
)
P_segmetrics_stats.add_argument(
    "-a",
    "--alpha",
    type=float,
    default=0.05,
    help="""Level to estimate confidence and prediction intervals; use with --ci and
            --pi. [Default: %(default)s]""",
)
P_segmetrics_stats.add_argument(
    "-b",
    "--bootstrap",
    type=int,
    default=100,
    help="""Number of bootstrap iterations to estimate confidence interval; use with
            --ci. [Default: %(default)d]""",
)
P_segmetrics_stats.add_argument(
    "--smooth-bootstrap",
    type=int,
    default=10,
    metavar="N",
    help="""Number of bins (probes) at or below which to use smoothed bootstrap
            for confidence interval estimation. Smoothed bootstrap adds Gaussian
            noise to improve CI accuracy for small segments. Use with --ci.
            Set to 0 to disable. [Default: %(default)d]""",
)

P_segmetrics_stats.set_defaults(location_stats=[], spread_stats=[], interval_stats=[])
P_segmetrics.set_defaults(func=_cmd_segmetrics)


# purity ------------------------------------------------------------------------

do_purity = public(purity.do_purity)


def _cmd_purity(args: argparse.Namespace) -> None:
    """Estimate tumor purity and ploidy from segment copy ratios."""
    segments = read_cna(args.filename)
    variants = load_het_snps(
        args.vcf,
        args.sample_id,
        args.normal_id,
        args.min_variant_depth,
        args.zygosity_freq,
    )
    method = args.method
    if method == "kde":
        # Python hides the library's DeprecationWarning by default, so the
        # command logs its own warning and requests 'likelihood' directly.
        logging.warning(
            "-m kde is deprecated and is now an alias of -m likelihood; the alias "
            "will be removed in CNVkit 1.0."
        )
        method = "likelihood"
    result = do_purity(
        segments,
        variants,
        min_purity=args.min_purity,
        max_purity=args.max_purity,
        purity_step=args.purity_step,
        min_ploidy=args.min_ploidy,
        max_ploidy=args.max_ploidy,
        ploidy_step=args.ploidy_step,
        max_copies=args.max_copies,
        baf_weight=args.baf_weight,
        method=method,
        expected_ploidy=args.expected_ploidy,
    )
    if len(result):
        logging.info(
            "Best: purity=%.4f, ploidy=%g, score=%.4f",
            result["purity"].iloc[0],
            result["ploidy"].iloc[0],
            result["score"].iloc[0],
        )
    write_dataframe(args.output, result)


P_purity = AP_subparsers.add_parser("purity", help=_cmd_purity.__doc__)
P_purity.add_argument("filename", help="Segmented copy ratio data file (.cns).")
P_purity.add_argument(
    "--min-purity",
    type=float,
    default=0.1,
    help="Minimum purity to search. [Default: %(default)s]",
)
P_purity.add_argument(
    "--max-purity",
    type=float,
    default=1.0,
    help="Maximum purity to search. [Default: %(default)s]",
)
P_purity.add_argument(
    "--purity-step",
    type=float,
    default=0.01,
    help="Purity step size. [Default: %(default)s]",
)
P_purity.add_argument(
    "--min-ploidy",
    type=float,
    default=1.5,
    help="Minimum ploidy to search. [Default: %(default)s]",
)
P_purity.add_argument(
    "--max-ploidy",
    type=float,
    default=5.0,
    help="Maximum ploidy to search. [Default: %(default)s]",
)
P_purity.add_argument(
    "--ploidy-step",
    type=float,
    default=0.1,
    help="Ploidy step size. [Default: %(default)s]",
)
P_purity.add_argument(
    "--max-copies",
    type=int,
    default=8,
    help="Maximum copy number to consider. [Default: %(default)d]",
)
P_purity.add_argument(
    "--expected-ploidy",
    type=ploidy_value,
    default=2.0,
    help="""Ploidy to prefer when the data do not decide between solutions,
            as with copy ratios alone, which cannot tell a genome-doubled
            tumor from a diploid one. Also reported, with purity 1.0, when
            copy-number changes are too weak to estimate purity.
            [Default: %(default)g]""",
)
P_purity.add_argument(
    "--baf-weight",
    type=float,
    default=1.0,
    help="""Weight of the allele read counts relative to the copy ratios.
            Set to 0 to ignore the allele counts, or above 1 to emphasize
            them. [Default: %(default)g]""",
)
P_purity.add_argument(
    "-m",
    "--method",
    choices=("likelihood", "kde"),
    default="likelihood",
    help="""Estimation method. 'kde' is a deprecated alias of 'likelihood' and
            will be removed in CNVkit 1.0.
            [Default: %(default)s]""",
)
P_purity.add_argument(
    "-o", "--output", metavar="FILENAME", help="Output table file name."
)

P_purity_vcf = P_purity.add_argument_group(
    "To additionally use SNP b-allele frequencies for purity estimation"
)
P_purity_vcf.add_argument(
    "-v",
    "--vcf",
    metavar="FILENAME",
    help="""VCF file name containing heterozygous SNPs with allele read
            counts (e.g. AD) for b-allele frequency calculation.""",
)
P_purity_vcf.add_argument(
    "-i",
    "--sample-id",
    help="Name of the sample in the VCF to use for b-allele frequency extraction.",
)
add_snp_vcf_args(P_purity_vcf)
P_purity.set_defaults(func=_cmd_purity)


# bintest -----------------------------------------------------------------------

do_bintest = public(bintest.do_bintest)


def _cmd_bintest(args: argparse.Namespace) -> None:
    """Test for single-bin copy number alterations."""
    cnarr = read_cna(args.cnarray)
    segments = read_cna(args.segment) if args.segment else None
    sig = do_bintest(cnarr, segments, args.alpha, args.target)
    tabio.write(sig, args.output or sys.stdout)  # type: ignore[arg-type]


P_bintest = AP_subparsers.add_parser("bintest", help=_cmd_bintest.__doc__)
P_bintest.add_argument(
    "cnarray", help="Bin-level log2 ratios (.cnr file), as produced by 'fix'."
)
P_bintest.add_argument(
    "-s",
    "--segment",
    metavar="FILENAME",
    help="""Segmentation calls (.cns), the output of the 'segment' command).""",
)
P_bintest.add_argument(
    "-a",
    "--alpha",
    type=float,
    default=0.005,
    help="Significance threshold. [Default: %(default)s]",
)
P_bintest.add_argument(
    "-t",
    "--target",
    action="store_true",
    help="Test target bins only; ignore off-target bins.",
)
P_bintest.add_argument("-o", "--output", help="Output filename.")
P_bintest.set_defaults(func=_cmd_bintest)


# _____________________________________________________________________________
# Other I/O and compatibility

# import-picard ---------------------------------------------------------------


def _cmd_import_picard(args: argparse.Namespace) -> None:
    """Convert Picard CalculateHsMetrics tabular output to CNVkit .cnn files.

    The input file is generated by the PER_TARGET_COVERAGE option in the
    CalculateHsMetrics script in Picard tools.

    If 'antitarget' is in the input filename, the generated output filename will
    have the suffix '.antitargetcoverage.cnn', otherwise '.targetcoverage.cnn'.
    """
    for fname in args.targets:
        if not os.path.isfile(fname):
            # Legacy usage: previously accepted directory as an argument
            raise ValueError("Not a file: %s" % fname)
        garr = importers.do_import_picard(fname)
        outfname = "{}.{}targetcoverage.cnn".format(
            garr.sample_id, "anti" if "antitarget" in fname else ""
        )
        if args.output_dir:
            if not os.path.isdir(args.output_dir):
                os.mkdir(args.output_dir)
                logging.info("Created directory %s", args.output_dir)
            outfname = os.path.join(args.output_dir, outfname)
        tabio.write(garr, outfname)


P_import_picard = AP_subparsers.add_parser(
    "import-picard", help=_cmd_import_picard.__doc__
)
P_import_picard.add_argument(
    "targets", nargs="+", help="""Sample coverage .csv files (target and antitarget)."""
)
P_import_picard.add_argument(
    "-d",
    "--output-dir",
    metavar="DIRECTORY",
    default=".",
    help="Output directory name.",
)
P_import_picard.set_defaults(func=_cmd_import_picard)


# import-seg ------------------------------------------------------------------


def _cmd_import_seg(args: argparse.Namespace) -> None:
    """Convert a SEG file to CNVkit .cns files."""
    if args.chromosomes:
        if args.chromosomes == "human":
            chrom_names = {"23": "X", "24": "Y", "25": "M"}
        else:
            chrom_names = dict(kv.split(":") for kv in args.chromosomes.split(","))
    else:
        chrom_names = args.chromosomes
    for sid, segtable in tabio.seg.parse_seg(
        args.segfile, chrom_names, args.prefix, args.from_log10
    ):
        # import-seg exists to ingest SEG another tool produced, so a reversed
        # row is repaired rather than refused. `tabio.read`'s own "seg" branch
        # refuses instead, its caller being CNVkit's DNAcopy output.
        tabio.repair_inverted_intervals(segtable, args.segfile)
        segarr = _CNA(segtable, {"sample_id": sid})
        tabio.write(segarr, os.path.join(args.output_dir, sid + ".cns"))


P_import_seg = AP_subparsers.add_parser("import-seg", help=_cmd_import_seg.__doc__)
P_import_seg.add_argument(
    "segfile", help="""Input file in SEG format. May contain multiple samples."""
)
P_import_seg.add_argument(
    "-c",
    "--chromosomes",
    help="""Mapping of chromosome indexes to names. Syntax: "from1:to1,from2:to2".
            Or use "human" for the preset: "23:X,24:Y,25:M".""",
)
P_import_seg.add_argument(
    "-p",
    "--prefix",
    help="""Prefix to add to chromosome names (e.g 'chr' to rename '8' in the SEG file
            to 'chr8' in the output).""",
)
P_import_seg.add_argument(
    "--from-log10",
    action="store_true",
    help="Convert base-10 logarithm values in the input to base-2 logs.",
)
P_import_seg.add_argument(
    "-d",
    "--output-dir",
    metavar="DIRECTORY",
    default=".",
    help="Output directory name.",
)
P_import_seg.set_defaults(func=_cmd_import_seg)


# import-theta ---------------------------------------------------------------

do_import_theta = public(importers.do_import_theta)


def _cmd_import_theta(args: argparse.Namespace) -> None:
    """Convert THetA output to a BED-like, CNVkit-like tabular format.

    Equivalently, use the THetA results file to convert CNVkit .cns segments to
    integer copy number calls.
    """
    tumor_segs = read_cna(args.tumor_cns)
    for i, new_cns in enumerate(
        do_import_theta(tumor_segs, args.theta_results, args.ploidy)
    ):
        tabio.write(
            new_cns,
            os.path.join(args.output_dir, "%s-%d.cns" % (tumor_segs.sample_id, i + 1)),
        )


P_import_theta = AP_subparsers.add_parser(
    "import-theta", help=_cmd_import_theta.__doc__
)
P_import_theta.add_argument("tumor_cns")
P_import_theta.add_argument("theta_results")
P_import_theta.add_argument(
    "--ploidy",
    type=ploidy_value,
    default=2,
    help="Ploidy of normal cells. [Default: %(default)g]",
)
P_import_theta.add_argument(
    "-d",
    "--output-dir",
    metavar="DIRECTORY",
    default=".",
    help="Output directory name.",
)
P_import_theta.set_defaults(func=_cmd_import_theta)


# import-rna ------------------------------------------------------------------

do_import_rna = public(import_rna.do_import_rna)


def _cmd_import_rna(args: argparse.Namespace) -> None:
    """Convert a cohort of per-gene log2 ratios to CNVkit .cnr format."""
    all_data, cnrs = import_rna.do_import_rna(
        args.gene_counts,
        args.format,
        args.gene_resource,
        args.correlations,
        args.normal,
        args.do_gc,
        args.do_txlen,
        args.max_log2,
        diploid_parx_genome=args.diploid_parx_genome,
        min_sample_fraction=args.min_sample_fraction,
        normalize_method=args.normalize_method,
    )
    logging.info("Writing output files")
    if args.output:
        all_data.to_csv(args.output, sep="\t", index=True)
        logging.info("Wrote %s with %d rows", args.output, len(all_data))
    else:
        print(all_data.describe(), file=sys.stderr)
    for cnr in cnrs:
        outfname = os.path.join(args.output_dir, cnr.sample_id + ".cnr")
        tabio.write(cnr, outfname, "tab")


P_import_rna = AP_subparsers.add_parser("import-rna", help=_cmd_import_rna.__doc__)
P_import_rna.add_argument(
    "gene_counts",
    nargs="+",
    metavar="FILES",
    help="""Tabular files with Ensembl gene ID and number of reads mapped to each gene,
            from RSEM or another transcript quantifier.""",
)
P_import_rna.add_argument(
    "-f",
    "--format",
    choices=("rsem", "counts"),
    default="counts",
    metavar="NAME",
    help="""Input format name: 'rsem' for RSEM gene-level read counts
            (*_rsem.genes.results), or 'counts' for generic 2-column gene IDs and their
            read counts (e.g. TCGA level 2 RNA expression).""",
)
P_import_rna.add_argument(
    "-g",
    "--gene-resource",
    metavar="FILE",
    required=True,
    help="Location of gene info table from Ensembl BioMart.",
)
P_import_rna.add_argument(
    "-c",
    "--correlations",
    metavar="FILE",
    help="""Correlation of each gene's copy number with expression. Output of
            cnv_expression_correlate.py.""",
)
P_import_rna.add_argument(
    "--max-log2",
    metavar="FLOAT",
    default=3.0,
    type=float,
    help="""Maximum log2 ratio in output. Observed values above this limit will be
            replaced with this value. [Default: %(default)s]""",
)
P_import_rna.add_argument(
    "--min-sample-fraction",
    metavar="FLOAT",
    default=0.5,
    type=float,
    help="""Keep a gene only if it is expressed (read count >= 1) in at least this
            fraction of samples. Lower this for single-cell or sparse cohorts, where
            most genes are expressed in fewer than half of cells; values below ~0.2
            admit genes whose log2 ratios are likely noise. [Default: %(default)s]""",
)
P_import_rna.add_argument(
    "--normalize-method",
    choices=("polish", "size-factors"),
    default="polish",
    metavar="NAME",
    help="""Read-depth normalization strategy. 'polish' (default) is the historical
            cohort-wide median polish anchored on the normal median. 'size-factors'
            estimates DESeq2-style median-of-ratios size factors from the --normal
            control samples only, with leave-one-out anchoring so each normal's .cnr
            retains QC signal; this avoids the polish's cohort-composition
            dependence and is recommended with three or more normals.
            [Default: %(default)s]""",
)
P_import_rna.add_argument(
    "-n",
    "--normal",
    nargs="+",
    default=[],
    help="""Normal samples (same format as `gene_counts`) to be used as a control to
            when normalizing and re-centering gene read depth ratios. All filenames
            following this option will be used.""",
)
P_import_rna.add_argument(
    "-d",
    "--output-dir",
    default=".",
    metavar="PATH",
    help="""Directory to write a CNVkit .cnr file for each input sample. [Default:
            %(default)s]""",
)
P_import_rna.add_argument(
    "-o", "--output", metavar="FILE", help="Output file name (summary table)."
)

P_import_rna_bias = P_import_rna.add_argument_group(
    "To disable specific automatic bias corrections"
)
P_import_rna_bias.add_argument(
    "--no-gc", dest="do_gc", action="store_false", help="Skip GC correction."
)
P_import_rna_bias.add_argument(
    "--no-txlen",
    dest="do_txlen",
    action="store_false",
    help="Skip transcript length correction.",
)

add_diploid_parx_genome(P_import_rna)
P_import_rna.set_defaults(func=_cmd_import_rna)


# export ----------------------------------------------------------------------

P_export = AP_subparsers.add_parser(
    "export", help="""Convert CNVkit output files to another format."""
)
P_export_subparsers = P_export.add_subparsers(
    help="Export formats (use with -h for more info)."
)


# BED special case: multiple samples's segments, like SEG
def _cmd_export_bed(args: argparse.Namespace) -> None:
    """Convert segments to BED format.

    Input is a segmentation file (.cns) where, preferably, log2 ratios have
    already been adjusted to integer absolute values using the 'call' command.
    """
    bed_tables = []
    for segfname in args.segments:
        segments = read_cna(segfname)
        # ENH: args.sample_sex as a comma-separated list
        is_sample_female = verify_sample_sex(
            segments, args.sample_sex, args.male_reference, args.diploid_parx_genome
        )
        if args.sample_id:
            label = args.sample_id
        elif args.label_genes:
            label = None
        else:
            label = segments.sample_id
        tbl = export.export_bed(
            segments,
            args.ploidy,
            args.male_reference,
            args.diploid_parx_genome,
            is_sample_female,
            label,
            args.show,
        )
        bed_tables.append(tbl)
    table = pd.concat(bed_tables)
    write_dataframe(args.output, table, header=False)


P_export_bed = P_export_subparsers.add_parser("bed", help=_cmd_export_bed.__doc__)
P_export_bed.add_argument(
    "segments",
    nargs="+",
    help="""Segmented copy ratio data files (*.cns), the output of the 'segment' or
            'call' sub-commands.""",
)
P_export_bed.add_argument(
    "-i",
    "--sample-id",
    metavar="LABEL",
    help="""Identifier to write in the 4th column of the BED file.
            [Default: use the sample ID, taken from the file name]""",
)
P_export_bed.add_argument(
    "--label-genes",
    action="store_true",
    help="""Show gene names in the 4th column of the BED file. (This is a bad idea if >1
            input files are given.)""",
)
P_export_bed.add_argument(
    "--ploidy",
    type=ploidy_value,
    default=2,
    help="Ploidy of the sample cells. [Default: %(default)g]",
)
add_sample_sex(P_export_bed)
P_export_bed.add_argument(
    "--show",
    choices=("ploidy", "variant", "all"),
    default="ploidy",
    help="""Which segmented regions to show:
            'all' = all segment regions;
            'variant' = CNA regions with non-neutral copy number;
            'ploidy' = CNA regions with non-default ploidy.
            [Default: %(default)s]""",
)
add_haploid_x_reference(P_export_bed)
P_export_bed.add_argument(
    "-o", "--output", metavar="FILENAME", help="Output file name."
)
add_diploid_parx_genome(P_export_bed)
P_export_bed.set_defaults(func=_cmd_export_bed)


# SEG special case: segment coords don't match across samples
def _cmd_export_seg(args: argparse.Namespace) -> None:
    """Convert segments to SEG format.

    Compatible with IGV and GenePattern.
    """
    table = export.export_seg(args.filenames, chrom_ids=args.enumerate_chroms)
    write_dataframe(args.output, table)


P_export_seg = P_export_subparsers.add_parser("seg", help=_cmd_export_seg.__doc__)
P_export_seg.add_argument(
    "filenames",
    nargs="+",
    help="""Segmented copy ratio data file(s) (*.cns), the output of the 'segment'
            sub-command.""",
)
P_export_seg.add_argument(
    "--enumerate-chroms",
    action="store_true",
    help="""Replace chromosome names with sequential integer IDs.""",
)
P_export_seg.add_argument(
    "-o", "--output", metavar="FILENAME", help="Output file name."
)
P_export_seg.set_defaults(func=_cmd_export_seg)


# VCF special case: only 1 sample, for now
def _cmd_export_vcf(args: argparse.Namespace) -> None:
    """Convert segments to VCF format.

    Input is a segmentation file (.cns) where, preferably, log2 ratios have
    already been adjusted to integer absolute values using the 'call' command.
    """
    segarr = read_cna(args.segments)
    cnarr = read_cna(args.cnr) if args.cnr else None
    is_sample_female = verify_sample_sex(
        segarr, args.sample_sex, args.male_reference, args.diploid_parx_genome
    )
    header, body = export.export_vcf(
        segarr,
        args.ploidy,
        args.male_reference,
        args.diploid_parx_genome,
        is_sample_female,
        args.sample_id,
        cnarr,
    )
    write_text(args.output, header, body)


P_export_vcf = P_export_subparsers.add_parser("vcf", help=_cmd_export_vcf.__doc__)
P_export_vcf.add_argument(
    "segments",  # nargs='1',
    help="""Segmented copy ratio data file (*.cns), the output of the 'segment' or
            'call' sub-commands.""",
)
# ENH?: Incorporate left/right CI into .cns via 'segment' or 'segmetrics',
#   potentially calculated another way besides adjacent bin boundaries
P_export_vcf.add_argument(
    "--cnr",
    help="""Bin-level copy ratios (*.cnr). Used to indicate fuzzy boundaries for
            segments in the output VCF via the CIPOS and CIEND tags.""",
)
P_export_vcf.add_argument(
    "-i",
    "--sample-id",
    metavar="LABEL",
    help="""Sample name to write in the genotype field of the output VCF file.
            [Default: use the sample ID, taken from the file name]""",
)
P_export_vcf.add_argument(
    "--ploidy",
    type=ploidy_value,
    default=2,
    help="Ploidy of the sample cells. [Default: %(default)g]",
)
add_sample_sex(P_export_vcf)
add_haploid_x_reference(P_export_vcf)
P_export_vcf.add_argument(
    "-o", "--output", metavar="FILENAME", help="Output file name."
)
P_export_vcf.set_defaults(func=_cmd_export_vcf)
add_diploid_parx_genome(P_export_vcf)


# THetA special case: takes tumor .cns and normal .cnr or reference.cnn
def _cmd_export_theta(args: argparse.Namespace) -> None:
    """Convert segments to THetA2 input file format (*.input)."""
    tumor_cn = read_cna(args.tumor_segment)
    normal_cn = read_cna(args.reference) if args.reference else None
    table = export.export_theta(tumor_cn, normal_cn)
    if not args.output:
        args.output = tumor_cn.sample_id + ".interval_count"
    table.to_csv(args.output, sep="\t", index=False)
    logging.info("Wrote %s", args.output)
    if args.vcf:
        variants = load_het_snps(
            args.vcf,
            args.sample_id,  # or tumor_cn.sample_id,
            args.normal_id,
            args.min_variant_depth,
            args.zygosity_freq,
        )
        if not len(variants):
            raise ValueError("VCF contains no usable heterozygous SNVs")
        try:
            tumor_snps, normal_snps = export.export_theta_snps(variants)
        except ValueError as exc:
            raise ValueError(
                "VCF does not contain any tumor-normal paired samples"
            ) from exc
        for title, table in [("tumor", tumor_snps), ("normal", normal_snps)]:
            out_fname = f"{tumor_cn.sample_id}.{title}.snp_formatted.txt"
            table.to_csv(out_fname, sep="\t", index=False)
            logging.info("Wrote %s", out_fname)


P_export_theta = P_export_subparsers.add_parser("theta", help=_cmd_export_theta.__doc__)
P_export_theta.add_argument(
    "tumor_segment", help="""Tumor-sample segmentation file from CNVkit (.cns)."""
)
P_export_theta.add_argument(
    "-r",
    "--reference",
    help="""Reference copy number profile (.cnn), or normal-sample bin-level log2 copy
            ratios (.cnr), to calculate the normal read counts. Recommended.
            [Default: estimate them from the segment weights, probe counts or
            sizes]""",
)
P_export_theta.add_argument(
    "-o", "--output", metavar="FILENAME", help="Output file name."
)

P_extheta_vcf = P_export_theta.add_argument_group(
    "To also output tables of SNP b-allele frequencies for THetA2"
)
P_extheta_vcf.add_argument(
    "-v",
    "--vcf",
    help="""VCF file containing SNVs observed in both the tumor and normal samples.""",
)
P_extheta_vcf.add_argument(
    "-i",
    "--sample-id",
    help="""Specify the name of the tumor sample in the VCF (given with -v/--vcf).
            [Default: the tumor sample declared in the VCF header, or else the
            first sample]""",
)
add_snp_vcf_args(P_extheta_vcf, short_min_depth=True)

P_export_theta.set_defaults(func=_cmd_export_theta)


# Nexus "basic" special case: can only represent 1 sample
def _cmd_export_nb(args: argparse.Namespace) -> None:
    """Convert bin-level log2 ratios to Nexus Copy Number "basic" format."""
    cnarr = read_cna(args.filename)
    table = export.export_nexus_basic(cnarr)
    write_dataframe(args.output, table)


P_export_nb = P_export_subparsers.add_parser("nexus-basic", help=_cmd_export_nb.__doc__)
P_export_nb.add_argument(
    "filename",
    help="""Log2 copy ratio data file (*.cnr), the output of the 'fix' sub-command.""",
)
P_export_nb.add_argument("-o", "--output", metavar="FILENAME", help="Output file name.")
P_export_nb.set_defaults(func=_cmd_export_nb)


# Nexus "Custom-OGT" special case: can only represent 1 sample
def _cmd_export_nbo(args: argparse.Namespace) -> None:
    """Convert log2 ratios and b-allele freqs to Nexus "Custom-OGT" format."""
    cnarr = read_cna(args.filename)
    varr = load_het_snps(
        args.vcf,
        args.sample_id,
        args.normal_id,
        args.min_variant_depth,
        args.zygosity_freq,
    )
    table = export.export_nexus_ogt(cnarr, varr, args.min_weight)
    write_dataframe(args.output, table)


P_export_nbo = P_export_subparsers.add_parser("nexus-ogt", help=_cmd_export_nbo.__doc__)
P_export_nbo.add_argument(
    "filename",
    help="""Log2 copy ratio data file (*.cnr), the output of the 'fix' sub-command.""",
)
P_export_nbo.add_argument(
    "vcf",
    help="""VCF of SNVs for the same sample, to calculate b-allele frequencies.""",
)
P_export_nbo.add_argument(
    "-i",
    "--sample-id",
    help="""Specify the name of the sample in the VCF to use to extract b-allele
            frequencies.""",
)
add_snp_vcf_args(P_export_nbo, short_min_depth=True)
P_export_nbo.add_argument(
    "-w",
    "--min-weight",
    type=float,
    default=0.0,
    help="""Minimum weight (between 0 and 1) for a bin to be included in the output.
            [Default: %(default)s]""",
)
P_export_nbo.add_argument(
    "-o", "--output", metavar="FILENAME", help="Output file name."
)
P_export_nbo.set_defaults(func=_cmd_export_nbo)


# All else: export any number of .cnr or .cns files


def _cmd_export_cdt(args: argparse.Namespace) -> None:
    """Convert log2 ratios to CDT format. Compatible with Java TreeView."""
    sample_ids = list(map(core.fbase, args.filenames))
    table = export.merge_samples(args.filenames)
    formatter = export.EXPORT_FORMATS["cdt"]
    outheader, outrows = formatter(sample_ids, table)  # type: ignore[operator]
    write_tsv(args.output, outrows, colnames=outheader)


P_export_cdt = P_export_subparsers.add_parser("cdt", help=_cmd_export_cdt.__doc__)
P_export_cdt.add_argument(
    "filenames",
    nargs="+",
    help="""Log2 copy ratio data file(s) (*.cnr), the output of the 'fix'
            sub-command.""",
)
P_export_cdt.add_argument(
    "-o", "--output", metavar="FILENAME", help="Output file name."
)
P_export_cdt.set_defaults(func=_cmd_export_cdt)


def _cmd_export_jtv(args: argparse.Namespace) -> None:
    """Convert log2 ratios to Java TreeView's native format."""
    sample_ids = list(map(core.fbase, args.filenames))
    table = export.merge_samples(args.filenames)
    formatter = export.EXPORT_FORMATS["jtv"]
    outheader, outrows = formatter(sample_ids, table)  # type: ignore[operator]
    write_tsv(args.output, outrows, colnames=outheader)


P_export_jtv = P_export_subparsers.add_parser("jtv", help=_cmd_export_jtv.__doc__)
P_export_jtv.add_argument(
    "filenames",
    nargs="+",
    help="""Log2 copy ratio data file(s) (*.cnr), the output of the 'fix'
            sub-command.""",
)
P_export_jtv.add_argument(
    "-o", "--output", metavar="FILENAME", help="Output file name."
)
P_export_jtv.set_defaults(func=_cmd_export_jtv)


def _cmd_export_gistic(args: argparse.Namespace) -> None:
    formatter = export.EXPORT_FORMATS["gistic"]
    outdf = formatter(args.filenames)  # type: ignore[operator]
    write_dataframe(args.output, outdf)


P_export_gistic = P_export_subparsers.add_parser(
    "gistic", help=_cmd_export_gistic.__doc__
)
P_export_gistic.add_argument(
    "filenames",
    nargs="+",
    help="""Log2 copy ratio data file(s) (*.cnr), the output of the 'fix'
            sub-command.""",
)
P_export_gistic.add_argument(
    "-o", "--output", metavar="FILENAME", help="Output file name."
)
P_export_gistic.set_defaults(func=_cmd_export_gistic)


# version ---------------------------------------------------------------------


def print_version(_args) -> None:
    """Display this program's version."""
    print(__version__)


P_version = AP_subparsers.add_parser("version", help=print_version.__doc__)
P_version.set_defaults(func=print_version)


# _____________________________________________________________________________
# Shim for command-line execution


def parse_args(args=None):
    """Parse the command line."""
    return AP.parse_args(args=args)
