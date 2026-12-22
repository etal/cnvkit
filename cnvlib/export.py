"""Export CNVkit objects and files to other formats."""

from __future__ import annotations

import logging
import time
from collections import OrderedDict as OD
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd

from skgenome import tabio
from skgenome.chromnames import detect_chr_prefix

from . import call
from ._version import __version__
from .cmdutil import read_cna

if TYPE_CHECKING:
    from collections.abc import Iterator

    from numpy import ndarray

    from cnvlib.cnary import CopyNumArray
    from cnvlib.vary import VariantArray


def merge_samples(filenames: list[str]) -> pd.DataFrame:
    """Merge probe values from multiple samples into a 2D table (of sorts).

    Input:
        dict of {sample ID: (probes, values)}
    Output:
        list-of-tuples: (probe, log2 coverages...)
    """

    def row2label(row) -> str:
        return f"{row.chromosome}:{row.start}-{row.end}:{row.gene}"

    def label_with_gene(cnarr):
        return cnarr.data.apply(row2label, axis=1)

    if not filenames:
        return []
    first_cnarr = read_cna(filenames[0])
    out_table = first_cnarr.data.reindex(columns=["chromosome", "start", "end", "gene"])
    out_table["label"] = label_with_gene(first_cnarr)
    out_table[first_cnarr.sample_id] = first_cnarr["log2"]
    for fname in filenames[1:]:
        cnarr = read_cna(fname)
        if not (
            len(cnarr) == len(out_table)
            and (label_with_gene(cnarr) == out_table["label"]).all()
        ):
            raise ValueError(f"Mismatched row coordinates in {fname}")
        # Copy the next column by sample ID
        if cnarr.sample_id in out_table.columns:
            raise ValueError(f"Duplicate sample ID: {cnarr.sample_id}")
        out_table[cnarr.sample_id] = cnarr["log2"]
        del cnarr
    return out_table


# Supported formats:


def fmt_cdt(sample_ids, table):
    """Format as CDT.

    See:

    - https://jtreeview.sourceforge.net/docs/JTVUserManual/ch02s11.html
    - Eisen lab FuzzyK documentation, "CDT file format" (no longer available
      online)
    """
    outheader = ["GID", "CLID", "NAME", "GWEIGHT", *sample_ids]
    header2 = ["AID", "", "", ""]
    header2.extend(["ARRY" + str(i).zfill(3) + "X" for i in range(len(sample_ids))])
    header3 = ["EWEIGHT", "", "", ""] + ["1"] * len(sample_ids)
    outrows = [header2, header3]
    outtable = pd.concat(
        [
            pd.DataFrame.from_dict(
                OD(
                    [
                        ("GID", pd.Series(table.index).apply(lambda x: f"GENE{x}X")),
                        (
                            "CLID",
                            pd.Series(table.index).apply(lambda x: f"IMAGE:{x}"),
                        ),
                        ("NAME", table["label"]),
                        ("GWEIGHT", 1),
                    ]
                )
            ),
            table.drop(["chromosome", "start", "end", "gene", "label"], axis=1),
        ],
        axis=1,
    )
    outrows.extend(outtable.itertuples(index=False))
    return outheader, outrows


# TODO
def fmt_gct(sample_ids, table):
    return NotImplemented


def fmt_jtv(sample_ids: list[str], table: pd.DataFrame) -> tuple[list[str], map]:
    """Format for Java TreeView."""
    outheader = ["CloneID", "Name", *sample_ids]
    outtable = pd.concat(
        [
            pd.DataFrame(
                {
                    "CloneID": "IMAGE:",
                    "Name": table["label"],
                }
            ),
            table.drop(["chromosome", "start", "end", "gene", "label"], axis=1),
        ],
        axis=1,
    )
    outrows = outtable.itertuples(index=False)
    return outheader, outrows


# Special cases


def export_nexus_basic(cnarr: CopyNumArray) -> pd.DataFrame:
    """Biodiscovery Nexus Copy Number "basic" format.

    Only represents one sample per file.
    """
    out_table = cnarr.data.reindex(
        columns=["chromosome", "start", "end", "gene", "log2"]
    )
    out_table["probe"] = cnarr.labels()
    return out_table


def export_nexus_ogt(
    cnarr: CopyNumArray, varr: VariantArray, min_weight: float = 0.0
) -> pd.DataFrame:
    """Biodiscovery Nexus Copy Number "Custom-OGT" format.

    To create the b-allele frequencies column, alterate allele frequencies from
    the VCF are aligned to the .cnr file bins.  Bins that contain no variants
    are left blank; if a bin contains multiple variants, then the frequencies
    are all "mirrored" to be above or below .5 (majority rules), then the median
    of those values is taken.
    """
    if min_weight and "weight" in cnarr:
        mask_low_weight = cnarr["weight"] < min_weight
        logging.info(
            "Dropping %d bins with weight below %f", mask_low_weight.sum(), min_weight
        )
        cnarr.data = cnarr.data[~mask_low_weight]
    bafs = varr.baf_by_ranges(cnarr)
    logging.info("Placed %d variants into %d bins", sum(~np.isnan(bafs)), len(cnarr))
    out_table = cnarr.data.reindex(columns=["chromosome", "start", "end", "log2"])
    out_table = out_table.rename(
        columns={
            "chromosome": "Chromosome",
            "start": "Position",
            "end": "Position",
            "log2": "Log R Ratio",
        }
    )
    out_table["B-Allele Frequency"] = bafs
    return out_table


def export_seg(sample_fnames: list[str], chrom_ids: bool = False) -> pd.DataFrame:
    """SEG format for copy number segments.

    Segment breakpoints are not the same across samples, so samples are listed
    in serial with the sample ID as the left column.
    """
    dframes, sample_ids = zip(
        *(_load_seg_dframe_id(fname) for fname in sample_fnames), strict=True
    )
    out_table = tabio.seg.write_seg(dframes, sample_ids, chrom_ids)
    return out_table


def _load_seg_dframe_id(fname: str) -> tuple[pd.DataFrame, str]:
    segarr = read_cna(fname)
    assert segarr is not None
    assert segarr.data is not None
    assert segarr.sample_id is not None
    return segarr.data, segarr.sample_id


# _____________________________________________________________________________
# BED


def export_bed(
    segments: CopyNumArray,
    ploidy: float,
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
    is_sample_female: bool,
    label: str,
    show: str,
) -> pd.DataFrame:
    """Convert a copy number array to a BED-like DataFrame.

    For each region in each sample (possibly filtered according to `show`),
    the columns are:

        - reference sequence name
        - start (0-indexed)
        - end
        - sample name or given label
        - integer copy number

    By default (show="ploidy"), skip regions where copy number is the default
    ploidy, i.e. equal to 2 or the value set by --ploidy, rounded to an integer.
    If show="variant", skip regions where copy number is neutral, i.e. as expected
    for the ploidy and the sample's sex (see `call.absolute_expect`).
    """
    out = segments.data.reindex(columns=["chromosome", "start", "end"])
    out["label"] = label if label else segments["gene"]
    out["ncopies"] = (
        segments["cn"]
        if "cn" in segments
        else call.round_half_down(
            call.absolute_pure(segments, ploidy, is_haploid_x_reference)
        ).astype("int")
    )
    if show == "ploidy":
        # Skip regions of default ploidy
        out = out[out["ncopies"] != call.round_half_down(ploidy)]
    elif show == "variant":
        # Skip regions of non-neutral copy number
        exp_copies = call.absolute_expect(
            segments, ploidy, diploid_parx_genome, is_sample_female
        )
        out = out[out["ncopies"] != exp_copies]
    return out


# _____________________________________________________________________________
# VCF

VCF_HEADER = """\
##fileformat=VCFv4.2
##fileDate={date}
##source=CNVkit v{version}
##INFO=<ID=CIEND,Number=2,Type=Integer,Description="Confidence interval around END for imprecise variants">
##INFO=<ID=CIPOS,Number=2,Type=Integer,Description="Confidence interval around POS for imprecise variants">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant described in this record">
##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Imprecise structural variation">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Difference in length between REF and ALT alleles">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">
##INFO=<ID=FOLD_CHANGE,Number=1,Type=Float,Description="Fold change">
##INFO=<ID=FOLD_CHANGE_LOG,Number=1,Type=Float,Description="Log fold change">
##INFO=<ID=PROBES,Number=1,Type=Integer,Description="Number of probes in CNV">
##INFO=<ID=BAF,Number=1,Type=Float,Description="Segment median mirrored B-allele frequency from heterozygous SNPs (0.5 = balanced; 1.0 = full LOH)">
##INFO=<ID=BAFN,Number=1,Type=Integer,Description="Number of heterozygous SNPs supporting the BAF estimate for this segment">
##INFO=<ID=LOH,Number=0,Type=Flag,Description="Loss of heterozygosity: one parental allele is entirely lost (CN1==0 or CN2==0), regardless of total copy number">
##ALT=<ID=DEL,Description="Deletion">
##ALT=<ID=DUP,Description="Duplication">
##ALT=<ID=CNV,Description="Copy number variable region">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Float,Description="Genotype quality">
##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number genotype for imprecise events">
##FORMAT=<ID=CN1,Number=1,Type=Integer,Description="Major allele copy number (>= CN2); CN1 + CN2 = CN">
##FORMAT=<ID=CN2,Number=1,Type=Integer,Description="Minor allele copy number (<= CN1); 0 indicates LOH for this segment">
##FORMAT=<ID=CNQ,Number=1,Type=Float,Description="Copy number genotype quality for imprecise events">
""".format(date=time.strftime("%Y%m%d"), version=__version__)
# #CHROM  POS   ID  REF ALT   QUAL  FILTER  INFO  FORMAT  NA00001
# 1 2827693   . CCGTGGATGCGGGGACCCGCATCCCCTCTCCCTTCACAGCTGAGTGACCCACATCCCCTCTCCCCTCGCA  C . PASS  SVTYPE=DEL;END=2827680;BKPTID=Pindel_LCS_D1099159;HOMLEN=1;HOMSEQ=C;SVLEN=-66 GT:GQ 1/1:13.9
# 2 321682    . T <DEL>   6 PASS    IMPRECISE;SVTYPE=DEL;END=321887;SVLEN=-105;CIPOS=-56,20;CIEND=-10,62  GT:GQ 0/1:12
# 3 12665100  . A <DUP>   14  PASS  IMPRECISE;SVTYPE=DUP;END=12686200;SVLEN=21100;CIPOS=-500,500;CIEND=-500,500   GT:GQ:CN:CNQ  ./.:0:3:16.2
# 4 18665128  . T <DUP:TANDEM>  11  PASS  IMPRECISE;SVTYPE=DUP;END=18665204;SVLEN=76;CIPOS=-10,10;CIEND=-10,10  GT:GQ:CN:CNQ  ./.:0:5:8.3


def export_vcf(
    segments: CopyNumArray,
    ploidy: float,
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
    is_sample_female: bool,
    sample_id: str | None = None,
    cnarr: CopyNumArray | None = None,
) -> tuple[str, str]:
    """Convert segments to Variant Call Format.

    For now, only 1 sample per VCF. (Overlapping CNVs seem tricky.)

    Spec: https://samtools.github.io/hts-specs/VCFv4.2.pdf
    """
    vcf_columns = [
        "#CHROM",
        "POS",
        "ID",
        "REF",
        "ALT",
        "QUAL",
        "FILTER",
        "INFO",
        "FORMAT",
        sample_id or segments.sample_id,
    ]
    if cnarr:
        segments = assign_ci_start_end(segments, cnarr)
    vcf_rows = segments2vcf(
        segments, ploidy, is_haploid_x_reference, diploid_parx_genome, is_sample_female
    )
    table = pd.DataFrame.from_records(vcf_rows, columns=vcf_columns)
    if table.empty and len(segments):
        logging.info(
            "No VCF records emitted from %d input segments; the VCF will have a "
            "header only. Only segments differing from the copy number expected "
            "for this sample's sex and ploidy are exported.",
            len(segments),
        )
    vcf_body = table.to_csv(sep="\t", header=True, index=False, float_format="%.3g")
    return VCF_HEADER, vcf_body


def assign_ci_start_end(segarr, cnarr):
    """Assign ci_left and ci_right coordinates to segments.

    Values for each segment indicate the CI boundary points within that segment,
    i.e. the right CI boundary for the left-side breakpoint (segment start), and
    left CI boundary for the right-side breakpoint (segment end).

    This is a little unintuitive because the CI refers to the breakpoint, not
    the segment, but we're storing the info in an array of segments.

    Calculation: Just use the boundaries of the bins left- and right-adjacent to
    each segment breakpoint. A segment that no bin overlaps has no such
    boundary, and takes NaN -- "no information", as distinct from a breakpoint
    known exactly. Callers must not emit that as a coordinate.
    """
    lefts_rights = (
        (bins.end.iat[0], bins.start.iat[-1]) if len(bins) else (np.nan, np.nan)
        for _seg, bins in cnarr.by_ranges(segarr, mode="outer")
    )
    ci_lefts, ci_rights = zip(*lefts_rights, strict=True)
    return segarr.as_dataframe(segarr.data.assign(ci_left=ci_lefts, ci_right=ci_rights))


def segments2vcf(
    segments: CopyNumArray,
    ploidy: float,
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
    is_sample_female: bool,
) -> Iterator[tuple[str, int, str, str, str, str, str, str, str, str]]:
    """Convert copy number segments to VCF records.

    When the input ``segments`` carry allele-specific columns ``cn1``/``cn2``
    (and optionally ``baf``/``nbaf``) — produced by ``cnvkit.py call`` with
    ``-v VCF`` — the resulting records additionally expose CN1/CN2 as FORMAT
    fields and BAF/BAFN as INFO fields. If at least two copies are expected,
    segments that have completely lost an allele (``cn1 == 0`` or ``cn2 == 0``)
    get an ``LOH`` INFO flag, and those whose total copy number is as expected
    are emitted as ``SVTYPE=CNV`` (``<CNV>`` ALT), surfacing copy-neutral loss of
    heterozygosity that the DUP/DEL-only schema previously hid. See
    ``doc/importexport.rst`` § VCF.
    """
    out_dframe = segments.data.reindex(columns=["chromosome", "end", "log2", "probes"])
    out_dframe["start"] = segments.start.replace(0, 1)

    if "cn" in segments:
        out_dframe["ncopies"] = segments["cn"]
    else:
        abs_dframe = call.absolute_dataframe(
            segments,
            ploidy,
            1.0,
            is_haploid_x_reference,
            diploid_parx_genome,
            is_sample_female,
        )
        out_dframe["ncopies"] = call.round_half_down(abs_dframe["absolute"]).astype(
            "int"
        )
    abs_expect = call.absolute_expect(
        segments, ploidy, diploid_parx_genome, is_sample_female
    )
    idx_losses = out_dframe["ncopies"] < abs_expect

    svlen = segments.end - segments.start
    svlen[idx_losses] *= -1
    out_dframe["svlen"] = svlen

    out_dframe["svtype"] = "DUP"
    out_dframe.loc[idx_losses, "svtype"] = "DEL"

    # FORMAT/genotype shapes are decided per-row inside the emission loop —
    # they depend on whether allele-specific columns are present AND on the
    # per-row SVTYPE (legacy `GT:GQ`-only DEL shape is preserved for the
    # common no-allele-specific case). Project the per-row inputs we need.
    has_allele_specific = "cn1" in segments and "cn2" in segments
    has_baf = "baf" in segments
    has_baf_count = "nbaf" in segments
    if has_allele_specific:
        out_dframe["cn1"] = segments["cn1"]
        out_dframe["cn2"] = segments["cn2"]
    if has_baf:
        out_dframe["baf"] = segments["baf"]
    if has_baf_count:
        out_dframe["nbaf"] = segments["nbaf"]

    has_ci = "ci_left" in segments and "ci_right" in segments
    if has_ci:
        # The breakpoint between consecutive segments k-1 and k is bracketed by
        # the absolute coordinates [ci_right[k-1], ci_left[k]] (see
        # assign_ci_start_end). Each record reports that interval twice against
        # a different anchor -- CIPOS about POS (breakpoint k = i) and CIEND
        # about END (breakpoint k = i+1) -- so every bound is measured from
        # *this* record's anchor, never the neighbouring segment's.
        starts = segments.start.to_numpy()
        ends = segments.end.to_numpy()
        ci_left = segments["ci_left"].to_numpy()
        ci_right = segments["ci_right"].to_numpy()
        # A bound borrowed from the adjacent row is only meaningful when that
        # row lies on the same chromosome. Where it does not, the breakpoint is
        # unbounded on that side and the record's own anchor stands in, giving
        # an offset of 0 -- generalizing the padding the first and last rows
        # already needed. Masking rather than grouping keeps a .cns whose
        # chromosome rows are not contiguous safe: an interleave yields 0
        # instead of pairing two rows that are far apart.
        chroms = segments.chromosome.to_numpy()
        same_chrom = chroms[1:] == chroms[:-1]
        outer_pos = np.where(np.r_[False, same_chrom], np.r_[0, ci_right[:-1]], starts)
        outer_end = np.where(np.r_[same_chrom, False], np.r_[ci_left[1:], 0], ends)
        out_dframe["ci_pos_left"] = outer_pos - starts
        out_dframe["ci_pos_right"] = ci_left - starts
        out_dframe["ci_end_left"] = ci_right - ends
        out_dframe["ci_end_right"] = outer_end - ends

    n_bad_probes = 0
    # Reformat this data to create INFO and genotype
    # TODO be more clever about this
    for out_row, abs_exp in zip(
        out_dframe.itertuples(index=False), abs_expect, strict=True
    ):
        probes_str = _vcf_probes_str(out_row.probes)
        if probes_str is None:
            # Present but not a usable count: a segment file from the buggy
            # v0.7.1 release (#53). Skip the segment, but say so afterward
            # rather than silently emitting a header-only VCF.
            n_bad_probes += 1
            continue

        cn_changed = out_row.ncopies != abs_exp
        # Strict LOH: one parental allele is entirely lost. Allelic imbalance
        # without complete loss (e.g. cn1=2, cn2=1 in a triploid gain) is
        # still surfaced via CN1/CN2, but only true LOH gets the flag —
        # downstream clinical consumers (AnnotSV, etc.) key on that meaning.
        # Where fewer than two copies are expected (chrY, male chrX), there is
        # no second allele to lose.
        is_loh = (
            has_allele_specific
            and abs_exp > 1
            and not pd.isna(out_row.cn1)
            and not pd.isna(out_row.cn2)
            and (int(out_row.cn1) == 0 or int(out_row.cn2) == 0)
        )
        if not cn_changed and not is_loh:
            # Skip regions of neutral copy number with no allelic imbalance.
            continue

        # Per-record SVTYPE: copy-neutral LOH is its own CNV record so
        # existing DUP/DEL parsers do not misclassify it.
        if cn_changed:
            svtype = out_row.svtype  # "DUP" or "DEL", set above
            svlen_out = out_row.svlen
        else:
            svtype = "CNV"
            svlen_out = 0

        if cn_changed and out_row.ncopies > abs_exp:
            gt = "0/1"
            gq = "0"
        elif cn_changed and out_row.ncopies < abs_exp:
            # TODO XXX handle non-diploid ploidies, haploid chroms
            gt = "1/1" if out_row.ncopies == 0 else "0/1"
            gq = probes_str
        else:
            # Copy-neutral LOH: same diploid genotype call, allele identity
            # encoded by CN1/CN2.
            gt = "0/1"
            gq = "0"

        if has_allele_specific:
            cn1_str = "." if pd.isna(out_row.cn1) else str(int(out_row.cn1))
            cn2_str = "." if pd.isna(out_row.cn2) else str(int(out_row.cn2))
            genotype = f"{gt}:{gq}:{out_row.ncopies}:{cn1_str}:{cn2_str}:{probes_str}"
            fmt_str = "GT:GQ:CN:CN1:CN2:CNQ"
        elif svtype == "DEL":
            # Preserve legacy GT:GQ-only shape for losses when no
            # allele-specific data is present.
            genotype = f"{gt}:{gq}"
            fmt_str = "GT:GQ"
        else:
            genotype = f"{gt}:{gq}:{out_row.ncopies}:{probes_str}"
            fmt_str = "GT:GQ:CN:CNQ"

        fields = [
            "IMPRECISE",
            f"SVTYPE={svtype}",
            f"END={out_row.end}",
            f"SVLEN={svlen_out}",
            f"FOLD_CHANGE={2.0**out_row.log2}",
            f"FOLD_CHANGE_LOG={out_row.log2}",
            f"PROBES={probes_str}",
        ]
        if has_baf and not pd.isna(out_row.baf):
            fields.append(f"BAF={out_row.baf:.4g}")
        if has_baf_count and not pd.isna(out_row.nbaf):
            fields.append(f"BAFN={int(out_row.nbaf)}")
        if is_loh:
            fields.append("LOH")
        # A segment with no overlapping bins has no breakpoint confidence
        # interval; omit the field rather than assert a spurious one. Each
        # field fails independently, and the columns are float64 whenever any
        # segment lacked bins, so both bounds are cast explicitly.
        if has_ci:
            for key, lo, hi in (
                ("CIPOS", out_row.ci_pos_left, out_row.ci_pos_right),
                ("CIEND", out_row.ci_end_left, out_row.ci_end_right),
            ):
                if not (pd.isna(lo) or pd.isna(hi)):
                    fields.append(f"{key}={int(lo)},{int(hi)}")
        info = ";".join(fields)

        yield (
            out_row.chromosome,
            out_row.start,
            ".",
            "N",
            f"<{svtype}>",
            ".",
            ".",
            info,
            fmt_str,
            genotype,
        )

    if n_bad_probes:
        logging.warning(
            "Skipped %d of %d segments carrying an unparseable probe count; "
            "was this segment file written by CNVkit v0.7.1?",
            n_bad_probes,
            len(segments),
        )


def _vcf_probes_str(probes: Any) -> str | None:
    """Format a segment's probe count for VCF, or None to skip the segment.

    An absent count -- a .cns written without a ``probes`` column, or with the
    field left blank -- yields ".", the VCF missing value: missing support
    information is not a reason to drop the segment from the export. A count
    that is present but is not a whole number in the range of a VCF ``Integer``
    yields None, skipping the segment, as such values indicate a segment file
    written by the buggy v0.7.1 release (#53).
    """
    if pd.isna(probes):
        return "."
    try:
        count = float(probes)
    except (TypeError, ValueError):
        return None
    # A blank field in any row makes the whole column float-typed, so an intact
    # count can arrive here as 6.0 rather than 6.
    if not count.is_integer() or not 0 <= count < 2**31:
        return None
    return str(int(count))


# _____________________________________________________________________________
# GISTIC


def export_gistic_markers(cnr_fnames):
    """Generate a GISTIC 2.0 "markers" file from a set of .cnr files.

    GISTIC documentation:

    ftp://ftp.broadinstitute.org/pub/GISTIC2.0/GISTICDocumentation_standalone.htm
    https://www.genepattern.org/modules/docs/GISTIC_2.0/7
    https://gdac.broadinstitute.org/runs/analyses__2013_05_23/reports/cancer/KICH-TP/CopyNumber_Gistic2/nozzle.html

    The markers file identifies the marker names and positions of the markers in
    the original dataset (before segmentation). It is a three column,
    tab-delimited file with an optional header. The column headers are:

    (1) Marker Name
    (2) Chromosome
    (3) Marker Position (in bases)

    GISTIC also needs an accompanying SEG file generated from corresponding .cns
    files.
    """
    colnames = ["ID", "CHROM", "POS"]
    out_chunks = []
    # TODO since markers will mostly be the same,
    #   detect duplicates & exclude them
    # seen_marker_ids = None
    for fname in cnr_fnames:
        cna = read_cna(fname)
        marker_ids = cna.labels()
        tbl = pd.concat(
            [
                pd.DataFrame(
                    {
                        "ID": marker_ids,
                        "CHROM": cna.chromosome,
                        "POS": cna.start + 1,
                    },
                    columns=colnames,
                ),
                pd.DataFrame(
                    {
                        "ID": marker_ids,
                        "CHROM": cna.chromosome,
                        "POS": cna.end,
                    },
                    columns=colnames,
                ),
            ],
            ignore_index=True,
        )
        out_chunks.append(tbl)
    return pd.concat(out_chunks).drop_duplicates()


# _____________________________________________________________________________
# THetA


def export_theta(
    tumor_segs: CopyNumArray, normal_cn: CopyNumArray | None
) -> pd.DataFrame:
    """Convert tumor segments and normal .cnr or reference .cnn to THetA input.

    Follows the THetA segmentation import script but avoid repeating the
    pileups, since we already have the mean depth of coverage in each target
    bin.

    The options for average depth of coverage and read length do not matter
    crucially for proper operation of THetA; increased read counts per bin
    simply increase the confidence of THetA's results.

    THetA2 input format is tabular, with columns:
        ID, chrm, start, end, tumorCount, normalCount

    where chromosome IDs ("chrm") are integers 1 through 24.
    """
    out_columns = ["#ID", "chrm", "start", "end", "tumorCount", "normalCount"]
    if not tumor_segs:
        return pd.DataFrame(columns=out_columns)

    # Drop any chromosomes that are not integer or XY
    # THetA hard-codes X & Y, so we can, too
    #  xy_names = (["chrX", "chrY"]
    #              if tumor_segs.chromosome.iat[0].startswith('chr')
    #              else ["X", "Y"])
    # NB: THetA2 now apparently just drops X and Y (#153)
    xy_names: list[str] = []
    tumor_segs = tumor_segs.autosomes(also=xy_names)
    if normal_cn:
        normal_cn = normal_cn.autosomes(also=xy_names)

    table = tumor_segs.data.reindex(columns=["start", "end"])

    # Convert chromosome names to 1-based integer indices
    chr2idx = {c: i + 1 for i, c in enumerate(tumor_segs.chromosome.drop_duplicates())}
    table["chrm"] = tumor_segs.chromosome.map(chr2idx)
    # Unique string identifier for each row, e.g. "start_1_93709:end_1_19208166"
    table["#ID"] = [
        f"start_{row.chrm}_{row.start}:end_{row.chrm}_{row.end}"
        for row in table.itertuples(index=False)
    ]

    # Calculate/estimate per-segment read counts in tumor and normal samples
    ref_means, nbins = ref_means_nbins(tumor_segs, normal_cn)
    table["tumorCount"] = theta_read_counts(tumor_segs.log2, nbins)
    table["normalCount"] = theta_read_counts(ref_means, nbins)
    return table[out_columns]


def ref_means_nbins(
    tumor_segs: CopyNumArray, normal_cn: CopyNumArray | None
) -> tuple[ndarray, pd.Series]:
    """Extract segments' reference mean log2 values and probe counts.

    Code paths::

        wt_mdn  wt_old  probes  norm -> norm, nbins
        +       *       *       -       0,  wt_mdn
        -       +       +       -       0,  wt_old * probes
        -       +       -       -       0,  wt_old * size?
        -       -       +       -       0,  probes
        -       -       -       -       0,  size?

        +       -       +       +       norm, probes
        +       -       -       +       norm, bin counts
        -       +       +       +       norm, probes
        -       +       -       +       norm, bin counts
        -       -       +       +       norm, probes
        -       -       -       +       norm, bin counts
    """
    if normal_cn:
        log2s_in_segs = [bins["log2"] for _seg, bins in normal_cn.by_ranges(tumor_segs)]
        # For the normal/reference bin count, take the mean of the bin values
        # within each segment so that segments match between tumor and normal.
        # ENH: weighted mean, like genemetrics
        ref_means = np.array([s.mean() for s in log2s_in_segs])
        if "probes" in tumor_segs:
            nbins = tumor_segs["probes"]
        else:
            nbins = np.array([len(s) for s in log2s_in_segs])
    else:
        # Assume neutral reference log2 across all segments
        # (weights already account for reference log2)
        ref_means = np.zeros(len(tumor_segs))
        if "weight" in tumor_segs and (tumor_segs["weight"] > 1.0).any():
            # Segment weights are already multiplied by probe counts
            nbins = tumor_segs["weight"]
            # Rescale to average 1.0 (we'll do the same below, too)
            nbins /= nbins.max() / nbins.mean()
        else:
            if "probes" in tumor_segs:
                nbins = tumor_segs["probes"]
            else:
                logging.warning(
                    "No probe counts in tumor segments file and no "
                    "normal reference given; guessing normal "
                    "read-counts-per-segment from segment sizes"
                )
                sizes = tumor_segs.end - tumor_segs.start
                nbins = sizes / sizes.mean()
            if "weight" in tumor_segs:
                # Already checked -- these are old-style weights that were not
                # multiplied by `probes` originally
                nbins *= tumor_segs["weight"] / tumor_segs["weight"].mean()
    return ref_means, nbins


def theta_read_counts(
    log2_ratio: pd.Series | ndarray,
    nbins: pd.Series,
    # These scaling factors don't meaningfully affect
    # THetA's calculation unless they're too small
    avg_depth: int = 500,
    avg_bin_width: int = 200,
    read_len: int = 100,
) -> pd.Series:
    """Calculate segments' read counts from log2-ratios.

    Math:
        nbases = read_length * read_count
    and
        nbases = bin_width * read_depth
    where
        read_depth = read_depth_ratio * avg_depth

    So:
        read_length * read_count = bin_width * read_depth
        read_count = bin_width * read_depth / read_length
    """
    read_depth = (2**log2_ratio) * avg_depth
    read_count = nbins * avg_bin_width * read_depth / read_len
    return read_count.round().fillna(0).astype("int")


def export_theta_snps(varr: VariantArray) -> Iterator[pd.DataFrame]:
    """Generate THetA's SNP per-allele read count "formatted.txt" files."""
    # Drop any chromosomes that are not integer or XY
    prefix = detect_chr_prefix(varr.chromosome.unique())
    varr = varr.autosomes(also=[f"{prefix}X", f"{prefix}Y"])
    # Skip indels
    varr = varr[(varr["ref"].str.len() == 1) & (varr["alt"].str.len() == 1)]
    # Drop rows with any NaN
    varr.data = varr.data.dropna(subset=["depth", "alt_count"])
    if "n_depth" in varr and "n_alt_count" in varr:
        varr.data = varr.data.dropna(subset=["n_depth", "alt_count"])
    # Avoid weird situation I've seen on alt contigs
    varr = varr[varr["depth"] >= varr["alt_count"]]
    # Reformat for THetA2
    for depth_key, alt_key in (("depth", "alt_count"), ("n_depth", "n_alt_count")):
        # Extract the SNP allele counts that THetA2 uses
        table = varr.data.reindex(columns=("chromosome", "start", depth_key, alt_key))
        table = (
            table.assign(ref_depth=table[depth_key] - table[alt_key])
            .reindex(columns=("chromosome", "start", "ref_depth", alt_key))
            .dropna()
        )
        table["ref_depth"] = table["ref_depth"].astype("int")
        table[alt_key] = table[alt_key].astype("int")
        table.columns = ["#Chrm", "Pos", "Ref_Allele", "Mut_Allele"]
        yield table


# _____________________________________________________________________________

EXPORT_FORMATS = {
    "cdt": fmt_cdt,
    # 'gct': fmt_gct,
    "gistic": export_gistic_markers,
    "jtv": fmt_jtv,
    "nexus-basic": export_nexus_basic,
    "nexus-ogt": export_nexus_ogt,
    "seg": export_seg,
    "theta": export_theta,
    "vcf": export_vcf,
}
