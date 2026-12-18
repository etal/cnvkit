"""Variant Call Format (VCF) for SNV loci."""

from __future__ import annotations

import collections
import logging
import math
import os
from itertools import chain
from typing import TYPE_CHECKING, Any, TypeVar

import numpy as np
import pandas as pd

from skgenome._pysam import PYSAM_INSTALL_MSG

from . import vcfspan

if TYPE_CHECKING:
    from collections.abc import Iterator

    from pysam.libcbcf import (
        VariantFile,
        VariantRecord,
        VariantRecordSample,
    )

_D = TypeVar("_D")

# Strelka reports per-base counts (tier1, tier2) instead of GT/AD (#943)
_STRELKA_TIER1_FIELD = {"A": "AU", "C": "CU", "G": "GU", "T": "TU"}


def read_vcf(
    infile: str,
    sample_id: str | None = None,
    normal_id: str | None = None,
    min_depth: int | None = None,
    skip_reject: bool = False,
    skip_somatic: bool = False,
) -> pd.DataFrame:
    """Read one tumor-normal pair or unmatched sample from a VCF file.

    By default, return the first tumor-normal pair or unmatched sample in the
    file.  If `sample_id` is a string identifier, return the (paired or single)
    sample  matching that ID.  If `sample_id` is a positive integer, return the
    sample or pair at that index position, counting from 0.

    Samples without a ``GT`` genotype field (e.g. Strelka somatic calls) are
    tolerated: zygosity is then inferred from the alternate-allele frequency.
    """
    try:
        import pysam  # noqa: PLC0415  # lazy: keep targeted ImportError message
    except ImportError:
        raise ImportError(
            f"pysam is required for reading VCF files. {PYSAM_INSTALL_MSG}"
        ) from None
    if not isinstance(infile, (str, os.PathLike)):
        # pysam requires a path on disk; an open file handle can't be parsed
        raise ValueError(
            f"Must give a VCF filename, not an open file handle: {infile!r}"
        )
    try:
        vcf_reader = pysam.VariantFile(infile)
    except (OSError, ValueError) as exc:
        # e.g. a malformed header (FORMAT column declared but no samples, #680)
        raise ValueError(f"Could not read VCF file {infile!r}: {exc}") from exc
    if vcf_reader.header.samples:
        sid, nid = _choose_samples(vcf_reader, sample_id, normal_id)
        logging.info(
            "Selected test sample %s and control sample %s",
            sid,
            nid if nid else "",
        )
        # NB: in-place
        vcf_reader.subset_samples(list(filter(None, (sid, nid))))
    else:
        logging.warning("VCF file %s has no sample genotypes", infile)
        sid = sample_id  # type: ignore[assignment]
        nid = None

    columns = [
        "chromosome",
        "start",
        "end",
        "ref",
        "alt",
        "somatic",
        "zygosity",
        "depth",
        "alt_count",
    ]
    if nid:
        columns.extend(["n_zygosity", "n_depth", "n_alt_count"])

    rows = _parse_records(vcf_reader, sid, nid, skip_reject)
    table = pd.DataFrame.from_records(rows, columns=columns)
    table["alt_freq"] = table["alt_count"] / table["depth"]
    if nid:
        table["n_alt_freq"] = table["n_alt_count"] / table["n_depth"]
    # Fill missing genotype/depth/count fields with 0, but leave allele
    # *frequencies* as NaN: a het call with no allele counts has an unknown
    # (not zero) frequency, and coercing it to 0 pins mirrored BAF to 0 over
    # the whole region (#407). NaN is excluded by the np.nanmedian aggregation.
    freq_cols = {"alt_freq", "n_alt_freq"}
    fill_cols = [c for c in table.columns[6:] if c not in freq_cols]
    table = table.fillna(dict.fromkeys(fill_cols, 0.0))
    # Filter out records as requested
    cnt_depth = cnt_som = 0
    if min_depth:
        if table["depth"].any():
            dkey = "n_depth" if "n_depth" in table.columns else "depth"
            idx_depth = table[dkey] >= min_depth
            cnt_depth = (~idx_depth).sum()
            table = table[idx_depth]
        else:
            logging.warning("Depth info not available for filtering")
    if skip_somatic:
        # If there are no records, the column's dtype is object; indexing by it
        # would then select columns, i.e. none, instead of rows
        idx_som = table["somatic"].astype(bool)
        cnt_som = idx_som.sum()
        table = table[~idx_som]
    logging.info(
        "Loaded %d records; skipped: %d somatic, %d depth",
        len(table),
        cnt_som,
        cnt_depth,
    )
    # return sid, nid, table
    return table


def _choose_samples(
    vcf_reader: VariantFile, sample_id: str | None, normal_id: str | None
) -> tuple[str, str | None]:
    """Pick the tumor sample, and its matched normal if there is one.

    The caller's IDs outrank the header. A PEDIGREE (or MuTect/Mutect2) tag
    supplies whichever half of the pair was not named: both halves given are
    taken at face value, a normal alone draws the tumor declared against it,
    a sample alone draws the normal declared for it, and neither given falls
    back to the declared pair -- or, with nothing declared, to every sample as
    an unpaired tumor. Overriding a declared pairing is legitimate but worth
    saying out loud, so it is logged.
    """
    vcf_samples = list(vcf_reader.header.samples)
    if isinstance(sample_id, int):  # type: ignore[unreachable]
        sample_id = vcf_samples[sample_id]  # type: ignore[unreachable]
    if isinstance(normal_id, int):  # type: ignore[unreachable]
        normal_id = vcf_samples[normal_id]  # type: ignore[unreachable]
    for sid in (sample_id, normal_id):
        if sid and sid not in vcf_samples:
            raise IndexError(f"Specified sample {sid} not in VCF file")
    if sample_id and sample_id == normal_id:
        raise IndexError(
            f"Sample {sample_id} cannot be its own matched normal; name a "
            "different normal, or omit it to analyze the sample unpaired"
        )
    peds = list(_parse_pedigrees(vcf_reader))
    pairs: list[tuple[str, str | None]]
    if sample_id and normal_id:
        # Both halves given: take the pair at face value. Deleted in 2016 by a
        # restructuring that nobody noticed for nine years -- keep it.
        pairs = [(sample_id, normal_id)]
    elif normal_id:
        # Prefer the declared tumor for this normal, so that naming the normal
        # of one declared pair does not draw a tumor out of another.
        pairs = [(t, n) for t, n in peds if n == normal_id]
        if not pairs:
            # All/any other samples are tumors paired with this normal
            other_ids = [s for s in vcf_samples if s != normal_id]
            if not other_ids:
                raise IndexError(
                    f"No other sample in VCF besides the specified normal {normal_id}; "
                    + "did you mean to use this as the sample_id instead?"
                )
            pairs = [(oid, normal_id) for oid in other_ids]
    elif peds:
        # Trust the PEDIGREE tag
        pairs = list(peds)
    else:
        # All samples are unpaired tumors
        pairs = [(sid, None) for sid in vcf_samples]
    if sample_id:
        # Keep only the specified tumor/test sample
        pairs = [(s, n) for s, n in pairs if s == sample_id]
    if not pairs:
        # Only reachable when the header declares pairings and none names
        # sample_id as its tumor: salvage it as an unpaired one.
        pairs = [(sample_id, None)]  # type: ignore[list-item]
    for sid in {s for s in chain(*pairs) if s is not None}:
        _confirm_unique(sid, vcf_samples)

    sid, nid = pairs[0]
    if peds and (sid, nid) not in peds:
        declared = "; ".join(f"tumor '{t}' / normal '{n}'" for t, n in peds)
        if nid:
            logging.warning(
                "WARNING: Using tumor sample '%s' with the specified normal "
                "sample '%s', overriding the tumor-normal pairing declared in "
                "the VCF header (%s)",
                sid,
                nid,
                declared,
            )
        else:
            logging.warning(
                "WARNING: Analyzing sample '%s' as unpaired: it is not the "
                "tumor of any tumor-normal pairing declared in the VCF header "
                "(%s)",
                sid,
                declared,
            )
    if len(pairs) > 1:
        if nid:
            logging.warning(
                "WARNING: Returning the first of %d tumor-normal pairs: '%s' / '%s'",
                len(pairs),
                sid,
                nid,
            )
        else:
            logging.warning(
                "WARNING: VCF file contains multiple samples; "
                "returning the first sample '%s'",
                sid,
            )

    return sid, nid


def _parse_pedigrees(vcf_reader: VariantFile) -> Iterator[tuple[str, str]]:
    """Extract tumor/normal pair sample IDs from the VCF header.

    Return an iterable of (tumor sample ID, normal sample ID).
    """
    meta = collections.defaultdict(list)
    for hr in vcf_reader.header.records:
        if hr.key and hr.key not in ("ALT", "FILTER", "FORMAT", "INFO", "contig"):
            meta[hr.key].append(dict(hr.items()))
    # Prefer the standard tag
    if "PEDIGREE" in meta:
        for tag in meta["PEDIGREE"]:
            if "Derived" in tag:
                sample_id = tag["Derived"]
                normal_id = tag["Original"]
                logging.debug(
                    "Found tumor sample %s and normal sample %s "
                    "in the VCF header PEDIGREE tag",
                    sample_id,
                    normal_id,
                )
                yield sample_id, normal_id
    # GATK Mutect and Mutect2 imply paired tumor & normal IDs
    elif "GATKCommandLine" in meta:
        # GATK 3.0(?) and earlier
        for tag in meta["GATKCommandLine"]:
            if tag.get("ID") == "MuTect":  # any others OK?
                options = dict(
                    kv.split("=", 1)
                    for kv in (tag["CommandLineOptions"].strip('"').split())
                    if "=" in kv
                )
                sample_id = options.get("tumor_sample_name")  # type: ignore[assignment]
                normal_id = options["normal_sample_name"]
                logging.debug(
                    "Found tumor sample %s and normal sample "
                    "%s in the MuTect VCF header",
                    sample_id,
                    normal_id,
                )
                yield sample_id, normal_id  # type: ignore[misc]
    elif "GATKCommandLine.MuTect2" in meta:
        # GATK 3+ metadata is suboptimal.
        # Apparent T/N convention: The samples are just renamed TUMOR and
        # NORMAL, listed in arbitrary order. Metadata is data! We have always
        # been at war with metadata! (#195)
        # Mutect2 can also run in tumor-only mode (safe fallback)
        if len(vcf_reader.header.samples) == 2:
            sample_ids = tuple(vcf_reader.header.samples)
            if sample_ids == ("NORMAL", "TUMOR"):
                yield ("TUMOR", "NORMAL")
            else:
                yield sample_ids  # type: ignore[misc]


def _confirm_unique(sample_id: str, samples: list[str]) -> None:
    occurrences = [s for s in samples if s == sample_id]
    if len(occurrences) != 1:
        raise IndexError(f"Did not find a single sample ID '{sample_id}' in: {samples}")


def _parse_records(
    records: VariantFile, sample_id: str, normal_id: str | None, skip_reject: bool
) -> Iterator[Any]:
    """Parse VCF records into DataFrame rows.

    Apply filters to skip records with low depth, homozygosity, the REJECT
    flag, or the SOMATIC info field.
    """
    cnt_reject = 0  # For logging
    # Hoisted: htslib admits an undeclared INFO key mid-parse, so asking the
    # header per record costs more than the lookup it would save -- and for
    # SOMATIC, only the header as opened says whether the file declared it.
    has_svlen = "SVLEN" in records.header.info
    somatic_declared = "SOMATIC" in records.header.info
    for record in records:
        if (
            skip_reject
            and record.filter
            and len(record.filter) > 0
            and len(set(record.filter) - {".", "PASS", "KEEP"})
        ):
            cnt_reject += 1
            continue

        if record.samples:
            sample = record.samples[sample_id]
            try:
                depth, zygosity, alt_count = _extract_genotype(sample, record)
                if normal_id:
                    normal = record.samples[normal_id]
                    n_depth, n_zygosity, n_alt_count = _extract_genotype(normal, record)
            except Exception as exc:
                logging.error(
                    "Skipping %s:%d %s @ %s; %s",
                    record.chrom,
                    record.pos,
                    record.ref,
                    sample_id,
                    exc,
                )
                raise
        else:
            # Assume unpaired tumor; take DP, AF from INFO (e.g. LoFreq)
            depth = _info_scalar(record, "DP", 0.0)
            alt_freq = _info_scalar(record, "AF", 0.0)
            if alt_freq:
                alt_count = round(alt_freq * depth)
                # NB: No genotype, so crudely guess from allele frequency
                zygosity = _zygosity_from_freq(alt_freq)
            else:
                alt_count = 0
                zygosity = 0.0

        # SOMATIC is a flag, set by presence alone, and htslib reads a bare
        # key the header never declared as a string with the value None. A
        # declared key keeps its value, so a file that types it as an integer
        # can still write SOMATIC=0.
        is_som = "SOMATIC" in record.info and (
            not somatic_declared or bool(record.info["SOMATIC"])
        )
        # Split multiallelics?
        # XXX Ensure sample genotypes are handled properly
        start = record.start
        # The record reaches as far as the furthest of its reference allele,
        # a declared END, and an SVLEN against an allele that replaces
        # reference. `record.stop` is a floor rather than the answer: it
        # already carries END, and what an older htslib leaves out of it is
        # exactly what the other two terms supply. See `vcfspan`.
        end = max(record.stop, start + len(record.ref or ""))
        if has_svlen and record.alts:
            span = vcfspan.svlen_span(record.alts, _info_values(record, "SVLEN"))
            end = max(end, start + span)
        if record.alts:
            for alt in record.alts:
                if alt == "<NON_REF>":
                    # gVCF placeholder -- not a real allele
                    continue
                row = (
                    record.chrom,
                    start,
                    end,
                    record.ref,
                    alt,
                    is_som,
                    zygosity,
                    depth,
                    alt_count,
                )
                if normal_id:
                    row += (n_zygosity, n_depth, n_alt_count)  # type: ignore[assignment]
                yield row

    if cnt_reject:
        logging.info("Filtered out %d records", cnt_reject)


def _extract_genotype(
    sample: VariantRecordSample, record: VariantRecord
) -> tuple[int | float, float, int | float]:
    depth = _get_depth(sample, record)
    alt_count = _get_alt_count(sample, record)
    zygosity = _get_zygosity(sample, depth, alt_count)
    return depth, zygosity, alt_count


def _get_depth(sample: VariantRecordSample, record: VariantRecord) -> int | float:
    """Get the total read depth at a sample's locus."""
    if "DP" in sample:
        return _format_value(sample, "DP")  # type: ignore[no-any-return]
    allele_depths = _format_value(sample, "AD", per_allele=True)
    if isinstance(allele_depths, tuple):
        return _safesum(allele_depths)
    # SV or not called, probably -- _info_scalar yields NaN for those too
    return _info_scalar(record, "DP", np.nan)


def _get_zygosity(
    sample: VariantRecordSample, depth: int | float, alt_count: int | float
) -> float:
    """Get the zygosity (0=hom-ref, 0.5=het, 1=hom-alt) of a sample's genotype.

    Use the explicit GT call when present and complete; otherwise -- when GT is
    absent (e.g. Strelka, #943) or a no-call (``./.``) -- infer it from the
    alternate-allele frequency.
    """
    if "GT" in sample:
        gt = tuple(sample["GT"])
        # pysam reports a no-call allele as None; it is a missing-allele
        # placeholder, not a distinct allele, so don't count it as one
        # (gh-9vv). Classify by the alleles that were actually called.
        called = set(gt) - {None}
        has_nocall = None in gt
        # A complete no-call ('./.', i.e. nothing called) carries no genotype,
        # so fall through to frequency inference rather than guessing.
        if called:
            if 0 in called:
                # A REF allele was called -- het only if an ALT was too
                # ('0/1'); '0/0' and the partial '0/.' (no ALT evidence)
                # are hom-ref.
                return 0.5 if len(called) > 1 else 0.0
            # Only ALT allele(s) called. '1/1' (and '1/2') are unambiguous,
            # but a partial '1/.' leaves the other allele unknown; real
            # ensemble VCFs show these lean heterozygous, so keep them het.
            if has_nocall:
                return 0.5
            return 0.5 if len(called) > 1 else 1.0
    # No (complete) genotype call -- guess from allele frequency, if we have it
    if (
        depth
        and not np.isnan(depth)
        and alt_count is not None
        and not np.isnan(alt_count)
    ):
        return _zygosity_from_freq(alt_count / depth)
    return 0.0


def _zygosity_from_freq(alt_freq: float) -> float:
    """Crudely guess zygosity from an alternate-allele frequency."""
    if alt_freq < 0.25:
        return 0.0
    if alt_freq < 0.75:
        return 0.5
    return 1.0


def _get_alt_count(sample: VariantRecordSample, record: VariantRecord) -> int | float:
    """Get the alternative allele count from a sample in a VCF record."""
    allele_depths = _format_value(sample, "AD", per_allele=True)
    if allele_depths not in (None, (None,)):
        # GATK and other callers: (ref depth, alt depth)
        if isinstance(allele_depths, tuple):
            # Ensure we have alternative alleles and thus two AD values
            # ref only calls in GATK can be missing these
            # 1       49515   .       G       .       50.80   .       AN=2;DP=34;MQ=40.01  GT:AD:DP:MMQ  0/0:34:34:.
            alt_count = allele_depths[1] if len(allele_depths) > 1 else 0.0
        # VarScan declares AD as Number=1 and writes the alt depth alone
        else:
            alt_count = allele_depths
    elif (clc_depths := _format_value(sample, "CLCAD2", per_allele=True)) not in (
        None,
        (None,),
    ):
        # Qiagen CLC Genomics Server -- (ref depth, alt depth) like GATK's AD,
        # and likewise a lone value is the reference depth of a ref-only call
        if isinstance(clc_depths, tuple) and len(clc_depths) > 1:
            alt_count = clc_depths[1]
        else:
            alt_count = 0.0
    elif "AO" in sample:
        alt_obs = _format_value(sample, "AO")
        if isinstance(alt_obs, tuple):
            alt_count = _safesum(alt_obs)
        elif alt_obs:
            alt_count = alt_obs
        else:
            alt_count = 0.0
    else:
        alt_count = _strelka_alt_count(sample, record)
    return alt_count


def _strelka_alt_count(
    sample: VariantRecordSample, record: VariantRecord
) -> int | float:
    """Get the alt-allele count from Strelka's per-base tier-1 counts.

    Strelka SNV VCFs report AU/CU/GU/TU (counts of A/C/G/T alleles in tiers
    1,2) rather than AD. Return the tier-1 count for the (first) ALT base, or
    NaN if unavailable (e.g. indels, which use a different layout).
    """
    if not record.alts:
        return np.nan
    field = _STRELKA_TIER1_FIELD.get(record.alts[0].upper())
    if field is not None and field in sample:
        value = _format_value(sample, field)
        # tier-1 count is the first of the (tier1, tier2) pair
        return value[0] if isinstance(value, tuple) else value  # type: ignore[no-any-return]
    return np.nan


def _info_scalar(record: VariantRecord, key: str, default: int | float) -> int | float:
    """Get one number from a VCF record's INFO field, or `default`.

    INFO values are only as well-typed as the file's header lets them be:
    pysam yields a tuple for any Number=A/R/G/. field, None for a '.' missing
    value, and -- for a key the header never declares, which htslib admits
    with a warning as Type=String -- a string. Reduce each of those to the one
    number this module reads; see `_as_number` for what counts as one.
    """
    # NB: `in` tolerates a key the header never declares; `.get` raises
    # ValueError('Invalid header') for it rather than returning the default
    if key not in record.info:
        return default
    value = record.info[key]
    if isinstance(value, tuple):
        # One value per ALT, but a row carries one per record: take the first
        value = value[0] if value else None
    return _as_number(value, default)


def _format_value(
    sample: VariantRecordSample, key: str, *, per_allele: bool = False
) -> Any:
    """Get a sample's FORMAT value with the types its header should have given.

    A key the header never declares arrives as text, including the '.'
    missing marker, and as a tuple of text where it holds several values;
    a declared one arrives as a number, or None where missing. Reduce the
    former to the latter, value by value, so that each caller's own tests
    for a missing value and its own indexing -- the second of AD, the first
    of Strelka's tiers, the sum of AO -- apply to both alike.

    With `per_allele`, for a key holding one value per allele (Number=R),
    a lone undeclared value is returned as the one-element tuple that
    declaration would have produced: it is the reference allele's value,
    and as a bare number it would be mistaken for a single-valued field.

    Unlike `record.info`, `sample.get` returns None for an absent key
    whether or not the header declares it, so no `in` guard is needed.
    """
    value = sample.get(key)
    if isinstance(value, tuple):
        return tuple(_as_number(v, None) for v in value)
    if per_allele and isinstance(value, str):
        return (_as_number(value, None),)
    return _as_number(value, None)


def _as_number(value: object, default: _D) -> int | float | _D:
    """Reduce one INFO or FORMAT value to a finite number, or `default`.

    Text is parsed, and text that is not a number is missing, as htslib
    treats a declared numeric field it cannot parse. A non-finite value is
    missing too: no depth, count or frequency is infinite or NaN, and
    passing one on fails in `round()` or fabricates an allele frequency.
    """
    # Coerce only strings; widening a declared integer would widen the column
    if isinstance(value, str):
        try:
            value = float(value)
        except ValueError:
            return default
    if isinstance(value, (int, float)) and math.isfinite(value):
        return value
    return default


def _info_values(record: VariantRecord, key: str) -> tuple[object, ...]:
    """Get every value of a VCF record's INFO field, or nothing.

    The sibling of `_info_scalar` for a field that is genuinely one value per
    ALT allele, where taking the first would answer for the wrong allele, and
    carrying the same guard for the same reason. A multi-valued field always
    arrives as a tuple, whatever the header made of its type, so a lone value
    is wrapped rather than split; a key the header omits entirely does not
    reach here, the caller having settled that once per file.
    """
    if key not in record.info:
        return ()
    value = record.info[key]
    return value if isinstance(value, tuple) else (value,)


def _safesum(tup: tuple[int | float | None, ...]) -> int | float:
    return sum(filter(None, tup))


# _____________________________________________________________________


def write_vcf(dframe):
    """Variant Call Format (VCF) for SV loci."""
    return NotImplemented
    # See export.export_vcf()
