#!/usr/bin/env python
"""Tests for the 'purity' command: tumor purity and ploidy estimation."""

import logging

import numpy as np
import pandas as pd
import pytest

import cnvlib
from cnvlib import cnary, commands, purity, vary
from skgenome import tabio

AUTOSOMES = [f"chr{i}" for i in range(1, 23)]
SNPS_PER_SEGMENT = 40
SNP_DEPTH = 100

# A near-diploid tumor: most of the genome at two copies, with single-copy
# losses and gains, copy-neutral LOH, and a balanced tetrasomy.
NEAR_DIPLOID = [(2, 1)] * 14 + [(1, 0)] * 3 + [(3, 1)] * 3 + [(2, 0)] * 2 + [(4, 2)] * 2
# A genome-doubled tumor: the baseline is four copies, and no segment has
# fewer than two.
GENOME_DOUBLED = (
    [(4, 2)] * 12 + [(4, 1)] * 3 + [(4, 0)] * 3 + [(3, 1)] * 3 + [(2, 0)] * 3
)
FLAT = [(2, 1)] * 24


def expected_ratio(total, tumor_purity, baseline):
    """Linear copy ratio of a segment, relative to the baseline copy number."""
    return (tumor_purity * total + 2 * (1 - tumor_purity)) / (
        tumor_purity * baseline + 2 * (1 - tumor_purity)
    )


def expected_minor_baf(total, minor, tumor_purity):
    """Minor-allele frequency of a heterozygous SNP in a segment."""
    return (tumor_purity * minor + 1 - tumor_purity) / (
        tumor_purity * total + 2 * (1 - tumor_purity)
    )


def make_tumor(states, tumor_purity, baseline=2, noise=0.02, extra_segments=()):
    """Segments and heterozygous SNP read counts for a clonal tumor/normal mix.

    Each (total, minor) state becomes one 10 Mb segment on an autosome, with
    its log2 ratio placed relative to `baseline` copies, the copy number that
    CNVkit's median centering puts at log2 = 0. `extra_segments` adds
    (chromosome, log2) segments without SNPs, e.g. on a sex chromosome.
    """
    rng = np.random.default_rng(0)
    seg_rows = []
    var_rows = []
    for i, (total, minor) in enumerate(states):
        chrom = AUTOSOMES[i % len(AUTOSOMES)]
        start = (i // len(AUTOSOMES)) * 10_000_000
        end = start + 10_000_000
        log2 = np.log2(expected_ratio(total, tumor_purity, baseline))
        seg_rows.append((chrom, start, end, "-", log2 + rng.normal(0, noise), 500))
        minor_baf = expected_minor_baf(total, minor, tumor_purity)
        for j in range(SNPS_PER_SEGMENT):
            alt_frac = minor_baf if j % 2 else 1 - minor_baf
            alt_count = int(rng.binomial(SNP_DEPTH, alt_frac))
            pos = start + 1000 + j * 100_000
            var_rows.append(
                (
                    chrom,
                    pos,
                    pos + 1,
                    "A",
                    "G",
                    0.5,
                    SNP_DEPTH,
                    alt_count,
                    alt_count / SNP_DEPTH,
                )
            )
    for k, (chrom, log2) in enumerate(extra_segments):
        start = k * 10_000_000
        seg_rows.append((chrom, start, start + 10_000_000, "-", log2, 500))
    segments = cnary.CopyNumArray(
        pd.DataFrame(
            seg_rows,
            columns=["chromosome", "start", "end", "gene", "log2", "probes"],
        )
    )
    segments.sort()
    variants = vary.VariantArray(
        pd.DataFrame(
            var_rows,
            columns=[
                "chromosome",
                "start",
                "end",
                "ref",
                "alt",
                "zygosity",
                "depth",
                "alt_count",
                "alt_freq",
            ],
        )
    )
    variants.sort()
    return segments, variants


def best(result):
    """Purity and ploidy of the first (reported) row."""
    return result["purity"].iloc[0], result["ploidy"].iloc[0]


# Estimation on synthetic tumors -----------------------------------------------


def test_near_diploid_with_allele_counts():
    segments, variants = make_tumor(NEAR_DIPLOID, 0.6)
    pur, plo = best(purity.do_purity(segments, variants))
    assert pur == pytest.approx(0.6, abs=0.03)
    assert plo == pytest.approx(2.0, abs=0.15)


def test_near_diploid_from_copy_ratios_alone():
    segments, _ = make_tumor(NEAR_DIPLOID, 0.6)
    pur, plo = best(purity.do_purity(segments))
    assert pur == pytest.approx(0.6, abs=0.03)
    assert plo == pytest.approx(2.0, abs=0.15)


def test_genome_doubled_tumor_with_allele_counts():
    """Allele counts outweigh the preference for ploidy 2."""
    segments, variants = make_tumor(GENOME_DOUBLED, 0.7, baseline=4)
    pur, plo = best(purity.do_purity(segments, variants))
    assert pur == pytest.approx(0.7, abs=0.03)
    assert plo == pytest.approx(4.0, abs=0.15)


def test_genome_doubled_tumor_from_copy_ratios_alone():
    """Without allele counts, the ploidy-2 equivalent solution is reported.

    Adding k copies to every segment and to the ploidy leaves every copy ratio
    unchanged when 2(1 - p)/p decreases by k. For p = 0.7 at ploidy 4, the
    equivalent solution at ploidy 2 has 2(1 - p')/p' = 2(0.3)/0.7 + 2.

    Only 6 of the 24 segments differ from the baseline here, so copy ratios
    alone place purity less precisely than in the other cases.
    """
    segments, _ = make_tumor(GENOME_DOUBLED, 0.7, baseline=4)
    equivalent = 2 / (2 + 2 * 0.3 / 0.7 + 2)
    pur, plo = best(purity.do_purity(segments))
    assert pur == pytest.approx(equivalent, abs=0.06)
    assert plo == pytest.approx(2.0, abs=0.15)
    # Stating the expected ploidy selects the true solution instead
    pur, plo = best(purity.do_purity(segments, expected_ploidy=4))
    assert pur == pytest.approx(0.7, abs=0.06)
    assert plo == pytest.approx(4.0, abs=0.15)


def test_expected_ploidy_selects_ratio_equivalent_solution():
    segments, _ = make_tumor(NEAR_DIPLOID, 0.6)
    equivalent = 2 / (2 + 2 * 0.4 / 0.6 - 1)
    pur, plo = best(purity.do_purity(segments, expected_ploidy=3))
    assert pur == pytest.approx(equivalent, abs=0.03)
    assert plo == pytest.approx(3.0, abs=0.15)


# Fallback when copy-number changes are too weak ------------------------------


@pytest.mark.parametrize("with_vcf", [False, True])
def test_flat_genome_reports_full_purity(with_vcf, caplog):
    segments, variants = make_tumor(FLAT, 0.6, noise=0.05)
    with caplog.at_level(logging.WARNING):
        result = purity.do_purity(segments, variants if with_vcf else None)
    assert best(result) == (1.0, 2.0)
    assert "too weak" in caplog.text
    # The fallback row replaces the grid's own row at the same point
    assert not result.duplicated(["purity", "ploidy"]).any()


def test_fallback_uses_expected_ploidy():
    segments, _ = make_tumor(FLAT, 0.6, noise=0.05)
    result = purity.do_purity(segments, expected_ploidy=3)
    assert best(result) == (1.0, 3.0)


def test_sex_chromosomes_are_ignored():
    """A deviation on chrX alone is not evidence of tumor content."""
    segments, _ = make_tumor(FLAT, 0.6, extra_segments=[("chrX", -0.5)] * 4)
    assert best(purity.do_purity(segments)) == (1.0, 2.0)


def test_normal_sample_fixture_reports_full_purity():
    segments = cnvlib.read("formats/f-on-f.cns")
    assert best(purity.do_purity(segments)) == (1.0, 2.0)


def test_tied_scores_prefer_higher_purity():
    """Without noise, every purity at ploidy 2 fits a flat genome equally.

    The first row is the fallback; the rows after it are ordered by the
    tie-break alone.
    """
    segments, _ = make_tumor(FLAT, 0.6, noise=0.0)
    result = purity.do_purity(segments).iloc[:4]
    assert list(result["purity"]) == [1.0, 0.99, 0.98, 0.97]
    assert (result["ploidy"] == 2.0).all()


# Inputs and options -----------------------------------------------------------


def test_variants_without_read_counts_are_ignored(caplog):
    segments, variants = make_tumor(NEAR_DIPLOID, 0.6)
    freq_only = vary.VariantArray(variants.data.drop(columns=["depth", "alt_count"]))
    with caplog.at_level(logging.WARNING):
        result = purity.do_purity(segments, freq_only)
    assert "no allele read counts" in caplog.text
    pd.testing.assert_frame_equal(result, purity.do_purity(segments))


def test_snps_without_allele_depths_are_ignored(caplog):
    """The VCF reader records a missing allele depth as 0 alternate reads."""
    segments, _ = make_tumor(NEAR_DIPLOID, 0.6)
    no_ad = tabio.read("formats/vcf-het-no-altcount.vcf", "vcf", sample_id="TUMOR")
    assert (no_ad["alt_count"] == 0).all() and no_ad["alt_freq"].isna().all()
    with caplog.at_level(logging.WARNING):
        result = purity.do_purity(segments, no_ad)
    assert "No heterozygous SNPs with read counts" in caplog.text
    pd.testing.assert_frame_equal(result, purity.do_purity(segments))


def test_homozygous_snps_are_ignored(caplog):
    """Homozygous SNPs are not evidence of copy-neutral LOH."""
    segments, variants = make_tumor(NEAR_DIPLOID, 0.6)
    hom_only = vary.VariantArray(
        variants.data.assign(zygosity=1.0, alt_count=SNP_DEPTH, alt_freq=1.0)
    )
    with caplog.at_level(logging.WARNING):
        result = purity.do_purity(segments, hom_only)
    assert "No heterozygous SNPs with read counts" in caplog.text
    pd.testing.assert_frame_equal(result, purity.do_purity(segments))


def test_allele_counts_stay_with_their_own_segments():
    """Segments without SNPs get no allele-count term; the others keep theirs."""
    segments, variants = make_tumor(GENOME_DOUBLED, 0.7, baseline=4)
    odd_chroms = AUTOSOMES[::2]
    with_snps = ~segments.chromosome.isin(odd_chroms).to_numpy()
    variants = variants[~variants.chromosome.isin(odd_chroms)]
    tables = purity._allele_count_tables(segments, variants, baf_weight=1.0)
    np.testing.assert_array_equal(tables[0].any(axis=1), with_snps)
    for i in np.flatnonzero(with_snps):
        alone = purity._allele_count_tables(segments[i : i + 1], variants, 1.0)
        np.testing.assert_allclose(tables[:, i], alone[:, 0])


def test_snps_outside_segments_are_ignored(caplog):
    segments, variants = make_tumor(NEAR_DIPLOID, 0.6)
    on_chrx = vary.VariantArray(variants.data.assign(chromosome="chrX"))
    with caplog.at_level(logging.WARNING):
        result = purity.do_purity(segments, on_chrx)
    assert "No heterozygous SNPs with read counts" in caplog.text
    pd.testing.assert_frame_equal(result, purity.do_purity(segments))


def test_segments_without_a_log2_value_or_weight_are_ignored():
    segments, variants = make_tumor(NEAR_DIPLOID, 0.6)
    unusable = pd.DataFrame(
        {
            "chromosome": ["chr5", "chr6"],
            "start": [100_000_000, 100_000_000],
            "end": [110_000_000, 110_000_000],
            "gene": ["-", "-"],
            "log2": [np.nan, -3.0],
            "probes": [500, 0],
        }
    )
    padded = segments.as_dataframe(
        pd.concat([segments.data, unusable], ignore_index=True)
    )
    padded.sort()
    pd.testing.assert_frame_equal(
        purity.do_purity(padded, variants), purity.do_purity(segments, variants)
    )


def test_zero_baf_weight_ignores_variants():
    """A weight of 0 gives the copy-ratio result even when SNPs are given."""
    segments, variants = make_tumor(NEAR_DIPLOID, 0.6)
    pd.testing.assert_frame_equal(
        purity.do_purity(segments, variants, baf_weight=0),
        purity.do_purity(segments),
    )


def test_kde_is_a_deprecated_alias():
    segments, variants = make_tumor(NEAR_DIPLOID, 0.6)
    with pytest.warns(DeprecationWarning, match="kde"):
        result = purity.do_purity(segments, variants, method="kde")
    pd.testing.assert_frame_equal(result, purity.do_purity(segments, variants))


@pytest.mark.parametrize(
    ("option", "message"),
    [
        ({"method": "bogus"}, "method"),
        ({"min_purity": 0.0}, "Purity range"),
        ({"max_purity": 1.1}, "Purity range"),
        ({"min_purity": 0.5, "max_purity": 0.5}, "Purity range"),
        ({"min_ploidy": 0.0}, "Ploidy range"),
        ({"min_ploidy": 3.0, "max_ploidy": 2.0}, "Ploidy range"),
        ({"purity_step": 0.0}, "Step sizes"),
        ({"ploidy_step": -0.1}, "Step sizes"),
        ({"purity_step": np.nan}, "Step sizes"),
        ({"baf_weight": -1.0}, "baf_weight"),
        ({"baf_weight": np.nan}, "baf_weight"),
        ({"max_copies": 0}, "max_copies must"),
        ({"expected_ploidy": 0.5}, "expected_ploidy"),
        ({"expected_ploidy": 9.0}, "expected_ploidy"),
    ],
)
def test_invalid_options_are_rejected(option, message):
    segments, _ = make_tumor(NEAR_DIPLOID, 0.6)
    with pytest.raises(ValueError, match=message):
        purity.do_purity(segments, **option)


def test_edge_of_grid_is_reported(caplog):
    segments, _ = make_tumor(NEAR_DIPLOID, 0.6)
    with caplog.at_level(logging.WARNING):
        result = purity.do_purity(segments, max_purity=0.5)
    assert result["purity"].iloc[0] == pytest.approx(0.5)
    assert "edge" in caplog.text


def test_output_table():
    segments, variants = make_tumor(NEAR_DIPLOID, 0.6)
    result = purity.do_purity(
        segments,
        variants,
        min_purity=0.2,
        max_purity=0.9,
        purity_step=0.1,
        min_ploidy=1.5,
        max_ploidy=3.0,
        ploidy_step=0.5,
    )
    assert list(result.columns) == ["purity", "ploidy", "score"]
    assert len(result) == 8 * 4
    assert result["purity"].iloc[0] == pytest.approx(0.6)
    assert result["score"].is_monotonic_decreasing
    # Grid values are written as entered, without floating-point residue
    assert set(result["purity"]) == {0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9}


def test_grid_ends_at_its_upper_bounds():
    """Steps that do not divide the range neither overshoot nor skip the bound."""
    segments, _ = make_tumor(NEAR_DIPLOID, 0.6)
    result = purity.do_purity(segments, purity_step=0.07, ploidy_step=0.4)
    assert result["purity"].max() == 1.0
    assert result["ploidy"].max() == 5.0
    # A bound with floating-point residue (0.7000000000000001) is not added twice
    result = purity.do_purity(segments, max_purity=0.1 + 0.2 + 0.4)
    assert result["purity"].max() == 0.7
    assert not result.duplicated(["purity", "ploidy"]).any()
    # Integer bounds and step still give a float grid
    result = purity.do_purity(segments, min_ploidy=1, max_ploidy=5, ploidy_step=1)
    assert result["ploidy"].dtype == np.float64


def test_too_few_segments_gives_empty_table():
    segments, _ = make_tumor(NEAR_DIPLOID[:2], 0.6)
    result = purity.do_purity(segments)
    assert list(result.columns) == ["purity", "ploidy", "score"]
    assert len(result) == 0


# Command line and the purity file ---------------------------------------------


def test_command_line_writes_purity_file(tmp_path):
    out = tmp_path / "purity.tsv"
    args = commands.parse_args(
        ["purity", "formats/f-on-f.cns", "--expected-ploidy", "3", "-o", str(out)]
    )
    args.func(args)
    assert purity.read_purity_tsv(str(out)) == (1.0, 3.0)


def test_command_line_warns_about_kde(tmp_path, caplog):
    """-m kde logs a deprecation warning and still writes the likelihood estimate."""
    out = tmp_path / "purity.tsv"
    args = commands.parse_args(
        ["purity", "formats/f-on-f.cns", "-m", "kde", "-o", str(out)]
    )
    with caplog.at_level(logging.WARNING):
        args.func(args)
    assert "-m kde is deprecated" in caplog.text
    assert purity.read_purity_tsv(str(out)) == (1.0, 2.0)


def test_read_purity_tsv_takes_first_row(tmp_path):
    fname = tmp_path / "purity.tsv"
    fname.write_text("purity\tploidy\tscore\n0.65\t2.1\t42.5\n0.70\t2.0\t41.0\n")
    pur, plo = purity.read_purity_tsv(str(fname))
    assert pur == pytest.approx(0.65)
    assert plo == pytest.approx(2.1)


def test_read_purity_tsv_rejects_empty_table(tmp_path):
    """The command writes only the header when it cannot estimate purity."""
    fname = tmp_path / "purity.tsv"
    fname.write_text("purity\tploidy\tscore\n")
    with pytest.raises(ValueError, match="no purity estimate"):
        purity.read_purity_tsv(str(fname))


def test_tumor_fixture():
    """A real tumor sample, and an unrelated VCF that must not break the run."""
    segments = cnvlib.read("formats/tr95t.cns")
    pur, plo = best(purity.do_purity(segments))
    assert 0.45 <= pur <= 0.65
    assert plo == pytest.approx(2.0)
    variants = tabio.read(
        "formats/na12878_na12882_mix.vcf", "vcf", skip_somatic=True
    ).heterozygous()
    result = purity.do_purity(segments, variants)
    assert list(result.columns) == ["purity", "ploidy", "score"]
    assert 0.0 < result["purity"].iloc[0] <= 1.0
