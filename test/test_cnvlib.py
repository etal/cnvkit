#!/usr/bin/env python
"""Unit tests for the CNVkit library, cnvlib."""

import logging
import math
import unittest
import warnings
from pathlib import Path

import pytest

logging.basicConfig(level=logging.ERROR, format="%(message)s")

import numpy as np
import pandas as pd
from conftest import linecount

import cnvlib
from cnvlib import (
    cmdutil,
    cnary,
    commands,
    fix,
    params,
    plots,
    reports,
    segfilters,
    segmentation,
    segmetrics,
    vary,
)
from cnvlib.cnary import CopyNumArray, is_female_default
from skgenome import GenomicArray, tabio


class CNATests(unittest.TestCase):
    """Tests for the CopyNumArray class."""

    def test_empty(self):
        """Instantiate from an empty file."""
        cnarr = cnvlib.read("formats/empty")
        self.assertEqual(len(cnarr), 0)

    def test_par_and_chrxy_filter(self):
        log2_value = 0.0
        ex_cnr = cnary.CopyNumArray.from_rows(
            [
                ["chr1", 10467178, 10467348, "DFFA", log2_value],
                ["chrX", 640975, 641119, "SHOX", log2_value],  # PAR1X
                ["chrX", 2600000, 2800000, "PAR1X-overlap", log2_value],
                ["chrX", 65727808, 65727914, "MSN", log2_value],
                ["chrX", 155600000, 1557000000, "PAR2X-overlap", log2_value],
                ["chrX", 155767712, 155768156, "SPRY3", log2_value],  # PAR2X
                ["chrY", 640975, 641119, "SHOXY", log2_value],  # PAR1Y
                ["chrY", 2600000, 2800000, "PAR1Y-overlap", log2_value],
                ["chrY", 17877831, 17880784, "CDY2B", log2_value],
                ["chrY", 56700000, 56900000, "PAR2Y-overlap", log2_value],
                ["chrY", 56950000, 56960000, "SPRY3", log2_value],  # PAR2Y
            ]
        )
        # X
        true_number_of_regions_on_x = 5  # all regions on X
        literal_x = ex_cnr[ex_cnr.chromosome == "chrX"]
        self.assertEqual(
            len(literal_x),
            true_number_of_regions_on_x,
            "Baseline assumption is correct.",
        )
        filter_x = ex_cnr[ex_cnr.chr_x_filter()]
        self.assertEqual(
            len(filter_x),
            true_number_of_regions_on_x,
            "By default, the filter on chr X returns all of X.",
        )
        filter_x_diploid_par = ex_cnr[ex_cnr.chr_x_filter("grch38")]
        self.assertTrue(
            len(filter_x_diploid_par) < true_number_of_regions_on_x,
            "PAR1/2 can be ignored.",
        )

        par_on_x = ex_cnr[ex_cnr.parx_filter("grch38")]
        self.assertEqual(len(par_on_x), 2, "Filtering for PAR1/2 works fine.")

        par1x_overlapping_region = ex_cnr[2]
        par1x_overlapping_gene = "PAR1X-overlap"
        self.assertEqual(par1x_overlapping_region.gene, par1x_overlapping_gene)
        grch38_par1x_end = params.PSEUDO_AUTSOMAL_REGIONS["grch38"]["PAR1X"][1]
        self.assertTrue(
            par1x_overlapping_region.start
            < grch38_par1x_end
            < par1x_overlapping_region.end,
            "The region overlaps the PAR1 boundary.",
        )
        self.assertTrue(
            par1x_overlapping_gene not in par_on_x["gene"].tolist(),
            "The overlapping region is not part of the filter.",
        )

        par2x_overlapping_region = ex_cnr[4]
        par2x_overlapping_gene = "PAR2X-overlap"
        self.assertEqual(par2x_overlapping_region.gene, par2x_overlapping_gene)
        grch38_par2x_start = params.PSEUDO_AUTSOMAL_REGIONS["grch38"]["PAR2X"][0]
        self.assertTrue(
            par2x_overlapping_region.start
            < grch38_par2x_start
            < par2x_overlapping_region.end,
            "The region overlaps the PAR2 boundary.",
        )
        self.assertTrue(
            par2x_overlapping_gene not in par_on_x["gene"].tolist(),
            "The overlapping region is not part of the filter.",
        )

        # Y
        true_number_of_regions_on_y = 5  # all regions on y
        literal_y = ex_cnr[ex_cnr.chromosome == "chrY"]
        self.assertEqual(
            len(literal_y),
            true_number_of_regions_on_y,
            "Baseline assumption is correct.",
        )
        filter_y = ex_cnr[ex_cnr.chr_y_filter()]
        self.assertEqual(
            len(filter_y),
            true_number_of_regions_on_y,
            "By default, the filter on chr y returns all of y.",
        )
        filter_y_diploid_par = ex_cnr[ex_cnr.chr_y_filter("grch38")]
        self.assertTrue(
            len(filter_y_diploid_par) < true_number_of_regions_on_y,
            "PAR1/2 can be ignored.",
        )

        par_on_y = ex_cnr[ex_cnr.pary_filter("grch38")]
        self.assertEqual(len(par_on_y), 2, "Filtering for PAR1/2 works fine.")

        par1y_overlapping_region = ex_cnr[7]
        par1y_overlapping_gene = "PAR1Y-overlap"
        self.assertEqual(par1y_overlapping_region.gene, par1y_overlapping_gene)
        grch38_par1y_end = params.PSEUDO_AUTSOMAL_REGIONS["grch38"]["PAR1Y"][1]
        self.assertTrue(
            par1y_overlapping_region.start
            < grch38_par1y_end
            < par1y_overlapping_region.end,
            "The region overlaps the PAR1 boundary.",
        )
        self.assertTrue(
            par1y_overlapping_gene not in par_on_y["gene"].tolist(),
            "The overlapping region is not part of the filter.",
        )

        par2y_overlapping_region = ex_cnr[9]
        par2y_overlapping_gene = "PAR2Y-overlap"
        self.assertEqual(par2y_overlapping_region.gene, par2y_overlapping_gene)
        grch38_par2y_start = params.PSEUDO_AUTSOMAL_REGIONS["grch38"]["PAR2Y"][0]
        self.assertTrue(
            par2y_overlapping_region.start
            < grch38_par2y_start
            < par2y_overlapping_region.end,
            "The region overlaps the PAR2 boundary.",
        )
        self.assertTrue(
            par2y_overlapping_gene not in par_on_y["gene"].tolist(),
            "The overlapping region is not part of the filter.",
        )

    def test_autosomes(self):
        """Test selection of autosomes specific to CNA."""

        ex_cnn = cnvlib.read("formats/par-reference.grch38.cnn")
        auto = ex_cnn.autosomes()
        true_number_of_non_x_non_y_regions = 11
        self.assertEqual(
            len(auto),
            true_number_of_non_x_non_y_regions,
            "Extraction of autosomes works as expected.",
        )

        true_number_of_some_x_regions = 11
        some_x_filter = (ex_cnn.chromosome == "chrX") & (ex_cnn.end <= 154563000)
        some_x = ex_cnn[some_x_filter]
        self.assertEqual(len(some_x), true_number_of_some_x_regions)
        auto_and_some_x = ex_cnn.autosomes(also=some_x_filter)
        self.assertEqual(
            len(auto_and_some_x),
            len(auto) + len(some_x),
            "It is possible to provide further pd.Series as filter.",
        )

        auto_with_parx = ex_cnn.autosomes("grch38")
        parx = ex_cnn[ex_cnn.parx_filter("grch38")]
        self.assertEqual(
            len(auto_with_parx),
            true_number_of_non_x_non_y_regions + len(parx),
            "PAR1/2 is included upon request.",
        )

    def test_yeast_chromosomes(self):
        """Roman-numeral (yeast) chromosomes are handled correctly.

        Regression test for GitHub issue #889.
        """
        log2_value = 0.0
        rows = [
            (f"chr{r}", 100, 200, "gene", log2_value)
            for r in ("I", "II", "VIII", "IX", "X", "XI", "XVI")
        ] + [("chrM", 100, 200, "gene", log2_value)]
        yeast = cnary.CopyNumArray.from_rows(rows)
        # No sex chromosomes detected -- chrX is autosome 10 in yeast.
        self.assertIsNone(yeast.chr_x_label)
        self.assertIsNone(yeast.chr_y_label)
        # Sex-chromosome filters return all-False, not exceptions.
        self.assertFalse(yeast.chr_x_filter().any())
        self.assertFalse(yeast.chr_y_filter().any())
        # autosomes() includes all 7 Roman-numeral chromosomes (incl. chrX)
        # but excludes chrM.
        auto = yeast.autosomes()
        self.assertEqual(len(auto), 7)
        self.assertNotIn("chrM", set(auto.chromosome))
        self.assertIn("chrX", set(auto.chromosome))
        # guess_xx returns None when there's no X/Y to compare.
        self.assertIsNone(yeast.guess_xx(verbose=False))

    def test_basic(self):
        """Test basic container functionality and magic methods."""
        cna = cnvlib.read("formats/reference-tr.cnn")
        # Length
        self.assertEqual(len(cna), linecount("formats/reference-tr.cnn") - 1)
        # Equality
        same = cnvlib.read("formats/reference-tr.cnn")
        self.assertEqual(cna, same)
        # Item access
        orig = cna[0]
        cna[0] = orig
        cna[3:4] = cna[3:4]
        cna[6:10] = cna[6:10]
        self.assertEqual(tuple(cna[0]), tuple(same[0]))
        self.assertEqual(cna[3:6], same[3:6])
        self.assertEqual(cna[6:10], same[6:10])
        # Assigning another array's rows is positional and keeps dtypes
        cna[3:6] = same[10:13]
        pd.testing.assert_frame_equal(
            cna.data.iloc[3:6].reset_index(drop=True),
            same.data.iloc[10:13].reset_index(drop=True),
        )
        # Rows from an array of another shape or schema must not be written
        # by position: more columns, the same columns in another order (gc
        # and rmask are both float64, so only their names tell them apart),
        # another dtype, or a single row that pandas would broadcast
        extra = same[1:3].copy()
        extra["depth"] = 1.0
        reordered = same[1:3].copy()
        reordered.data = reordered.data[
            ["chromosome", "start", "end", "gene", "log2", "rmask", "gc", "spread"]
        ]
        retyped = same[1:3].copy()
        retyped["rmask"] = retyped["rmask"].astype("float32")
        for label, value in (
            ("extra column", extra),
            ("reordered columns", reordered),
            ("other dtype", retyped),
            ("one row", same[10:11]),
        ):
            with self.subTest(label), self.assertRaises(ValueError):
                cna[1:3] = value
        pd.testing.assert_frame_equal(cna.data.iloc[1:3], same.data.iloc[1:3])
        # A masked assignment must not align on row labels and fill with NaN;
        # pandas >= 3.1 rejects it instead
        mask = pd.Series(False, index=cna.data.index)
        mask.iloc[20:23] = True
        try:
            cna[mask] = same[30:33]
        except TypeError:
            pd.testing.assert_frame_equal(cna.data.iloc[20:23], same.data.iloc[20:23])
        else:
            pd.testing.assert_frame_equal(
                cna.data.iloc[20:23].reset_index(drop=True),
                same.data.iloc[30:33].reset_index(drop=True),
            )
        # Assigning a one-row array to an integer index must still raise;
        # passing its DataFrame there would put a one-element Series (pandas
        # 2.3) or array (pandas 3.0) into the row's string cells
        with self.assertRaises((TypeError, ValueError)):
            cna[0] = same[0:1]

    def test_center_all(self):
        """Test recentering."""
        cna = cnvlib.read("formats/reference-tr.cnn")
        # Median-centering an already median-centered array -> no change
        chr1 = cna.in_range("chr1")
        self.assertAlmostEqual(0, np.median(chr1["log2"]), places=1)
        chr1.center_all()
        orig_chr1_cvg = np.median(chr1["log2"])
        self.assertAlmostEqual(0, orig_chr1_cvg)
        # Median-centering resets a shift away from the median
        chr1plus2 = chr1.copy()
        chr1plus2["log2"] += 2.0
        chr1plus2.center_all()
        self.assertAlmostEqual(np.median(chr1plus2["log2"]), orig_chr1_cvg)
        # Other methods for centering are similar for a CN-neutral chromosome
        for method in ("mean", "mode", "biweight"):
            cp = chr1.copy()
            cp.center_all(method)
            self.assertLess(abs(cp["log2"].median() - orig_chr1_cvg), 0.1)

        # PAR setting influences centering.
        cna1 = cnvlib.read("formats/par-reference.grch38.cnn")
        before1 = np.median(cna1["log2"])
        cna1.center_all()
        after1 = np.median(cna1["log2"])
        cna2 = cnvlib.read("formats/par-reference.grch38.cnn")
        before2 = np.median(cna2["log2"])
        cna2.center_all(diploid_parx_genome="grch38")
        after2 = np.median(cna2["log2"])
        self.assertEqual(before1, before2)
        self.assertNotEqual(after1, after2)

    def test_drop_extra_columns(self):
        """Test removal of optional 'gc' column."""
        cna = cnvlib.read("formats/reference-tr.cnn")
        self.assertIn("gc", cna)
        cleaned = cna.drop_extra_columns()
        self.assertNotIn("gc", cleaned)
        self.assertTrue((cleaned["log2"] == cna["log2"]).all())

    def test_guess_xx(self):
        # TODO: Consider adding a test with --diploid-parx-genome option
        """Guess chromosomal sex from chrX log2 ratio value."""
        for fname, sample_is_f, ref_is_m in (
            ("formats/f-on-f.cns", True, False),
            ("formats/f-on-m.cns", True, True),
            ("formats/m-on-f.cns", False, False),
            ("formats/m-on-m.cns", False, True),
            ("formats/amplicon.cnr", False, True),
            ("formats/cl_seq.cns", True, True),
            ("formats/tr95t.cns", True, True),
            ("formats/reference-tr.cnn", False, False),
        ):
            guess = cnvlib.read(fname).guess_xx(ref_is_m)
            self.assertEqual(
                guess,
                sample_is_f,
                f"{fname}: guessed XX {guess} but is {sample_is_f}",
            )

    def test_segment_fixtures_sit_on_their_bin_edges(self):
        """Segment fixtures record boundaries a segmenter could have emitted.

        A segment takes its start from its first bin and its end from its
        last, so segments on a chromosome are bookended or gapped and never
        overlap. tr95t.cns held 54 one-base overlaps from its September 2016
        regeneration until 2026: that fell ten weeks before "segment: Fix
        possible 1-base overlap of output segments (closes #158)", the window
        in which the SEG round-trip took a base off every segment start.

        The first segment on each chromosome is checked separately, against
        the single-segment-per-chromosome fixtures for the same panel, because
        it was never affected -- the segmenter overwrites it with the bin
        start it came from. Correcting it along with the rest would satisfy
        the adjacency check above while moving 24 boundaries per file off
        their bins, which is why adjacency alone does not settle this.
        """
        panel_first: dict[str, set[int]] = {}
        for fname in (
            "formats/f-on-f.cns",
            "formats/f-on-m.cns",
            "formats/m-on-f.cns",
            "formats/m-on-m.cns",
        ):
            for chrom, rows in cnvlib.read(fname).data.groupby(
                "chromosome", sort=False
            ):
                panel_first.setdefault(chrom, set()).add(int(rows.start.min()))
        disagree = {c: v for c, v in panel_first.items() if len(v) > 1}
        self.assertFalse(disagree, f"panel fixtures disagree on a start: {disagree}")

        for fname in ("formats/tr95t.cns", "formats/tr95t.segmetrics.cns"):
            segments = cnvlib.read(fname)
            for chrom, rows in segments.data.groupby("chromosome", sort=False):
                rows = rows.sort_values("start")
                gaps = rows.start.to_numpy()[1:] - rows.end.to_numpy()[:-1]
                self.assertTrue(
                    (gaps >= 0).all(),
                    f"{fname} {chrom}: segments overlap by {-int(gaps.min())} bases",
                )
                self.assertEqual(
                    int(rows.start.iat[0]),
                    next(iter(panel_first[chrom])),
                    f"{fname} {chrom}: first segment does not start at the "
                    "panel's first bin on this chromosome",
                )

    def test_segment_fixtures_have_no_inverted_rows(self):
        """No committed segment fixture holds a row whose end precedes its start.

        Eight such rows shipped in amplicon.cns from October 2015 until 2026.
        They were zero-size haar segments: the mapping from breakpoint indices
        to coordinates read ``end = bins.end[start_idx + size - 1]``, so a
        size of 0 took the end of the bin *before* the segment's own first
        bin. Duplicate breakpoints made such segments reachable until
        "segment haar: avoid duplicate breakpoints" fixed UnifyLevels fifteen
        days later; the fixture was never regenerated.

        The adjacency check above does not cover this. Each inverted row took
        its start from the following segment and its end from the preceding
        one, so both columns stayed ascending and no gap went negative.
        """
        for path in sorted(Path("formats").glob("*.cns")):
            rows = cnvlib.read(str(path)).data
            inverted = rows[rows.end < rows.start]
            self.assertTrue(
                inverted.empty,
                f"{path}: {len(inverted)} rows have end < start, first at "
                f"{inverted.chromosome.iat[0] if len(inverted) else ''} "
                f"{inverted.start.iat[0] if len(inverted) else ''}",
            )

    def test_guess_xx_indeterminate_defaults_female(self):
        """Indeterminate sex (no chrX) defaults to female, never silently male.

        `guess_xx` still returns None -- an honest "can't tell" that the
        reference target/antitarget reconciliation relies on -- but the
        decision-level helper `is_female_default` and `verify_sample_sex`
        collapse None to female. Female is the safe default: guessing male
        for a sample whose X is actually diploid would spuriously inflate
        chrX by +1 (the #360 failure family).
        """
        # The helper: None -> female; real guesses pass through as plain bool.
        self.assertIs(is_female_default(None), True)
        self.assertIs(is_female_default(np.bool_(True)), True)
        self.assertIs(is_female_default(np.bool_(False)), False)

        # An autosomes-only sample: guess_xx genuinely can't tell (None) ...
        auto_only = CopyNumArray(
            pd.DataFrame(
                {
                    "chromosome": ["chr1"] * 5 + ["chr2"] * 5,
                    "start": list(range(0, 5000, 1000)) * 2,
                    "end": list(range(1000, 6000, 1000)) * 2,
                    "gene": ["-"] * 10,
                    "log2": [0.0] * 10,
                    "weight": [1.0] * 10,
                }
            )
        )
        self.assertIsNone(auto_only.guess_xx(verbose=False))
        # ... but verify_sample_sex returns female (a real bool), not None/male.
        result = cmdutil.verify_sample_sex(auto_only, None, False, None)
        self.assertIs(result, True)
        # An explicit override still wins, with no misleading mismatch warning.
        self.assertIs(cmdutil.verify_sample_sex(auto_only, "male", False, None), False)

    def test_guess_xx_y_presence_required_for_male(self):
        """Without positive chrY evidence, even a haploid-looking chrX defers to female (#954).

        WGS with ``--diploid-parx-genome grch38`` strips chrY to NULL_LOG2_COVERAGE
        for every sample, so chrY carries no signal. The published log in #954
        shows female samples whose chrX ratios drifted into the male hemisphere
        (~ -0.5 to -1.2) getting mis-called male by the old multiplicative
        combination of chrX and chrY maleness ratios. Per the design principle
        "Y-presence is the best proxy for the germline baseline", a sample
        with no detectable chrY should not be called male on chrX noise alone.

        The boundary cases below mirror the actual #954 ratios; ground truth for
        all of them is female.
        """

        def _make(chrx_ratio, chry_ratio):
            # 200 autosome bins around log2=0 (anchors the autosome median),
            # 50 chrX bins around chrx_ratio, 50 chrY bins around chry_ratio.
            rng = np.random.default_rng(0)
            rows = [
                (c, i * 1000, i * 1000 + 100, "-", float(rng.normal(0, 0.1)), 1.0)
                for c in ("chr1", "chr2")
                for i in range(200)
            ]
            rows.extend(
                (
                    "chrX",
                    i * 1000,
                    i * 1000 + 100,
                    "-",
                    float(rng.normal(chrx_ratio, 0.1)),
                    1.0,
                )
                for i in range(50)
            )
            rows.extend(
                (
                    "chrY",
                    i * 1000,
                    i * 1000 + 100,
                    "-",
                    float(rng.normal(chry_ratio, 0.1)),
                    1.0,
                )
                for i in range(50)
            )
            return CopyNumArray(
                pd.DataFrame(
                    rows,
                    columns=["chromosome", "start", "end", "gene", "log2", "weight"],
                )
            )

        # #954's mis-called samples: chrX between -0.5 and -1.2, chrY effectively
        # NULL (-21 to -23). All should now be female.
        for chrx, chry in [
            (-0.501, -22.0),  # the knife-edge sample in #954
            (-0.843, -23.1),
            (-0.838, -22.0),
            (-1.05, -21.3),
            (-1.21, -23.3),
        ]:
            with self.subTest(chrx=chrx, chry=chry):
                cna = _make(chrx, chry)
                self.assertIs(
                    cna.guess_xx(verbose=False),
                    np.True_,
                    f"chrX={chrx} chrY={chry} should be female (no Y evidence)",
                )

        # Sanity: a sample with a haploid-looking chrX AND real chrY signal
        # (~ -1, i.e. half-coverage, not the NULL floor) is still confidently male.
        cna = _make(chrx_ratio=-1.0, chry_ratio=-1.0)
        self.assertIs(cna.guess_xx(verbose=False), np.False_)

    def test_sex_inference_reads_zero_depth_chry_as_absent(self):
        """A sample's chrY bin without reads is absent, whatever its log2 value.

        The chrY test places an absent chromosome at the placeholder for zero
        depth, but not every path leaves it there: centering a sample of very
        low depth raises it, and `import-rna` records a gene without reads at
        an expression floor of -5. A chrY with no reads at all could then lie on
        the male side of the boundary, where a haploid-looking chrX was enough
        to call a female sample male. The zero depth has to decide.
        """

        def _make(chry_log2, chrx_log2=-1.0, chry_depth=0.0, **extra_cols):
            n_auto, n_x, n_y = 400, 50, 50
            rng = np.random.default_rng(0)
            log2 = np.concatenate(
                [
                    rng.normal(0.0, 0.1, n_auto),
                    rng.normal(chrx_log2, 0.1, n_x),
                    np.full(n_y, chry_log2),
                ]
            )
            depth = np.exp2(log2 + 7)
            depth[-n_y:] = chry_depth
            n_bins = len(log2)
            return CopyNumArray(
                pd.DataFrame(
                    {
                        "chromosome": ["chr1"] * n_auto
                        + ["chrX"] * n_x
                        + ["chrY"] * n_y,
                        "start": np.arange(n_bins) * 1000,
                        "end": np.arange(n_bins) * 1000 + 200,
                        "gene": "-",
                        "log2": log2,
                        "depth": depth,
                        **extra_cols,
                    }
                )
            )

        absent = _make(params.NULL_LOG2_COVERAGE).compare_sex_chromosomes()
        self.assertFalse(absent[0])
        # A shallow sample after centering, then two finite floors
        for chry_log2 in (-13.9, -5.0, -2.0):
            with self.subTest(chry_log2=chry_log2):
                sample = _make(chry_log2)
                self.assertEqual(sample.compare_sex_chromosomes(), absent)
                self.assertIs(sample.guess_xx(verbose=False), np.True_)
        # Against a haploid-X reference, chrX at 0 is the male position, yet
        # the absent chrY keeps the call female
        self.assertIs(
            _make(-5.0, chrx_log2=0.0).guess_xx(True, verbose=False), np.True_
        )
        # A value that already marks the bin as empty is kept, so results for
        # files where it does are unchanged
        _is_xy, stats = _make(-24.0).compare_sex_chromosomes()
        self.assertAlmostEqual(stats["chry_ratio"], -24.0, places=1)
        # Reads on chrY at the same log2 value are evidence of presence
        present = _make(-5.0, chry_depth=0.25)
        self.assertIs(present.guess_xx(verbose=False), np.False_)
        # A pooled reference is not a sample: its depth is the center of all
        # samples' depths, zero on chrY where most are female, beside the log2
        # value of -1 that pooling assigns to a female sample's chrY
        pooled = _make(-1.0, spread=0.1)
        self.assertIs(pooled.guess_xx(verbose=False), np.False_)

    def test_guess_xx_no_chry_data_falls_back_to_chrx_alone(self):
        """When chrY is entirely absent (e.g. a female reference excluded chrY
        from the panel, or a target list with no chrY bins), the decision
        simplifies cleanly to a chrX-only check.

        ``compare_sex_chromosomes`` skips the AND-gate when ``len(chry) == 0``
        and uses ``is_male = chrx_male_lr > 1.0`` directly, so:

        - Clearly haploid chrX (clear male signal) -> male.
        - Clearly diploid chrX (clear female signal) -> female.
        - Borderline chrX sitting exactly at the midpoint between expectations
          (i.e. chrx_ratio = -0.5 on a diploid-X reference, where chrx_male_lr
          evaluates to 1.0) -> female, via the strict ``>`` tie-break that
          encodes "female is the safe default with no positive male evidence".

        This is the female-reference / no-chrY-data shape that motivated the
        original noisy-bin discussion: the answer is "chrX alone, threshold-free
        at the same geometric midpoint as the AND-gate path".
        """

        def _no_y(chrx_ratio, n_x=50):
            rng = np.random.default_rng(0)
            rows = [
                (c, i * 100, i * 100 + 50, "-", float(rng.normal(0, 0.05)), 1.0)
                for c in ("chr1", "chr2")
                for i in range(200)
            ]
            rows.extend(
                (
                    "chrX",
                    i * 100,
                    i * 100 + 50,
                    "-",
                    float(rng.normal(chrx_ratio, 0.05)),
                    1.0,
                )
                for i in range(n_x)
            )
            # Deliberately no chrY rows.
            return CopyNumArray(
                pd.DataFrame(
                    rows,
                    columns=["chromosome", "start", "end", "gene", "log2", "weight"],
                )
            )

        # Female sample on a diploid-X reference, no chrY in the data:
        # chrX matches autosomes -> chrx_male_lr ~ 0 -> female.
        cna = _no_y(chrx_ratio=0.0)
        is_xy, stats = cna.compare_sex_chromosomes(is_haploid_x_reference=False)
        self.assertFalse(bool(is_xy))
        self.assertTrue(np.isnan(stats["chry_male_lr"]))
        self.assertLess(stats["chrx_male_lr"], 1.0)

        # Male sample on the same reference: chrX haploid -> chrx_male_lr >> 1 -> male.
        cna = _no_y(chrx_ratio=-1.0)
        is_xy, stats = cna.compare_sex_chromosomes(is_haploid_x_reference=False)
        self.assertTrue(bool(is_xy))
        self.assertTrue(np.isnan(stats["chry_male_lr"]))
        self.assertGreater(stats["chrx_male_lr"], 1.0)

        # Borderline chrX sitting at the midpoint -- the safe-default tie-break
        # must give female (chrx_male_lr at the boundary is 1.0, and the strict
        # ``>`` comparison rejects "equal" as evidence of male).
        cna = _no_y(chrx_ratio=-0.5)
        is_xy, _ = cna.compare_sex_chromosomes(is_haploid_x_reference=False)
        self.assertFalse(bool(is_xy))

    def test_guess_xx_consistent_between_cnr_and_cns(self):
        """Same chrX/chrY medians must give the same sex call regardless of
        bin/segment count (#785).

        The pre-existing Mood's-median-test maleness ratios depended on the
        chi-square magnitude, which scales with cell counts, so a .cnr with
        thousands of bins and a .cns with a handful of segments could produce
        different chrx_male_lr / chry_male_lr for identical chrx_ratio /
        chry_ratio. The ratio-based maleness uses only the median differences,
        so identical summaries -> identical sex call.
        """
        rng = np.random.default_rng(0)

        def _build(n_auto, n_x, n_y, *, x_log2=-1.03, y_log2=0.236):
            rows = [
                (c, i * 1000, i * 1000 + 100, "-", float(rng.normal(0, 0.05)), 1.0)
                for c in ("chr1", "chr2")
                for i in range(n_auto)
            ]
            rows.extend(
                (
                    "chrX",
                    i * 1000,
                    i * 1000 + 100,
                    "-",
                    float(rng.normal(x_log2, 0.05)),
                    1.0,
                )
                for i in range(n_x)
            )
            rows.extend(
                (
                    "chrY",
                    i * 1000,
                    i * 1000 + 100,
                    "-",
                    float(rng.normal(y_log2, 0.05)),
                    1.0,
                )
                for i in range(n_y)
            )
            return CopyNumArray(
                pd.DataFrame(
                    rows,
                    columns=["chromosome", "start", "end", "gene", "log2", "weight"],
                )
            )

        # The "many-bin" view (think .cnr) and the "few-segment" view (think
        # .cns) of the same sample. With X log2 ~ -1.03 and Y log2 ~ +0.236,
        # this is the clearly-male case from #785 -- both representations must
        # agree.
        cnr_like = _build(n_auto=500, n_x=200, n_y=80)
        cns_like = _build(n_auto=20, n_x=5, n_y=3)
        self.assertIs(cnr_like.guess_xx(verbose=False), np.False_)  # male
        self.assertIs(cns_like.guess_xx(verbose=False), np.False_)  # male
        self.assertEqual(
            cnr_like.guess_xx(verbose=False),
            cns_like.guess_xx(verbose=False),
            ".cnr-like (many bins) and .cns-like (few segments) with same "
            "chrX/chrY medians must agree on sex (#785).",
        )

    @staticmethod
    def _make_cna_no_sex_chroms(chrom_names):
        """Build a small CopyNumArray with the given non-sex chromosome names."""
        rng = np.random.default_rng(0)
        rows = [
            (c, i * 100, i * 100 + 50, "-", float(rng.normal(0, 0.05)), 1.0)
            for c in chrom_names
            for i in range(20)
        ]
        return CopyNumArray(
            pd.DataFrame(
                rows,
                columns=["chromosome", "start", "end", "gene", "log2", "weight"],
            )
        )

    def test_guess_xx_silent_on_non_human_assembly(self):
        """No false 'is the input truncated?' warning on a custom genome that
        legitimately lacks chrX (#669).

        ``infer_sex_chrom_labels`` (in ``skgenome.chromnames``) returns
        ``(None, None)`` for assemblies with no chrX/chrY (custom non-human
        genomes; ZW-sex species like birds/reptiles; Roman-numeral genomes
        like yeast where ``chrX`` is autosome 10). In those cases the
        ``compare_sex_chromosomes`` short-circuit must return ``(None, {})``
        *without* the alarmist warning -- the warning's premise (that "no
        chrX" implies truncated input) predates context-aware sex-chromosome
        detection.
        """
        # Three legitimate "no sex chromosome" shapes; each must return None
        # silently (no WARNING-level records mentioning truncation).
        for chrom_names in (
            ("chrA", "chrB", "chrC"),  # custom non-human / scaffold names
            ("chrI", "chrII", "chrX"),  # yeast: chrX is autosome 10
            ("chr1", "chr2", "chrZ", "chrW"),  # ZW species (chickens, reptiles)
        ):
            cna = self._make_cna_no_sex_chroms(chrom_names)
            # Sanity: the context-aware classifier already returns None here.
            self.assertIsNone(cna.chr_x_label)
            with self.assertLogs(level="WARNING") as captured:
                # Force at least one WARNING record so assertLogs doesn't
                # error; assert that NONE of them are the truncation warning.
                logging.warning("sentinel")
                result = cna.guess_xx()
            self.assertIsNone(result)
            self.assertFalse(
                any("truncated" in m for m in captured.output),
                f"Spurious truncation warning on {chrom_names}: {captured.output}",
            )

    def test_sex_command_reports_unknown_on_non_human_assembly(self):
        """``cnvkit.py sex`` (``do_sex``) reports 'Unknown' -- not a misleading
        'Female' default -- when the assembly lacks sex chromosomes (#669).

        ``compare_sex_chromosomes`` returns ``(None, {})`` for these inputs.
        The previous report path collapsed ``None`` to 'Female' via Python
        truthiness, which silently presented the safe-default as a positive
        inference. The reporting layer should be honest about indeterminacy
        even though decision consumers (like ``shift_xx``) still collapse
        ``None`` -> female via ``is_female_default``.
        """
        cna = self._make_cna_no_sex_chroms(("chrA", "chrB", "chrC"))
        cna.meta["filename"] = "fungus.cnr"

        df = commands.do_sex(
            [cna], is_haploid_x_reference=False, diploid_parx_genome=None
        )
        # One row, columns: sample, sex, X_logratio, Y_logratio
        self.assertEqual(len(df), 1)
        self.assertEqual(df.iloc[0]["sex"], "Unknown")
        self.assertEqual(df.iloc[0]["X_logratio"], "NA")
        self.assertEqual(df.iloc[0]["Y_logratio"], "NA")

    def test_shift_xx_leaves_out_diploid_par(self):
        """With `diploid_parx_genome`, PAR1/2 are not adjusted for sex."""
        cnarr = cnary.CopyNumArray.from_rows(
            [
                ["chr1", 1000000, 1000100, "AUTO", 0.25],
                ["chrX", 640975, 641119, "PAR1", 0.25],
                ["chrX", 2600000, 2800000, "PAR1-boundary", 0.25],
                ["chrX", 70000000, 70000100, "NONPAR", 0.25],
                ["chrX", 155800000, 155800100, "PAR2", 0.25],
                ["chrY", 640975, 641119, "PAR1Y", 0.25],
            ]
        )
        cnarr["ci_lo"] = cnarr["log2"] - 0.125
        all_x = np.array([0, 1, 1, 1, 1, 0])
        non_par = np.array([0, 0, 1, 1, 0, 0])
        for is_haploid_x_reference, is_xx, shift in (
            (False, False, 1.0),
            (True, True, -1.0),
            (False, True, 0.0),
            (True, False, 0.0),
        ):
            for genome, is_shifted in ((None, all_x), ("grch38", non_par)):
                with self.subTest(shift=shift, is_xx=is_xx, genome=genome):
                    result = cnarr.shift_xx(is_haploid_x_reference, is_xx, genome)
                    for name in ("log2", "ci_lo"):
                        self.assertEqual(
                            list(result[name] - cnarr[name]), list(shift * is_shifted)
                        )

    def test_residuals(self):
        cnarr = cnvlib.read("formats/amplicon.cnr")
        segments = cnvlib.read("formats/amplicon.cns")
        regions = GenomicArray(segments.data).drop_extra_columns()
        for grouping_arg in (None, segments, regions):
            resid = cnarr.residuals(grouping_arg)
            self.assertAlmostEqual(0, resid.mean(), delta=0.3)
            self.assertAlmostEqual(1, np.percentile(resid, 80), delta=0.2)
            self.assertAlmostEqual(2, resid.std(), delta=0.5)

    @pytest.mark.slow
    def test_smooth_log2(self):
        for fname in [
            "formats/amplicon.cnr",
            "formats/wgs-chr17.cnr",
            "formats/p2-20_1.cnr",
            "formats/p2-20_2.cnr",
        ]:
            cnarr = cnvlib.read(fname)
            orig_vals = cnarr.log2.to_numpy().copy()
            signal = cnarr.smooth_log2()
            self.assertTrue((orig_vals == cnarr.log2.to_numpy()).all())
            self.assertGreaterEqual(signal.min(), cnarr.log2.min())
            self.assertLessEqual(signal.max(), cnarr.log2.max())


class OtherTests(unittest.TestCase):
    """Tests for other functionality."""

    def test_fix_edge(self):
        """Test the 'edge' bias correction calculations."""
        # NB: With no gap, gain and loss should balance out
        # Wide target, no secondary corrections triggered
        insert_size = 250
        gap_size = np.zeros(1)  # Adjacent
        target_size = np.array([600])
        loss = fix.edge_losses(target_size, insert_size)
        gain = fix.edge_gains(target_size, gap_size, insert_size)
        gain *= 2  # Same on the other side
        self.assertAlmostEqual(loss, gain)
        # Trigger 'loss' correction (target_size < 2 * insert_size)
        target_size = np.array([450])
        self.assertAlmostEqual(
            fix.edge_losses(target_size, insert_size),
            2 * fix.edge_gains(target_size, gap_size, insert_size),
        )
        # Trigger 'gain' correction (target_size + gap_size < insert_size)
        target_size = np.array([300])
        self.assertAlmostEqual(
            fix.edge_losses(target_size, insert_size),
            2 * fix.edge_gains(target_size, gap_size, insert_size),
        )

    def test_center_by_window_single_bin(self):
        """center_by_window survives one surviving bin (#891).

        Near-zero antitarget coverage can leave a single bin after the
        bad-bin/NaN filters in load_adjust_coverages. The bias-correction
        smoothing (rolling_median) then received len-1 input, where the
        fraction ``max(0.01, len ** -0.5) == 1.0`` is an invalid width that
        crashed ``_width2wing`` (and len-0 tripped its ``wing >= 1`` assert),
        terminating ``batch`` silently without ever writing a .cnr.
        """
        one_bin = cnary.CopyNumArray(
            pd.DataFrame(
                {
                    "chromosome": ["chr1"],
                    "start": [1000],
                    "end": [2000],
                    "gene": ["G"],
                    "log2": [0.42],
                    "depth": [50.0],
                }
            )
        )
        # frac as computed in load_adjust_coverages for one surviving bin
        frac = max(0.01, len(one_bin) ** -0.5)
        self.assertEqual(frac, 1.0)
        result = fix.center_by_window(one_bin, frac, np.array([0.5]))
        self.assertEqual(len(result), 1)
        self.assertFalse(np.isnan(result["log2"]).any())

    # call
    # Test: convert_clonal(x, 1, 2) == convert_diploid(x)

    def test_segment_mean_nan_weights(self):
        """segment_mean handles NaN weights correctly."""
        cnarr = cnary.CopyNumArray(
            pd.DataFrame(
                {
                    "chromosome": ["chr1"] * 4,
                    "start": [0, 1000, 2000, 3000],
                    "end": [1000, 2000, 3000, 4000],
                    "gene": ["G"] * 4,
                    "log2": [0.2, 0.4, 0.6, 0.8],
                    "weight": [1.0, 2.0, 1.0, 2.0],
                }
            )
        )
        # Baseline: weighted average of all bins
        expected_clean = np.average([0.2, 0.4, 0.6, 0.8], weights=[1, 2, 1, 2])
        self.assertAlmostEqual(segmetrics.segment_mean(cnarr), expected_clean)

        # Partial NaN: weighted average of valid-weight bins only
        cnarr_nan = cnarr.copy()
        cnarr_nan["weight"] = [np.nan, 2.0, np.nan, 2.0]
        expected_partial = np.average([0.4, 0.8], weights=[2, 2])
        self.assertAlmostEqual(segmetrics.segment_mean(cnarr_nan), expected_partial)

        # All NaN: falls through to unweighted mean
        cnarr_allnan = cnarr.copy()
        cnarr_allnan["weight"] = np.nan
        expected_allnan = np.mean([0.2, 0.4, 0.6, 0.8])
        self.assertAlmostEqual(segmetrics.segment_mean(cnarr_allnan), expected_allnan)

    def test_apply_weights_no_nan(self):
        """apply_weights never produces NaN weight values."""
        n = 20
        data = pd.DataFrame(
            {
                "chromosome": ["chr1"] * n,
                "start": np.arange(0, n * 1000, 1000),
                "end": np.arange(1000, n * 1000 + 1000, 1000),
                "gene": ["GeneA"] * n,
                "log2": np.random.default_rng(42).normal(0, 0.3, n),
                "depth": np.random.default_rng(42).uniform(50, 200, n),
            }
        )
        cnarr = cnary.CopyNumArray(data)
        ref_data = data.copy()
        ref_data["spread"] = 0.3
        ref_matched = cnary.CopyNumArray(ref_data)

        # Normal case — weights should all be valid
        result = fix.apply_weights(cnarr, ref_matched, "log2", "spread")
        self.assertFalse(np.isnan(result["weight"]).any())

        # NaN spread — should produce valid weights, not NaN
        ref_nan = ref_matched.copy()
        ref_nan["spread"] = np.nan
        result = fix.apply_weights(cnarr, ref_nan, "log2", "spread")
        self.assertFalse(np.isnan(result["weight"]).any())

    @staticmethod
    def _cna_with_nan_log2():
        """A CopyNumArray whose middle bins carry NaN / sentinel log2 values."""
        log2 = [0.1, np.nan, params.NULL_LOG2_COVERAGE, 0.2, np.nan, -0.1]
        n = len(log2)
        return cnary.CopyNumArray(
            pd.DataFrame(
                {
                    "chromosome": ["chr1"] * n,
                    "start": np.arange(0, n * 1000, 1000),
                    "end": np.arange(1000, n * 1000 + 1000, 1000),
                    "gene": ["G"] * n,
                    "log2": log2,
                    "depth": [100.0, 100.0, 0.0, 100.0, np.nan, 100.0],
                    "weight": [1.0] * n,
                }
            )
        )

    def test_drop_low_coverage_drops_nan(self):
        """drop_low_coverage removes NaN-log2 bins, not just the sentinel (#521).

        A bare ``log2 < min_cvg`` comparison is False for NaN, so without
        explicit NaN handling, NaN bins survive into segmentation and trigger
        the 'invalid value encountered in greater' RuntimeWarning / CBS crash.
        """
        cnarr = self._cna_with_nan_log2()
        kept = cnarr.drop_low_coverage()
        # No NaN and no sentinel survives
        self.assertFalse(np.isnan(kept["log2"]).any())
        self.assertTrue((kept["log2"] > params.NULL_LOG2_COVERAGE).all())
        # The three good bins remain (0.1, 0.2, -0.1)
        self.assertEqual(len(kept), 3)

    def test_log2_depth_floors_zero_and_keeps_nan(self):
        """log2_depth floors a zero depth and transforms every positive value.

        A NaN depth is unknown, not absent, so it must not be reported as the
        zero-coverage placeholder: `fix` drops a NaN log2, but would keep the
        placeholder as a bin with no reads.
        """
        depth = np.array([0.0, 2**-30, 0.25, 1.0, 96.0, np.nan])
        log2 = params.log2_depth(depth)
        self.assertEqual(log2[0], params.NULL_LOG2_COVERAGE)
        np.testing.assert_array_equal(log2[1:5], np.log2(depth[1:5]))
        self.assertTrue(np.isnan(log2[5]))
        # A depth below 2**NULL_LOG2_COVERAGE is still a measurement
        self.assertLess(log2[1], params.NULL_LOG2_COVERAGE)
        self.assertEqual(float(params.log2_depth(0)), params.NULL_LOG2_COVERAGE)
        self.assertEqual(params.log2_depth([]).shape, (0,))

    def test_log2_depth_floors_a_negative_depth(self):
        """A negative value is not a depth and takes the floor, without a warning.

        Only malformed input reaches this, such as a bedGraph with negative
        values. The bin is then recorded as having no coverage, which stays
        visible in the output, where a NaN log2 would be dropped by `fix`.
        """
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            log2 = params.log2_depth([-3.0, 0.0, 4.0])
        null = params.NULL_LOG2_COVERAGE
        np.testing.assert_array_equal(log2, [null, null, 2.0])

    def test_mostly_low_coverage_boundary(self):
        """The gate on bias corrections fires once half of the bins are empty.

        It reads log2 values alone. A depth of zero beside a usable log2 value
        does not count as empty, because `reference` assigns such values to
        chrY of a female sample.
        """

        def _cna(n_empty):
            n_bins = 10
            return cnary.CopyNumArray(
                pd.DataFrame(
                    {
                        "chromosome": "chr1",
                        "start": np.arange(n_bins) * 1000,
                        "end": np.arange(n_bins) * 1000 + 500,
                        "gene": "-",
                        "log2": [params.NULL_LOG2_COVERAGE] * n_empty
                        + [0.0] * (n_bins - n_empty),
                        "depth": 0.0,
                    }
                )
            )

        self.assertFalse(_cna(4).mostly_low_coverage())
        self.assertTrue(_cna(5).mostly_low_coverage())

    def test_log2_depth_per_bin_floor(self):
        """A floor given per bin replaces the zero depths and nothing else."""
        depth = np.array([0.0, 0.25, 0.0, 96.0, np.nan])
        floor = np.array([-3.0, -4.0, -5.0, -6.0, -7.0])
        log2 = params.log2_depth(depth, floor)
        np.testing.assert_array_equal(log2[:4], [-3.0, -2.0, -5.0, np.log2(96.0)])
        self.assertTrue(np.isnan(log2[4]))

    def test_half_read_log2(self):
        """The floor is the log2 depth of half a read, capped at the bin width.

        A bin of no width, or a read length that is not a positive number, as
        from a BAM file without reads, leaves nothing to size the floor by, and
        the placeholder must be kept instead of a NaN or an infinite value.
        """
        null = params.NULL_LOG2_COVERAGE
        bin_sizes = [50, 100, 400, 0]
        np.testing.assert_array_equal(
            params.half_read_log2(100, bin_sizes), [-1.0, -1.0, -3.0, null]
        )
        for read_len in (np.nan, 0.0):
            with self.subTest(read_len=read_len):
                np.testing.assert_array_equal(
                    params.half_read_log2(read_len, bin_sizes), [null] * 4
                )

    def test_mask_bad_bins_flags_nan(self):
        """mask_bad_bins treats NaN log2/spread reference bins as bad (#521)."""
        n = 5
        ref = cnary.CopyNumArray(
            pd.DataFrame(
                {
                    "chromosome": ["chr1"] * n,
                    "start": np.arange(0, n * 1000, 1000),
                    "end": np.arange(1000, n * 1000 + 1000, 1000),
                    "gene": ["G"] * n,
                    "log2": [0.0, np.nan, 0.0, 0.0, 0.0],
                    "spread": [0.1, 0.1, np.nan, 0.1, 0.1],
                    "depth": [100.0, 100.0, 100.0, 100.0, 100.0],
                }
            )
        )
        mask = fix.mask_bad_bins(ref)
        # NaN-log2 (idx 1) and NaN-spread (idx 2) bins must be flagged bad
        self.assertTrue(mask.iloc[1])
        self.assertTrue(mask.iloc[2])
        # The clean bins are kept
        self.assertFalse(mask.iloc[0])
        self.assertFalse(mask.iloc[3])
        self.assertFalse(mask.iloc[4])

    def test_compute_gene_stats_nan_weights(self):
        """compute_gene_stats handles NaN weights for CI/PI without crashing."""
        bins = cnary.CopyNumArray(
            pd.DataFrame(
                {
                    "chromosome": ["chr1"] * 5,
                    "start": np.arange(0, 5000, 1000),
                    "end": np.arange(1000, 6000, 1000),
                    "gene": ["G"] * 5,
                    "log2": [0.1, 0.2, 0.1, 0.3, 0.2],
                    "weight": [1.0, np.nan, 1.0, np.nan, 1.0],
                }
            )
        )
        # Partial NaN: should produce valid CI
        stats = reports.compute_gene_stats(bins, 0.15, interval_stats=["ci"])
        self.assertIn("ci_lo", stats)
        self.assertFalse(np.isnan(stats["ci_lo"]))

        # All NaN: the interval is undefined, reported as NaN (no crash), so
        # that the gene's row keeps the fields other genes have
        bins_allnan = bins.copy()
        bins_allnan["weight"] = np.nan
        stats2 = reports.compute_gene_stats(bins_allnan, 0.15, interval_stats=["ci"])
        self.assertTrue(np.isnan(stats2["ci_lo"]))
        self.assertTrue(np.isnan(stats2["ci_hi"]))


class CNAryByGeneTests(unittest.TestCase):
    """Tests for the by_gene method's grouping of bins into genes."""

    def test_by_gene_ignores_the_index(self):
        """Grouping is positional, so the DataFrame index cannot affect it.

        Duplicate labels are the hardest case and used to matter: until the
        runs were located positionally, `by_gene` looked bins up by label with
        `index.get_loc`, which returns an int, a slice or a boolean mask
        depending on how the labels repeat. This is the guard against anyone
        reintroducing label lookups.
        """
        data = pd.DataFrame(
            {
                "chromosome": ["chr1"] * 6,
                "start": [100, 200, 300, 400, 500, 600],
                "end": [150, 250, 350, 450, 550, 650],
                "gene": ["GeneA", "GeneA", "Antitarget", "GeneB", "GeneB", "GeneB"],
                "log2": [0.1, 0.2, 0.0, -0.1, -0.2, -0.3],
            },
            index=[0, 1, 1, 2, 3, 3],  # Duplicate labels at two places
        )
        cnarr = CopyNumArray(data, {"sample_id": "test"})

        all_coords = []
        for gene_name, gene_cnarr in cnarr.by_gene():
            for row in gene_cnarr.data.itertuples():
                coord = (row.chromosome, row.start, row.end)
                self.assertNotIn(
                    coord,
                    all_coords,
                    f"Duplicate coordinate found in {gene_name}: {coord}",
                )
                all_coords.append(coord)
        # Every row emitted exactly once
        self.assertEqual(len(all_coords), 6)

    def test_by_gene_preserves_boundaries(self):
        """Test that by_gene correctly handles gene boundaries without overlap."""
        data = pd.DataFrame(
            {
                "chromosome": ["chr1"] * 5,
                "start": [100, 200, 300, 400, 500],
                "end": [150, 250, 350, 450, 550],
                "gene": ["GeneA", "GeneA", "Antitarget", "GeneB", "GeneB"],
                "log2": [0.1, 0.2, 0.0, -0.1, -0.2],
            }
        )
        cnarr = CopyNumArray(data, {"sample_id": "test"})

        gene_groups = list(cnarr.by_gene())

        # Check that we have the expected groups
        gene_names = [name for name, _ in gene_groups]
        self.assertIn("GeneA", gene_names)
        self.assertIn("GeneB", gene_names)
        self.assertIn("Antitarget", gene_names)

        # Check GeneA has exactly 2 rows
        gene_a = next(ga for name, ga in gene_groups if name == "GeneA")
        self.assertEqual(len(gene_a), 2)
        self.assertEqual(gene_a.data.iloc[0]["start"], 100)
        self.assertEqual(gene_a.data.iloc[1]["end"], 250)

        # Check GeneB has exactly 2 rows
        gene_b = next(ga for name, ga in gene_groups if name == "GeneB")
        self.assertEqual(len(gene_b), 2)
        self.assertEqual(gene_b.data.iloc[0]["start"], 400)
        self.assertEqual(gene_b.data.iloc[1]["end"], 550)

    def test_by_gene_recurrent_name_at_two_loci(self):
        """A gene name at two loci yields one group per locus.

        Fails on the pre-change first..last positional span, which turned
        GeneA's two index labels into a single group covering all four bins --
        swallowing the intervening GeneB, re-emitting every bin, and leaving
        GeneB's trailing bin to be yielded a second time as "Antitarget".
        """
        data = pd.DataFrame(
            {
                "chromosome": ["chr1"] * 4,
                "start": [100, 200, 300, 400],
                "end": [150, 250, 350, 450],
                "gene": ["GeneA", "GeneB", "GeneB", "GeneA"],
                "log2": [0.1, 0.2, 0.3, 0.4],
            }
        )
        cnarr = CopyNumArray(data, {"sample_id": "test"})

        gene_groups = list(cnarr.by_gene())

        # GeneA occurs at two loci, so it gets two groups, in genomic order
        gene_a_groups = [grp for name, grp in gene_groups if name == "GeneA"]
        self.assertEqual(len(gene_a_groups), 2)
        self.assertEqual([len(grp) for grp in gene_a_groups], [1, 1])
        self.assertEqual(
            [grp.data.iloc[0]["start"] for grp in gene_a_groups], [100, 400]
        )

        # Neither GeneA group reaches across the GeneB locus
        for grp in gene_a_groups:
            self.assertEqual(list(grp.data["gene"]), ["GeneA"])

        # Every bin is emitted exactly once: no swallowing, no re-emission
        emitted = [
            (row.chromosome, row.start, row.end)
            for _name, grp in gene_groups
            for row in grp.data.itertuples()
        ]
        self.assertEqual(len(emitted), 4)
        self.assertEqual(len(set(emitted)), 4)

    def test_by_gene_antitarget_between_same_gene_bins(self):
        """An antitarget bin flanked by one gene's bins stays inside that gene.

        This is the intent of the intronic/intergenic inclusion added in
        0fa234d, and it is what a naive per-bin grouping would break: closing
        GeneA's run at the "Antitarget" bin would split GeneA into two
        one-bin groups and emit the intron as a separate intergenic stretch.
        """
        data = pd.DataFrame(
            {
                "chromosome": ["chr1"] * 4,
                "start": [100, 200, 300, 400],
                "end": [150, 250, 350, 450],
                "gene": ["GeneA", "Antitarget", "GeneA", "GeneB"],
                "log2": [0.1, 0.2, 0.3, 0.4],
            }
        )
        cnarr = CopyNumArray(data, {"sample_id": "test"})

        gene_groups = list(cnarr.by_gene())

        gene_a_groups = [grp for name, grp in gene_groups if name == "GeneA"]
        self.assertEqual(len(gene_a_groups), 1)
        gene_a = gene_a_groups[0]
        self.assertEqual(len(gene_a), 3)
        self.assertEqual(list(gene_a.data["gene"]), ["GeneA", "Antitarget", "GeneA"])
        self.assertEqual(gene_a.data.iloc[0]["start"], 100)
        self.assertEqual(gene_a.data.iloc[-1]["end"], 350)

        # The intron is not also emitted on its own
        self.assertEqual([name for name, _ in gene_groups], ["GeneA", "GeneB"])

    def test_by_gene_shared_bin_joins_both_runs(self):
        """A co-binned bin belongs to the run of each gene it names.

        Fails on the pre-change positional span, which yielded GeneA once over
        all four bins rather than one group per GeneA locus, so the recurrence
        after the shared bin was invisible. The shared bin must still appear
        under both names, and GeneB must not inherit GeneA's later locus.
        """
        data = pd.DataFrame(
            {
                "chromosome": ["chr1"] * 4,
                "start": [100, 200, 300, 400],
                "end": [150, 250, 350, 450],
                "gene": ["GeneA", "GeneA,GeneB", "GeneB", "GeneA"],
                "log2": [0.1, 0.2, 0.3, 0.4],
            }
        )
        cnarr = CopyNumArray(data, {"sample_id": "test"})

        gene_groups = list(cnarr.by_gene())
        spans = [
            (name, grp.data.iloc[0]["start"], grp.data.iloc[-1]["end"])
            for name, grp in gene_groups
        ]
        self.assertEqual(
            spans,
            [("GeneA", 100, 250), ("GeneB", 200, 350), ("GeneA", 400, 450)],
        )

    def test_by_gene_overlapping_runs_emit_no_phantom_intergenic_group(self):
        """Overlapping runs must not leave a gap that looks intergenic.

        GeneA's run covers both of the first two bins and GeneB's covers only
        the first, so GeneB closes before GeneA. Tracking the furthest bin
        already emitted, rather than the last run's end, is what stops GeneA's
        second bin from being emitted a second time as an "Antitarget" group
        between GeneB and GeneC.
        """
        data = pd.DataFrame(
            {
                "chromosome": ["chr1"] * 3,
                "start": [100, 200, 300],
                "end": [150, 250, 350],
                "gene": ["GeneA,GeneB", "GeneA", "GeneC"],
                "log2": [0.1, 0.2, 0.3],
            }
        )
        cnarr = CopyNumArray(data, {"sample_id": "test"})

        groups = list(cnarr.by_gene())
        self.assertEqual(
            [
                (name, grp.data.iloc[0]["start"], grp.data.iloc[-1]["end"])
                for name, grp in groups
            ],
            [("GeneA", 100, 250), ("GeneB", 100, 150), ("GeneC", 300, 350)],
        )
        self.assertNotIn("Antitarget", [name for name, _grp in groups])


if __name__ == "__main__":
    unittest.main(verbosity=2)
