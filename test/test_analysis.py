#!/usr/bin/env python
"""Tests for analysis commands: metrics, segmetrics, breaks, genemetrics, bintest, etc."""

import inspect
import logging
import unittest
import warnings
from io import StringIO
from unittest import mock

import pytest

logging.basicConfig(level=logging.ERROR, format="%(message)s")
warnings.filterwarnings("ignore", category=DeprecationWarning)

import numpy as np
import pandas as pd

import cnvlib
from cnvlib import (
    access,
    antitarget,
    autobin,
    batch,
    bintest,
    call,
    cluster,
    cmdutil,
    cnary,
    commands,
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
    plots,
    reference,
    reports,
    samutil,
    scatter,
    segfilters,
    segmentation,
    segmetrics,
    smoothing,
    vary,
)
from skgenome import tabio


class AnalysisTests(unittest.TestCase):
    """Tests for analysis commands: bintest, breaks, genemetrics, metrics, etc."""

    def test_bintest(self):
        """The 'bintest' command."""
        cnarr = cnvlib.read("formats/amplicon.cnr")
        segarr = cnvlib.read("formats/amplicon.cns")
        # Simple
        rows = commands.do_bintest(cnarr, alpha=0.05)
        self.assertGreater(len(rows), 0)
        self.assertLess(len(rows), len(cnarr))
        # Versus segments
        rows = commands.do_bintest(cnarr, segarr, target_only=True)
        self.assertGreaterEqual(len(rows), len(segarr))
        self.assertLess(len(rows), len(cnarr))

    def test_breaks(self):
        """The 'breaks' command."""
        probes = cnvlib.read("formats/amplicon.cnr")
        segs = cnvlib.read("formats/amplicon.cns")
        rows = commands.do_breaks(probes, segs, 4)
        self.assertGreater(len(rows), 0)

    def test_breaks_names_one_gene_per_row(self):
        """A bin naming several genes yields one row per gene, not a pseudo-gene.

        The gene column is what the documented ``breaks ... | cut -f1 | sort -u``
        pipeline reads, so every value in it must be a name that exists as a
        gene. Tallying the whole comma-joined field invented five names on this
        fixture, among them 'GOPC,ROS1' -- under which a breakpoint in ROS1 was
        invisible to anyone looking for ROS1.
        """
        probes = cnvlib.read("formats/amplicon.cnr")
        segs = cnvlib.read("formats/amplicon.cns")
        rows = commands.do_breaks(probes, segs, 1)
        for gene in rows["gene"]:
            self.assertNotIn(",", gene)
        # The co-binned pair is reported once each, same breakpoint
        gopc = rows[rows["gene"] == "GOPC"]
        ros1 = rows[rows["gene"] == "ROS1"]
        self.assertEqual(len(gopc), 1)
        self.assertEqual(len(ros1), 1)
        for column in ("chromosome", "location", "change"):
            self.assertEqual(gopc[column].iat[0], ros1[column].iat[0])
        # ... and their probe counts differ, being their own loci's bins
        self.assertNotEqual(gopc["probes_left"].iat[0], ros1["probes_left"].iat[0])

    def test_breaks_probe_counts_match_genemetrics(self):
        """probes_left + probes_right is the locus's bin count in genemetrics.

        A copy number alteration affects a genomic region regardless of the gene
        model, so an off-target or placeholder bin inside a gene supports a
        breakpoint there as well as a targeted bin does. Both commands therefore
        count the whole run of bins assigned to the locus, and the sum is
        genemetrics' 'probes' exactly.
        """
        probes = cnvlib.read("formats/amplicon.cnr")
        segs = cnvlib.read("formats/amplicon.cns")
        rows = commands.do_breaks(probes, segs, 1)
        self.assertGreater(len(rows), 0)
        gene_probes: dict = {}
        genemetrics = commands.do_genemetrics(probes, threshold=-1e9, min_probes=0)
        for row in genemetrics.itertuples():
            gene_probes.setdefault((row.chromosome, row.gene), []).append(row.probes)
        for row in rows.itertuples():
            self.assertIn(
                row.probes_left + row.probes_right,
                gene_probes[row.chromosome, row.gene],
                f"{row.gene} at {row.chromosome}:{row.location}",
            )

    def test_breaks_ignores_gap_between_two_loci(self):
        """A segment boundary between two loci of one name is not a breakpoint.

        Condensing every occurrence of a name on a chromosome into one interval
        put the gap between two loci inside it, so a boundary there was reported
        as a breakpoint 'within the gene', with the bins of one locus counted on
        the left and the other's on the right.
        """
        probes = cnary.CopyNumArray.from_rows(
            [
                ["chr1", 1000, 2000, "REPEAT", 0.0],
                ["chr1", 2000, 3000, "REPEAT", 0.0],
                ["chr1", 3000, 4000, "MIDGENE", 0.0],
                ["chr1", 4000, 5000, "MIDGENE", 0.0],
                ["chr1", 9000, 9500, "REPEAT", 0.0],
                ["chr1", 9500, 10000, "REPEAT", 0.0],
            ]
        )
        segs = cnary.CopyNumArray.from_rows(
            [
                ["chr1", 1000, 3500, "-", 0.0],
                ["chr1", 3500, 10000, "-", 1.0],
            ]
        )
        rows = commands.do_breaks(probes, segs, 1)
        # The boundary at 3500 lies inside MIDGENE, and inside nothing else
        self.assertEqual(list(rows["gene"]), ["MIDGENE"])

    def test_breaks_counts_placeholder_bins_within_a_gene(self):
        """Placeholder bins inside a gene count toward its breakpoint support.

        A bin labeled 'CGH' is a backbone bait, not a gene, and one landing
        inside a real gene is still a measurement of that locus. So it neither
        splits the gene nor goes uncounted: here two of the three bins left of
        the breakpoint carry the gene's name and the third is the placeholder.
        """
        probes = cnary.CopyNumArray.from_rows(
            [
                ["chr1", 1000, 2000, "GENE", 0.0],
                ["chr1", 2000, 3000, "CGH", 0.0],
                ["chr1", 3000, 4000, "GENE", 0.0],
                ["chr1", 4000, 5000, "GENE", 0.0],
            ]
        )
        segs = cnary.CopyNumArray.from_rows(
            [
                ["chr1", 1000, 4000, "-", 0.0],
                ["chr1", 4000, 5000, "-", 1.0],
            ]
        )
        rows = commands.do_breaks(probes, segs, 1)
        self.assertEqual(list(rows["gene"]), ["GENE"])
        self.assertEqual(rows["probes_left"].iat[0], 3)
        self.assertEqual(rows["probes_right"].iat[0], 1)

    def test_genemetrics(self):
        """The 'genemetrics' command."""
        probes = cnvlib.read("formats/amplicon.cnr")
        rows = commands.do_genemetrics(probes, is_haploid_x_reference=True)
        self.assertGreater(len(rows), 0)
        segs = cnvlib.read("formats/amplicon.cns")
        rows = commands.do_genemetrics(
            probes, segs, 0.3, 4, is_haploid_x_reference=True
        )
        self.assertGreater(len(rows), 0)

    def test_genemetrics_drop_low_coverage_applies_to_stats(self):
        """With skip_low, a gene's statistics cover the bins its log2 does.

        The log2 column excludes zero-coverage bins under --drop-low-coverage.
        Statistics computed over all of the gene's bins instead would describe
        a different set: a mean and an interval pulled toward the placeholder
        value, around a log2 that never saw it.
        """
        log2 = [0.4, 0.5, 0.6, 0.5, 0.4, 0.6, -20.0, -20.0]
        n_bins = len(log2)
        cnarr = cnary.CopyNumArray(
            pd.DataFrame(
                {
                    "chromosome": "chr1",
                    "start": np.arange(n_bins) * 1000,
                    "end": np.arange(n_bins) * 1000 + 500,
                    "gene": "GENE",
                    "log2": log2,
                    "depth": [100.0] * 6 + [0.0] * 2,
                    "weight": 1.0,
                }
            )
        )
        (row,) = commands.do_genemetrics(
            cnarr,
            threshold=0,
            min_probes=1,
            skip_low=True,
            location_stats=["mean", "median"],
            spread_stats=["stdev"],
            interval_stats=["ci", "pi"],
        ).itertuples()
        self.assertAlmostEqual(row.log2, 0.5)
        self.assertAlmostEqual(row.mean, 0.5)
        self.assertAlmostEqual(row.median, 0.5)
        self.assertLess(row.stdev, 0.2)
        self.assertGreater(row.ci_lo, 0.3)
        self.assertLessEqual(row.ci_lo, row.log2)
        self.assertLessEqual(row.log2, row.ci_hi)
        self.assertAlmostEqual(row.pi_lo, 0.4, places=1)

    def test_genemetrics_counts_low_coverage_bins(self):
        """The low_probes column counts a gene's zero-coverage bins.

        The count is the same whether or not those bins are dropped, so it
        shows how many placeholder values a default log2 includes, and how
        many of the gene's bins --drop-low-coverage left out.
        """
        cnarr = cnary.CopyNumArray(
            pd.DataFrame(
                {
                    "chromosome": "chr1",
                    "start": np.arange(8) * 1000,
                    "end": np.arange(8) * 1000 + 500,
                    "gene": ["HOLEY"] * 5 + ["WHOLE"] * 3,
                    "log2": [0.5, -20.0, 0.5, -20.0, 0.5, 0.5, 0.5, 0.5],
                    "depth": [100.0, 0.0, 100.0, 0.0, 100.0, 90.0, 90.0, 90.0],
                    "weight": 1.0,
                }
            )
        )
        for skip_low in (False, True):
            with self.subTest(skip_low=skip_low):
                table = commands.do_genemetrics(
                    cnarr, threshold=0, min_probes=1, skip_low=skip_low
                ).set_index("gene")
                self.assertEqual(table.loc["HOLEY", "probes"], 5)
                self.assertEqual(table.loc["HOLEY", "low_probes"], 2)
                self.assertEqual(table.loc["WHOLE", "probes"], 3)
                self.assertEqual(table.loc["WHOLE", "low_probes"], 0)

    def test_genemetrics_statistics_survive_a_gene_without_usable_bins(self):
        """A gene with no usable bins reports NaN statistics, not missing columns.

        With segments and --drop-low-coverage, a fully deleted gene is still
        reported, at its segment's log2 value, although none of its own bins
        remain. The table takes its columns from its first row, so a first
        gene without the statistic fields would remove them from every gene.
        """
        log2 = [-20.0, -20.0, -20.0, 1.0, 1.2, 0.8, 1.0]
        n_bins = len(log2)
        cnarr = cnary.CopyNumArray(
            pd.DataFrame(
                {
                    "chromosome": "chr1",
                    "start": np.arange(n_bins) * 1000,
                    "end": np.arange(n_bins) * 1000 + 500,
                    "gene": ["DEL"] * 3 + ["AMP"] * 4,
                    "log2": log2,
                    "depth": [0.0] * 3 + [50.0] * 4,
                    "weight": 1.0,
                }
            )
        )
        segments = cnary.CopyNumArray(
            pd.DataFrame(
                {
                    "chromosome": "chr1",
                    "start": [0, 3000],
                    "end": [2500, 6500],
                    "gene": ["DEL", "AMP"],
                    "log2": [-5.0, 1.0],
                    "probes": [3, 4],
                    "weight": [3.0, 4.0],
                }
            )
        )
        table = commands.do_genemetrics(
            cnarr,
            segments,
            min_probes=1,
            skip_low=True,
            is_sample_female=True,
            location_stats=["mean"],
            spread_stats=["stdev"],
            interval_stats=["pi", "ci"],
        ).set_index("gene")
        stat_cols = ["mean", "stdev", "ci_lo", "ci_hi", "pi_lo", "pi_hi"]
        # The interval columns keep one order, whatever order they were
        # requested in
        self.assertEqual([col for col in table.columns if col in stat_cols], stat_cols)
        self.assertTrue(table.loc["DEL", stat_cols].isna().all())
        self.assertAlmostEqual(table.loc["AMP", "mean"], 1.0)
        self.assertTrue(table.loc["AMP", stat_cols].notna().all())

    def test_genemetrics_keeps_gene_and_segment_statistics_apart(self):
        """A statistic requested for the genes is not replaced by the segment's.

        `segmetrics` and `batch` write statistics to the .cns file under the
        names that genemetrics uses for the same statistics of a gene.
        """
        cnarr = cnvlib.read("formats/amplicon.cnr")
        plain = cnvlib.read("formats/amplicon.cns")
        segments = plain.copy()
        segment_values = {
            "ci_hi": 101.0,
            "ci_lo": 102.0,
            "cn": 103,
            "mean": 104.0,
            "pi_lo": 105.0,
            "stdev": 106.0,
        }
        for name, value in segment_values.items():
            segments[name] = value

        def genemetrics(segarr, **stats):
            return commands.do_genemetrics(
                cnarr, segarr, is_haploid_x_reference=True, **stats
            )

        requested = {
            "location_stats": ["mean"],
            "spread_stats": ["stdev"],
            "interval_stats": ["ci"],
        }
        expect = genemetrics(plain, **requested)
        table = genemetrics(segments, **requested)
        self.assertGreater(len(table), 0)
        pd.testing.assert_frame_equal(table[expect.columns], expect)
        for name in ("ci_hi", "ci_lo", "mean", "stdev"):
            self.assertTrue((table[f"segment_{name}"] == segment_values[name]).all())
        # Not requested for the genes, so the segment's value keeps its name
        for name in ("cn", "pi_lo"):
            self.assertTrue((table[name] == segment_values[name]).all())
            self.assertNotIn(f"segment_{name}", table)
        # The segment's values follow the columns of a table without statistics
        self.assertEqual(
            list(table.columns),
            [
                *genemetrics(segments).columns,
                "segment_ci_hi",
                "segment_ci_lo",
                "segment_mean",
                "segment_stdev",
            ],
        )

    def test_genemetrics_shifts_segment_statistics_on_chrx(self):
        """A segment's interval on chrX is adjusted for sex like its log2 value."""
        bins = pd.DataFrame(
            {
                "chromosome": ["chr1"] * 3 + ["chrX"] * 3,
                "start": [0, 1000, 2000] * 2,
                "end": [500, 1500, 2500] * 2,
                "gene": ["AUTO"] * 3 + ["SEX"] * 3,
                "log2": 0.5,
            }
        )
        segments = bins.iloc[[0, 3]].assign(
            end=2500, ci_lo=0.25, ci_hi=0.75, p_ttest=0.01, stdev=0.125
        )
        for is_haploid_x_reference, is_sample_female, shift in (
            (False, False, 1.0),
            (True, True, -1.0),
            (False, True, 0.0),
            (True, False, 0.0),
        ):
            with self.subTest(shift=shift, is_sample_female=is_sample_female):
                table = commands.do_genemetrics(
                    cnary.CopyNumArray(bins),
                    cnary.CopyNumArray(segments),
                    is_haploid_x_reference=is_haploid_x_reference,
                    is_sample_female=is_sample_female,
                )
                self.assertEqual(list(table["gene"]), ["AUTO", "SEX"])
                for name, value in (("log2", 0.5), ("ci_lo", 0.25), ("ci_hi", 0.75)):
                    self.assertEqual(list(table[name]), [value, value + shift])
                for name, value in (("p_ttest", 0.01), ("stdev", 0.125)):
                    self.assertEqual(list(table[name]), [value, value])

    @pytest.mark.slow
    def test_genemetrics_with_stats(self):
        """The 'genemetrics' command with statistics options."""
        probes = cnvlib.read("formats/amplicon.cnr")
        segs = cnvlib.read("formats/amplicon.cns")

        # Test location statistics
        result = commands.do_genemetrics(
            probes,
            segs,
            0.3,
            4,
            is_haploid_x_reference=True,
            location_stats=["mean", "median", "mode", "p_ttest"],
        )
        self.assertGreater(len(result), 0)
        self.assertIn("mean", result.columns)
        self.assertIn("median", result.columns)
        self.assertIn("mode", result.columns)
        self.assertIn("p_ttest", result.columns)
        # P-values should be between 0 and 1 (excluding NaN)
        valid_p = result["p_ttest"].dropna()
        self.assertGreater(len(valid_p), 0)
        self.assertTrue((valid_p >= 0).all())
        self.assertTrue((valid_p <= 1).all())

        # Test spread statistics
        result = commands.do_genemetrics(
            probes,
            segs,
            0.3,
            4,
            is_haploid_x_reference=True,
            spread_stats=["stdev", "sem", "mad", "mse", "iqr", "bivar"],
        )
        self.assertGreater(len(result), 0)
        for stat in ["stdev", "sem", "mad", "mse", "iqr", "bivar"]:
            self.assertIn(stat, result.columns)
            # Spread statistics should be non-negative (excluding NaN)
            valid_stat = result[stat].dropna()
            if len(valid_stat) > 0:
                self.assertTrue((valid_stat >= 0).all())

        # Test interval statistics with adaptive smoothed bootstrap
        result = commands.do_genemetrics(
            probes,
            segs,
            0.3,
            4,
            is_haploid_x_reference=True,
            location_stats=["mean", "median"],
            interval_stats=["ci", "pi"],
            alpha=0.05,
            bootstraps=50,
            smoothed=10,  # Default threshold
        )
        self.assertGreater(len(result), 0)
        self.assertIn("ci_lo", result.columns)
        self.assertIn("ci_hi", result.columns)
        self.assertIn("pi_lo", result.columns)
        self.assertIn("pi_hi", result.columns)

        # Confidence intervals should be ordered: ci_lo <= mean <= ci_hi
        # Filter out rows with NaN
        valid_rows = result.dropna(subset=["ci_lo", "ci_hi", "mean"])
        self.assertGreater(len(valid_rows), 0)
        ci_contains_mean = (valid_rows["ci_lo"] <= valid_rows["mean"]) & (
            valid_rows["mean"] <= valid_rows["ci_hi"]
        )
        # Most should contain the mean (allow some misses due to random sampling)
        self.assertGreater(ci_contains_mean.sum(), len(valid_rows) * 0.9)

        # Prediction intervals should contain the mean
        valid_rows = result.dropna(subset=["pi_lo", "pi_hi", "mean"])
        self.assertGreater(len(valid_rows), 0)
        pi_contains_mean = (valid_rows["pi_lo"] <= valid_rows["mean"]) & (
            valid_rows["mean"] <= valid_rows["pi_hi"]
        )
        self.assertGreater(pi_contains_mean.sum(), len(valid_rows) * 0.9)

        # Intervals should be properly ordered (lo <= hi)
        valid_rows = result.dropna(subset=["pi_lo", "pi_hi", "ci_lo", "ci_hi"])
        self.assertGreater(len(valid_rows), 0)
        self.assertTrue((valid_rows["ci_lo"] <= valid_rows["ci_hi"]).all())
        self.assertTrue((valid_rows["pi_lo"] <= valid_rows["pi_hi"]).all())
        # PI is usually wider than CI, but may not always be for very small
        # segments with smoothed bootstrap, so just check most cases
        pi_width = valid_rows["pi_hi"] - valid_rows["pi_lo"]
        ci_width = valid_rows["ci_hi"] - valid_rows["ci_lo"]
        self.assertGreater((pi_width >= ci_width).sum(), len(valid_rows) * 0.8)

        # Test without segments (gene-level analysis)
        result = commands.do_genemetrics(
            probes,
            None,
            0.3,
            4,
            is_haploid_x_reference=True,
            location_stats=["mean", "median"],
            spread_stats=["stdev"],
            interval_stats=["pi"],
        )
        self.assertGreater(len(result), 0)
        self.assertIn("mean", result.columns)
        self.assertIn("stdev", result.columns)
        self.assertIn("pi_lo", result.columns)
        self.assertIn("pi_hi", result.columns)

        # Test different smoothed bootstrap thresholds
        # Small threshold (0) - should use BCa for all
        result_bca = commands.do_genemetrics(
            probes,
            segs,
            0.3,
            4,
            is_haploid_x_reference=True,
            location_stats=["mean"],
            interval_stats=["ci"],
            bootstraps=50,
            smoothed=0,  # Never smooth, always BCa
        )
        self.assertGreater(len(result_bca), 0)

        # Large threshold (1000) - should use smoothed bootstrap for all
        result_smooth = commands.do_genemetrics(
            probes,
            segs,
            0.3,
            4,
            is_haploid_x_reference=True,
            location_stats=["mean"],
            interval_stats=["ci"],
            bootstraps=50,
            smoothed=1000,  # Always smooth
        )
        self.assertGreater(len(result_smooth), 0)

        # CIs should be valid (lo <= hi)
        valid_bca = result_bca.dropna(subset=["ci_lo", "ci_hi"])
        valid_smooth = result_smooth.dropna(subset=["ci_lo", "ci_hi"])
        self.assertGreater(len(valid_bca), 0)
        self.assertGreater(len(valid_smooth), 0)
        self.assertTrue((valid_bca["ci_lo"] <= valid_bca["ci_hi"]).all())
        self.assertTrue((valid_smooth["ci_lo"] <= valid_smooth["ci_hi"]).all())

    def test_import_theta(self):
        """The 'import-theta' command."""
        cns = cnvlib.read("formats/nv3.cns")
        theta_fname = "formats/nv3.n3.results"
        for new_cns in commands.do_import_theta(cns, theta_fname):
            self.assertTrue(0 < len(new_cns) <= len(cns))

    def test_metrics(self):
        """The 'metrics' command."""
        cnarr = cnvlib.read("formats/amplicon.cnr")
        segments = cnvlib.read("formats/amplicon.cns")
        result = metrics.do_metrics(cnarr, segments, skip_low=True)
        self.assertEqual(result.shape, (1, 6))
        values = result.loc[0, result.columns[1:]]
        for val in values:
            self.assertGreater(val, 0)

    def test_metrics_multisample_and_nan(self):
        """metrics over multiple samples, and with NaN bins, stays finite."""
        cnarr = cnvlib.read("formats/amplicon.cnr")
        segments = cnvlib.read("formats/amplicon.cns")
        # Multiple samples -> one row each
        multi = metrics.do_metrics([cnarr, cnarr], [segments, segments], skip_low=True)
        self.assertEqual(multi.shape, (2, 6))
        # A NaN log2 bin must not poison the residual-scale estimators
        nan_cnarr = cnarr.copy()
        nan_cnarr.data.loc[nan_cnarr.data.index[0], "log2"] = np.nan
        res = metrics.do_metrics(nan_cnarr, segments, skip_low=True)
        scale_vals = res.loc[0, res.columns[2:]].to_numpy(dtype=float)
        self.assertTrue(np.all(np.isfinite(scale_vals)))

    def test_segmetrics_single_bin(self):
        """Single-probe segments get finite CIs bracketing the mean (no crash).

        Passes ``smoothed=True`` deliberately: no command line can produce a bool
        any more, so the bool arm of the ``bool | int`` union is reachable only
        from the test suite. The single-probe rows asserted on here never reach
        the smoother -- ``confidence_interval_bootstrap`` returns a zero-width
        interval before any resampling -- so what this pins is that the early
        return survives the smoothed configuration.
        """
        cnarr = cnvlib.read("formats/amplicon.cnr")
        segarr = cnvlib.read("formats/amplicon.cns")
        sm = segmetrics.do_segmetrics(
            cnarr,
            segarr,
            location_stats=["mean", "median"],
            spread_stats=["stdev"],
            interval_stats=["pi", "ci"],
            bootstraps=50,
            smoothed=True,
        )
        one = sm.data[sm.data["probes"] == 1]
        self.assertGreater(len(one), 0, "amplicon.cns has single-probe segments")
        self.assertTrue(
            ((one["ci_lo"] <= one["mean"]) & (one["mean"] <= one["ci_hi"])).all()
        )
        finite = np.isfinite(
            one[["mean", "ci_lo", "ci_hi", "pi_lo", "pi_hi"]].to_numpy(dtype=float)
        )
        self.assertTrue(finite.all())

    def test_shift_log2_matches_statistics_of_shifted_bins(self):
        """Shifting a segment's statistics is the same as shifting its bins."""
        bins = cnvlib.read("formats/amplicon.cnr")
        segments = cnvlib.read("formats/amplicon.cns")
        stats = {
            "location_stats": ["mean", "median", "mode"],
            "spread_stats": ["stdev", "sem", "mad", "mse", "iqr", "bivar"],
            "interval_stats": ["ci", "pi"],
        }
        # The bootstrap is seeded from the values, so a shift of the bins would
        # otherwise also draw a different resample
        with mock.patch.object(
            segmetrics, "_rng_from_values", lambda *_args: np.random.default_rng(1)
        ):
            shifted = segmetrics.do_segmetrics(bins, segments, **stats)
            shifted.shift_log2(0.75)
            bins["log2"] += 0.75
            segments["log2"] += 0.75
            expect = segmetrics.do_segmetrics(bins, segments, **stats)
        pd.testing.assert_frame_equal(shifted.data, expect.data, atol=1e-6)

    def test_smoothed_bootstrap_ci_is_reproducible(self):
        """Repeated ``--ci`` runs on the same input must give identical bounds.

        Both draws inside ``confidence_interval_bootstrap`` -- the resample
        indices and the Gaussian smoothing noise -- are taken from one seeded
        generator, so repeated runs on identical input agree exactly. The noise
        draw was unseeded between the NumPy modernization and this test, which
        gave ``segmetrics --ci`` and ``genemetrics --ci`` run-to-run variation in
        ``ci_lo``/``ci_hi`` for every segment at or below the
        ``--smooth-bootstrap`` threshold -- 41 of amplicon's 80 segments, enough
        to move a ``call --filter ci`` decision on a handful of them per run.

        The weights are deliberately below 1. The noise scales as ``sqrt(1 - w)``,
        so unit weights annihilate it and the unseeded code passed a
        reproducibility assertion written that way.
        """
        values = np.array([-0.3, 0.1, 0.25])
        weights = np.array([0.6, 0.8, 0.45])
        ci_args = (values, weights, 0.05)
        first = segmetrics.confidence_interval_bootstrap(*ci_args, smoothed=True)
        self.assertGreater(first[1] - first[0], 0, "smoothing must widen the interval")
        second = segmetrics.confidence_interval_bootstrap(*ci_args, smoothed=True)
        np.testing.assert_array_equal(first, second)
        # Same guarantee through the command, where the threshold rather than the
        # bool selects the smoothed path.
        cnarr = cnvlib.read("formats/amplicon.cnr")
        segarr = cnvlib.read("formats/amplicon.cns")
        n_smoothed = ((segarr["probes"] >= 2) & (segarr["probes"] <= 10)).sum()
        self.assertGreater(n_smoothed, 40, "fixture must exercise the smoothed path")
        runs = [
            segmetrics.do_segmetrics(cnarr, segarr, interval_stats=["ci"])
            for _ in range(2)
        ]
        for col in ("ci_lo", "ci_hi"):
            np.testing.assert_array_equal(runs[0][col], runs[1][col])

    def test_same_size_segments_do_not_share_a_resample_pattern(self):
        """Two segments of equal bin count must not draw the same indices.

        One fixed seed per call made the resample index matrix a function of
        ``(n_bins, bootstraps)`` alone, which left the unsmoothed interval
        equivariant under an increasing affine map of the values: the weighted
        resample means commute with ``a*x + b``, and so do BCa's jackknife
        influence values, its bias correction (a count of means below the
        observed one) and its scale-free acceleration. So
        ``ci(2v + 0.5) == 2*ci(v) + 0.5`` held to machine precision -- possible
        only while both calls share a stream. Measured on the pre-fix code, the
        two sides agreed to better than 1e-12.

        This is the property to defend rather than "the bounds differ", because
        it fails for any rewrite that keys the stream on the bin count, the
        bootstrap count, or anything else two same-size segments have in common.
        """
        rng = np.random.default_rng(7)
        values = rng.standard_normal(20) * 0.3
        weights = rng.uniform(0.4, 0.9, 20)
        scale, shift = 2.0, 0.5
        plain = segmetrics.confidence_interval_bootstrap(values, weights, 0.05)
        mapped = segmetrics.confidence_interval_bootstrap(
            scale * values + shift, weights, 0.05
        )
        self.assertFalse(
            np.allclose(mapped, scale * plain + shift, rtol=1e-6, atol=1e-6),
            f"{mapped} is the affine image of {plain}, so both segments drew the "
            "same bootstrap indices",
        )
        # Both intervals are still intervals around their own weighted mean.
        for ci, vals in ((plain, values), (mapped, scale * values + shift)):
            mean = np.average(vals, weights=weights)
            self.assertLess(ci[0], mean)
            self.assertLess(mean, ci[1])

    def test_ci_does_not_depend_on_the_rest_of_the_file(self):
        """``--ci`` on one chromosome reproduces that chromosome's rows exactly.

        The seed is derived from each segment's own values, so a segment's bounds
        cannot depend on its position in the input or on what else the input
        contained. Decorrelating same-size segments by counting iterations would
        have passed the reproducibility test above and broken this one, which is
        why it is asserted rather than left as a measured property.
        """
        cnarr = cnvlib.read("formats/amplicon.cnr")
        segarr = cnvlib.read("formats/amplicon.cns")
        whole = segmetrics.do_segmetrics(cnarr, segarr, interval_stats=["ci"])
        part = segmetrics.do_segmetrics(
            cnarr.in_range("chr7"), segarr.in_range("chr7"), interval_stats=["ci"]
        )
        self.assertGreater(len(part), 1, "fixture must have several chr7 segments")
        whole_chr7 = whole.in_range("chr7")
        for col in ("ci_lo", "ci_hi"):
            np.testing.assert_array_equal(whole_chr7[col], part[col])

    def test_ci_ignores_the_weight_columns_dtype(self):
        """Weights read as integers must give the bounds their float values give.

        Reachable through CNVkit's own writer, not only a hand-written file: it
        formats with ``%.6g``, so an all-1.0 weight column is written as ``1`` and
        reads back as int64. ``_rng_from_values`` casts before digesting for this
        reason; the consequences of not casting are recorded there.
        """
        values = np.array([-0.3, 0.1, 0.25, 0.4, -0.15])
        as_int = np.ones(len(values), dtype=np.int64)
        as_float = as_int.astype(np.float64)
        self.assertNotEqual(as_int.dtype, as_float.dtype, "case must differ in dtype")
        np.testing.assert_array_equal(
            segmetrics.confidence_interval_bootstrap(values, as_int, 0.05),
            segmetrics.confidence_interval_bootstrap(values, as_float, 0.05),
        )

    def test_bca_jackknife_matches_leave_one_out(self):
        """BCa's influence values are the leave-one-out weighted means.

        The closed form over the totals agrees with the definition only if the
        weights are carried through, so this pins the algebra rather than the
        speed: a version that forgot the weights would still be fast.
        """
        cnarr = cnvlib.read("formats/amplicon.cnr")
        values = cnarr["log2"].to_numpy()[:200]
        weights = cnarr["weight"].to_numpy()[:200]
        self.assertGreater(weights.std(), 0, "constant weights would not discriminate")
        expected = np.array(
            [
                np.average(np.delete(values, i), weights=np.delete(weights, i))
                for i in range(len(values))
            ]
        )
        observed = segmetrics._jackknife_weighted_means(values, weights)
        np.testing.assert_allclose(observed, expected, rtol=1e-12, atol=0)

    def test_smoothing_defaults_agree_across_the_relay(self):
        """Every layer that carries ``smoothed`` must default to the same value.

        The commit that turned ``--smooth-bootstrap`` from a flag into a bin-count
        threshold moved six signature defaults and missed
        ``confidence_interval_bootstrap``'s, which stayed at ``False``. That miss
        is invisible at the call sites, since each layer passes the argument on
        explicitly; it would surface only for a direct API user, as segments that
        silently stopped being smoothed. ``bootstraps`` rides the same relay and
        is checked here for the same reason.
        """
        relay = (
            segmetrics.do_segmetrics,
            segmetrics.confidence_interval_bootstrap,
            reports.do_genemetrics,
            reports.gene_metrics_by_gene,
            reports.gene_metrics_by_segment,
            reports.compute_gene_stats,
            reports.group_by_genes,
        )
        for param, dest, expected in (
            ("smoothed", "smooth_bootstrap", 10),
            ("bootstraps", "bootstrap", 100),
        ):
            for func in relay:
                default = inspect.signature(func).parameters[param].default
                self.assertEqual(
                    default,
                    expected,
                    f"{func.__module__}.{func.__name__} defaults {param} to "
                    f"{default!r}, not {expected!r}",
                )
            cli_defaults = {
                action.default
                for parser in (commands.P_segmetrics, commands.P_genemetrics)
                for action in parser._actions
                if action.dest == dest
            }
            self.assertEqual(
                cli_defaults,
                {expected},
                f"--{dest.replace('_', '-')} must default to {expected} at both "
                "subcommands that offer it, matching the library signatures above "
                "and the numbers quoted in doc/reports.rst",
            )

    @staticmethod
    def _unweighted_bins(*sizes):
        """Bins without weights in adjacent genes of the given sizes, and one
        segment for each gene.
        """
        log2 = np.random.default_rng(0).normal(0.5, 0.2, sum(sizes))
        starts = np.arange(sum(sizes)) * 1000
        genes = [f"G{i}" for i in range(len(sizes))]
        bins = pd.DataFrame(
            {
                "chromosome": "chr1",
                "start": starts,
                "end": starts + 1000,
                "gene": np.repeat(genes, sizes),
                "log2": log2,
            }
        )
        ends = np.cumsum(sizes) * 1000
        segments = pd.DataFrame(
            {
                "chromosome": "chr1",
                "start": ends - np.array(sizes) * 1000,
                "end": ends,
                "gene": genes,
                "log2": 0.5,
                "probes": sizes,
            }
        )
        return cnary.CopyNumArray(bins), cnary.CopyNumArray(segments)

    def test_statistics_without_weight(self):
        """Without weights, bins weigh 1, and unsmoothed intervals are reported."""
        bins, segments = self._unweighted_bins(1, 2, 5, 10, 11, 30)
        equal = bins.copy()
        equal["weight"] = 1.0
        stats = {
            "location_stats": ["mean"],
            "spread_stats": ["stdev"],
            "interval_stats": ["ci", "pi"],
        }
        expect = segmetrics.do_segmetrics(equal, segments, **stats)
        with self.assertLogs(level="WARNING") as seg_log:
            by_segment = segmetrics.do_segmetrics(bins, segments, **stats)
        with self.assertLogs(level="WARNING") as gene_log:
            by_gene = reports.do_genemetrics(
                bins, threshold=0, min_probes=1, is_sample_female=True, **stats
            )
        pd.testing.assert_frame_equal(by_segment.data, expect.data)
        cols = ["mean", "ci_lo", "ci_hi", "pi_lo", "pi_hi"]
        np.testing.assert_array_equal(by_gene[cols], by_segment.data[cols])
        for log in (seg_log, gene_log):
            self.assertEqual(sum("too narrow" in msg for msg in log.output), 1)

    def test_no_weight_warning_if_unaffected(self):
        """No warning unless a confidence interval would have been smoothed."""
        for sizes, kwargs in (
            ([5], {"interval_stats": ["pi"]}),
            ([5], {"location_stats": ["mean"], "spread_stats": ["stdev"]}),
            ([5], {"interval_stats": ["ci"], "smoothed": 0}),
            ([1, 11], {"interval_stats": ["ci"]}),
        ):
            bins, segments = self._unweighted_bins(*sizes)
            with (
                self.subTest(sizes=sizes, **kwargs),
                self.assertNoLogs(level="WARNING"),
            ):
                segmetrics.do_segmetrics(bins, segments, **kwargs)
                reports.do_genemetrics(
                    bins, threshold=0, min_probes=1, is_sample_female=True, **kwargs
                )

    def test_genemetrics_weight_warning_counts_used_bins(self):
        """The warning depends on the bins used, in the reported genes only."""
        bins, _segments = self._unweighted_bins(11)
        bins[0, "log2"] = params.NULL_LOG2_COVERAGE
        for skip_low, threshold, n_warnings in (
            (False, 0, 0),
            (True, 0, 1),
            (True, 9, 0),  # No genes reported
        ):
            with (
                self.subTest(skip_low=skip_low, threshold=threshold),
                mock.patch("cnvlib.segmetrics.logging.warning") as warning,
            ):
                reports.do_genemetrics(
                    bins,
                    threshold=threshold,
                    min_probes=1,
                    skip_low=skip_low,
                    is_sample_female=True,
                    interval_stats=["ci"],
                )
                self.assertEqual(
                    sum("too narrow" in call.args[0] for call in warning.mock_calls),
                    n_warnings,
                )

    def test_bintest_requires_weight(self):
        """The error names the missing column."""
        with self.assertRaisesRegex(ValueError, "'weight' column"):
            bintest.do_bintest(*self._unweighted_bins(5))

    def test_bintest_undefined_bins(self):
        """Bins without a p-value are skipped as if absent, with one warning."""
        bins, segments = self._unweighted_bins(20)
        bins["weight"] = 0.96
        bins[3, "log2"] = 2.0
        expected = bintest.do_bintest(
            bins[np.arange(20) != 7], segments, alpha=1.1
        ).data.reset_index(drop=True)
        self.assertEqual((expected["p_bintest"] < 0.005).sum(), 1)
        for column, value in (("weight", np.nan), ("weight", 1.2), ("log2", np.nan)):
            broken = bins.copy()
            broken[7, column] = value
            with (
                self.subTest(column=column, value=value),
                warnings.catch_warnings(),
                self.assertLogs(level="WARNING") as logs,
            ):
                warnings.simplefilter("error")
                result = bintest.do_bintest(broken, segments, alpha=1.1)
                pd.testing.assert_frame_equal(
                    result.data.reset_index(drop=True), expected, check_exact=True
                )
                self.assertEqual(len(logs.output), 1)
                self.assertIn("1 of 20 bins", logs.output[0])

    def test_bintest_weight_one(self):
        """A bin of weight 1 at its segment mean is tested, with p = 1."""
        bins, segments = self._unweighted_bins(20)
        bins["weight"] = 0.96
        bins[3, "log2"] = 2.0
        bins[7, "log2"] = 0.5
        bins[7, "weight"] = 1.0
        with self.assertNoLogs(level="WARNING"):
            result = bintest.do_bintest(bins, segments, alpha=1.1)
        self.assertEqual(len(result), 20)
        self.assertEqual(result["p_bintest"].iat[7], 1.0)
        self.assertLess(result["p_bintest"].iat[3], 0.005)

    def test_bintest_no_bins(self):
        """Without bins to test, the result is empty."""
        bins, segments = self._unweighted_bins(5)
        bins["weight"] = 0.96
        elsewhere = segments.as_dataframe(segments.data.assign(chromosome="chr2"))
        header_only = tabio.read(
            StringIO("\t".join(bins.data.columns) + "\n"), into=cnary.CopyNumArray
        )
        off_target = bins.copy()
        off_target["gene"] = "Antitarget"
        for name, cna, segs in (
            ("header only", header_only, None),
            ("not in segments", bins, elsewhere),
            ("off-target only", off_target, segments),
        ):
            with self.subTest(name):
                result = bintest.do_bintest(cna, segs, target_only=True)
                self.assertEqual(len(result), 0)
                self.assertIn("p_bintest", result)

    def test_segmetrics(self):
        """The 'segmetrics' command, at the smoothing default users get."""
        cnarr = cnvlib.read("formats/amplicon.cnr")
        segarr = cnvlib.read("formats/amplicon.cns")
        sm = segmetrics.do_segmetrics(
            cnarr,
            segarr,
            location_stats=["mean", "median", "mode", "p_ttest"],
            spread_stats=["stdev", "sem", "iqr"],
            interval_stats=["pi", "ci"],
            bootstraps=50,
        )
        # Restrict to segments with enough supporting probes for sane stats
        sm = sm[sm["probes"] > 3]
        self.assertTrue((sm["pi_lo"] < sm["median"]).all())
        self.assertTrue((sm["pi_hi"] > sm["median"]).all())
        self.assertTrue((sm["ci_lo"] < sm["mean"]).all())
        self.assertTrue((sm["ci_hi"] > sm["mean"]).all())
