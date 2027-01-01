Text and tabular reports
========================

.. _breaks:

``breaks``
----------

List the targeted genes in which a segmentation breakpoint occurs.

::

    cnvkit.py breaks Sample.cnr Sample.cns

This helps to identify genes in which (a) an unbalanced fusion or other
structural rearrangement breakpoint occurred, or (b) CNV calling is
simply difficult due to an inconsistent copy number signal.

The output is a text table of tab-separated values, which is amenable to further
processing by scripts and standard Unix tools such as ``grep``, ``sort``,
``cut`` and ``awk``.

Genes are located as the :ref:`genemetrics` command locates them: where the same
gene name recurs at several separate loci, each locus is considered on its own,
rather than one span stretching from the name's first occurrence to its last. A
bin labeled with several comma-separated gene names, as happens where genes
overlap, belongs to each of those genes, so a breakpoint there is reported once
per gene -- one row apiece, with the same location and change -- and never as a
single row naming a gene that does not exist.

Columns:

- *gene*, *chromosome* -- as in .cns (see :ref:`cnxformat`), the gene where
  the breakpoint occurs and the chromosome it lies on.
- *location* -- the ``end`` coordinate of the segment to the left of the breakpoint.
- *change* -- the ``log2`` value of the segment to the right of the breakpoint, minus
  that of the segment to the left.
- *probes_left*, *probes_right* -- the number of bins on each side of the
  breakpoint within the gene. (Not the same as the number of bins supporting
  each segment; just the portion within the gene.) These are the same bins
  :ref:`genemetrics` counts in its *probes* column, without ``-s``, including
  any off-target or placeholder bins the gene's run absorbs, so the two add up
  to it.

Breakpoints with more bins on their smaller side are listed first.
The ``-m``/``--min-probes`` option sets the number of bins required on each side (1 by
default).

For example, to get a list of the names of genes that contain a possible copy
number breakpoint (e.g. unbalanced translocation)::

    cnvkit.py breaks Sample.cnr Sample.cns | cut -f1 | sort -u > gene-breaks.txt


.. _genemetrics:

``genemetrics``
---------------

Identify targeted genes with copy number gain or loss above or below a
threshold. (The command name ``gainloss`` is accepted as a deprecated alias.)

::

    cnvkit.py genemetrics Sample.cnr
    cnvkit.py genemetrics Sample.cnr -s Sample.cns -t 0.4 -m 5 -y

The first four columns of output table show each targeted gene's name and its
genomic coordinates, spanning the run of bins carrying that label in the
original target BED file, and thus the .cnr file. Where the same gene name
recurs at several separate loci, as small-RNA and repeat-family names do when
whole-genome bins are annotated from refFlat, each locus gets its own row
rather than one row stretching from the first occurrence to the last.

The remaining output columns have slightly different meaning depending on
whether or not segments were provided. Without segments (.cnr alone):

- *log2*: Weighted mean of log2 ratios of all the gene's bins, including any
  off-target intronic bins. A bin with no coverage enters this mean at its
  placeholder value unless ``--drop-low-coverage`` is given; see
  :doc:`estimators` for how to interpret a value that includes placeholder
  bins.
- *depth*: Weighted mean of un-normalized read depths across all this gene's
  bins.
- *weight*: Sum of this gene's bins' weights.
- *probes*: The number of bins assigned to this gene.
- *low_probes*: The number of those bins that have no usable coverage, by the
  criteria of ``--drop-low-coverage``. The count is the same with and without
  that option: without it, this many placeholder values entered *log2*; with
  it, this many bins were left out.

With segments (``-s``):

- *log2*: The log2 ratio value of the segment covering the gene, i.e. weighted
  mean of all bins covered by the whole segment, not just this gene.
- *depth*, *weight*, *probes*, *low_probes*: As above, counting only the gene's bins
  within the segment.
- *segment_weight*: The sum of the weights of the bins supporting the segment.
- *segment_probes*: The number of probes supporting the segment.
- Any other columns of the .cns file, such as *cn* or *ci_lo*, are copied from
  the segment under the same name. If the same statistic is requested for the
  genes, e.g. with ``--ci``, then *ci_lo* and *ci_hi* are the gene's own values,
  and the segment's are given as *segment_ci_lo* and *segment_ci_hi*. The
  intervals calculated by :ref:`batch` are 50% confidence intervals, while the
  default of ``genemetrics --ci`` is 95%.

On chromosome X, *log2* is adjusted by 1 if the sample's sex does not match the
ploidy of X in the reference. The averages and intervals copied from the .cns
file are adjusted in the same way, but a *p_ttest* column is not. If
``--diploid-parx-genome`` is given, bins and segments that lie within the
pseudoautosomal regions are not adjusted (see :doc:`sex`).

The ``-t``/``--threshold`` and ``-m``/``--min-probes`` options are used to
control which genes are reported:

- A threshold of .2 (the default) will report single-copy gains and losses in a
  completely pure tumor sample (or germline CNVs), but a lower threshold would
  be necessary to call somatic CNAs if significant normal-cell contamination is
  present.
- Some likely false positives can be eliminated by dropping CNVs that cover a
  small number of bins, at the risk of missing some true positives.
  With ``-m 3``, the default, genes where only 1 or 2 bins show copy number
  change will not be reported.
  This applies to the segment's bin count (*segment_probes*) if segments are
  provided with ``-s``, otherwise it's the gene's bin count (*probes*).

Specify the reference X-chromosome ploidy (``-y`` if the same option was used
when constructing the reference) to ensure CNVs on the X chromosome are reported
correctly; otherwise, a large number of spurious gains or losses may be
reported.

.. note:: Where more than one segment overlaps the gene, i.e. if the gene
    contains a breakpoint, each segment that passes the ``-t`` and ``-m`` filters is
    reported as a separate row for the same gene. If a large-scale CNA covers
    multiple genes, each of those genes will be listed individually.

The output is a text table of tab-separated values, like that of :ref:`breaks`.
Continuing the Unix example, we can try ``genemetrics`` both with and without the
segment files, take the intersection of those as a list of "trusted" genes, and
visualize each of them with :ref:`scatter`::

    cnvkit.py genemetrics Sample.cnr -s Sample.cns | tail -n+2 | cut -f1 | sort -u > segment-genes.txt
    cnvkit.py genemetrics Sample.cnr | tail -n+2 | cut -f1 | sort -u > ratio-genes.txt
    comm -12 ratio-genes.txt segment-genes.txt > trusted-genes.txt
    for gene in `cat trusted-genes.txt`
    do
        cnvkit.py scatter -s Sample.cn{s,r} -g $gene -o Sample-$gene-scatter.pdf
    done

Versions of CNVkit before 0.9.15 differ from the description above:

- There was no *low_probes* column, so every column after *probes* was one position to
  the left.
- ``--drop-low-coverage`` did not apply to the statistics requested with ``--mean``,
  ``--ci`` and the other statistic options.
- On chromosome X, only *log2* was adjusted, not the averages and intervals copied from
  the .cns file.
- In versions 0.9.13 and 0.9.14, the segment's value was written in place of the gene's
  if a requested statistic was already a column of the .cns file.
- In versions 0.9.9 to 0.9.12, the bin after each gene was also counted as part of it, so
  *end*, *log2*, *depth* and *weight* were not those of the gene alone, and its number of
  bins was one too high. In versions 0.9.7 and 0.9.8, genes after the first chromosome or,
  with ``-s``, after the first segment, were missing or were given the values of other
  bins.


.. _sex:

``sex``
-------

Guess samples' chromosomal sex from the relative coverage of chromosomes X and Y.
The output is a table with the columns *sample* (the file name as given), *sex*
("Female", "Male", or "Unknown" if it cannot be determined), and *X_logratio* and
*Y_logratio*, the log2 ratios of chromosomes X and Y relative to the autosomes.

::

    cnvkit.py sex *.cnn *.cnr *.cns
    cnvkit.py sex -y *.cnn *.cnr *.cns

If there is any confusion in specifying either the sex of the sample or the
construction of the reference copy number profile, you can check what happened
using the ``sex`` command.
If the reference and intermediate .cnn files are available (.targetcoverage.cnn
and .antitargetcoverage.cnn, which are created before most of CNVkit's
corrections), CNVkit can report the reference sex and the sample's relative coverage of
the X and Y chromosomes::

    cnvkit.py sex reference.cnn Sample.targetcoverage.cnn Sample.antitargetcoverage.cnn

The output looks like this::

    sample	sex	X_logratio	Y_logratio
    reference.cnn	Female	-0.176	-1.06
    Sample.targetcoverage.cnn	Female	-0.0818	-12.5
    Sample.antitargetcoverage.cnn	Female	-0.265	-15.1

If the ``-y`` option was not specified when constructing the reference, then you have
a female reference. In the .cnr and .cns files and in :ref:`scatter` plots,
chromosome X then has a log2 ratio near 0 in female samples and near -1 in male
samples; :ref:`diagram` and :ref:`heatmap` adjust it to the sample's sex by default
(see :doc:`sex`).


.. _metrics:

``metrics``
-----------

Calculate the spread of bin-level copy ratios from the corresponding final
segments using several statistics.
These statistics help quantify how "noisy" a sample is and help to decide which
samples to exclude from an analysis, or to select normal samples for a reference
copy number profile.

For a single sample::

    cnvkit.py metrics Sample.cnr -s Sample.cns

(Note that the order of arguments and options matters here, unlike the other
commands: Everything after the ``-s`` flag is treated as a segment dataset.)
Without ``-s``, the deviations are measured from the median of each chromosome.

Multiple samples can be processed together to produce a table::

    cnvkit.py metrics S1.cnr S2.cnr -s S1.cns S2.cns
    cnvkit.py metrics *.cnr -s *.cns

Several bin-level log2 ratio estimates for a single sample, such as the
uncorrected on- and off-target coverages and the final bin-level log2 ratios,
can be compared to the same final segmentation (reusing the given segments for
each coverage dataset)::

    cnvkit.py metrics Sample.targetcoverage.cnn Sample.antitargetcoverage.cnn Sample.cnr -s Sample.cns


In each case, given the bin-level copy ratios (.cnr) and segments (.cns) for a
sample, the log2 ratio value of each segment is subtracted from each of the bins
it covers, and several estimators of `spread
<https://en.wikipedia.org/wiki/Statistical_dispersion>`_ are calculated from the
residual values.
The output table shows for each sample:

- Total number of segments (in the .cns file) -- a large number of segments can
  indicate that the sample has either many real CNAs, or noisy coverage and
  therefore many spurious segments.
- Uncorrected sample `standard deviation
  <https://en.wikipedia.org/wiki/Standard_deviation>`_ -- this measure is prone
  to being inflated by a few outliers, such as may occur in regions of poor
  coverage or if the targets used with CNVkit analysis did not exactly match the
  capture. (Also note that the log2 ratio data are not quite normally
  distributed.) However, if a sample's standard deviation is drastically higher
  than the other estimates shown by the ``metrics`` command, that helpfully
  indicates the sample has some outlier bins.
- `Median absolute deviation
  <https://en.wikipedia.org/wiki/Median_absolute_deviation>`_ (MAD) -- very
  `robust <https://en.wikipedia.org/wiki/Robust_measures_of_scale>`_ against
  outliers, but less `statistically efficient
  <https://en.wikipedia.org/wiki/Efficiency_%28statistics%29>`_.
- `Interquartile range <https://en.wikipedia.org/wiki/Interquartile_range>`_
  (IQR) -- another robust measure that is easy to understand.
- Tukey's `biweight midvariance
  <https://www.itl.nist.gov/div898/software/dataplot/refman2/auxillar/biwmidv.htm>`_
  -- a robust and efficient measure of spread. The value reported is its square root,
  which is on the same scale as the standard deviation.

Note that many small segments will fit noisy data better, shrinking the
residuals used to calculate the other estimates of spread, even if many of the
segments are spurious. One possible heuristic for judging the overall noisiness
of each sample in a table is to multiply the number of segments by the biweight
midvariance -- the value will tend to be higher for unreliable samples.
Check questionable samples for poor coverage (using e.g. `bedtools
<https://bedtools.readthedocs.io/en/stable/>`_, `chanjo
<https://github.com/Clinical-Genomics/chanjo>`_,
`IGV <https://igv.org/>`_ or `Picard CollectHsMetrics
<https://broadinstitute.github.io/picard/command-line-overview.html#CollectHsMetrics>`_).

Finally, visualizing a sample with CNVkit's :ref:`scatter` command will often
make it apparent whether a sample or the copy ratios within a genomic region can
be trusted.


.. _segmetrics:

``segmetrics``
--------------

Calculate summary statistics of the bin-level log2 ratios within each segment.
The measures of spread are calculated from the deviations of the bins from the
segment's log2 value, as in the :ref:`metrics` command; the other statistics are
calculated from the log2 ratios of the bins themselves.

Results are output in the same format as the CNVkit segmentation file (.cns),
with the stat names and calculated values printed in additional columns. Unless
``-o`` is given, the output file is named after the segment file, e.g.
``Sample.segmetrics.cns``. At least one statistic must be requested.

::

    cnvkit.py segmetrics Sample.cnr -s Sample.cns --iqr
    cnvkit.py segmetrics -s Sample.cn{s,r} --ci --pi

Supported stats:

- Alternative estimators of segment mean, which ignore bin weights: ``--mean``,
  ``--median``, ``--mode``.

- One-sample t-test of the segment's bin-level log2 ratios against 0.0
  (``--t-test``), output as a p-value in the column ``p_ttest``. The test is
  two-sided, and is undefined for a segment covering only one bin. The
  :ref:`batch` command runs this test automatically, so the column appears in
  the ``.call.cns`` file it writes; see :doc:`fileformats` for the
  interpretation of the value.

- As in :ref:`metrics`: standard deviation (``--stdev``), median absolute
  deviation (``--mad``), inter-quartile range (``--iqr``), Tukey's biweight
  midvariance (``--bivar``)

- Additionally: mean squared error (``--mse``), standard error of the mean
  (``--sem``).

- Confidence interval of the segment mean (``--ci``), estimated by bootstrap
  (100 resamplings) of the bin-level log2 ratio values within the segment. The
  upper and lower bounds are output as separate columns ``ci_lo`` and ``ci_hi``.
  Segments of ``--smooth-bootstrap`` bins or fewer (10 by default) are resampled
  with Gaussian noise added, since too few bins are available to represent the
  underlying distribution; larger segments instead receive the bias-corrected
  and accelerated (BCa) adjustment. Both the resampling and the added noise are
  drawn from a seed derived from the segment's own log2 ratios and weights, so
  repeated runs on the same input give identical bounds, and no two segments
  draw the same resample pattern merely by having the same number of bins.

  The added noise is estimated from the weights of the bins. If the .cnr file has
  no "weight" column, no noise is added for these small segments, and a warning is
  logged, because their intervals are then too narrow: in simulations with normally
  distributed bins, about 50%, 70% and 88% of the nominal 95% intervals for
  segments of 2, 3 and 10 bins contain the true mean, compared with about 93% if
  the weights match the noise of the bins. ``call --filter ci`` then calls fewer
  segments as copy-neutral. The same applies to :ref:`genemetrics`.

- Prediction interval (``--pi``), estimated by the range between the 2.5-97.5
  percentiles of the segment's bin-level log2 ratios. The upper and lower bounds
  are output as columns ``pi_lo`` and ``pi_hi``.

The ``--ci`` and ``--sem`` values obtained here can also be used in the
:ref:`call` command to call segments as copy-neutral and merge them.
