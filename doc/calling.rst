Calling copy number gains and losses
====================================

The relationship between the observed copy ratio and the true underlying copy
number depends on tumor cell fraction (purity), genome ploidy (which may be
heterogeneous in a tissue sample), and the size of the subclonal population
containing the CNA. Because of these ambiguities, CNVkit initially reports only
the estimated log2 copy ratio, and supports several approaches to deriving
absolute integer copy number or evaluating copy number gains and losses.

In a diploid genome, a single-copy gain in a perfectly pure, homogeneous sample
has a copy ratio of 3/2. In log2 scale, this is log2(3/2) = 0.585, and a
single-copy loss is log2(1/2) = -1.0.

In the :ref:`diagram` plot, for the sake of providing a clean visualization of
confidently called CNAs, the default threshold to label genes is 0.5.  This
threshold will tend to display gene amplifications, fully clonal single-copy
gains in fairly pure samples, most single-copy losses, and total (homozygous)
deletions.

When using the :ref:`genemetrics` command, choose a threshold to suit your needs
depending on your knowledge of the sample's purity, heterogeneity, and likely
features of interest. As a starting point, try 0.1 or 0.2 if you are going to
do your own filtering downstream, or 0.3 if not.

To evaluate the level of support for each segment, use the :ref:`segmetrics`
command. In particular, the ``--ci`` option estimates the confidence interval of
the segment mean: the difference between the upper and lower limits suggests the
reliability of the estimate, and the value of the upper or lower limit suggests
the minimum loss or gain value, respectively, supported by the bin-level log2
ratios in that segment.

The :ref:`call` command implements two simple methods to convert the log2
ratios in a segmented .cns file to absolute integer copy number values. Given
known or estimated tumor purity and ploidy values, this command can also adjust
for :doc:`tumor heterogeneity <heterogeneity>`.

A .cns file can be converted to BED or VCF format using the :ref:`export`
command. These output styles display the inferred absolute integer copy number
value of each segment. To first adjust for known purity and ploidy of the
sample, or apply log2 thresholds for integer calls, use :ref:`call` before
exporting.


.. _filter_merge:

Filtering and merging
---------------------

The :ref:`call` command provides two mechanisms for reducing the number of segments: **filtering** (``--filter``) and **merging** (``--merge``).

**Filtering** (``--filter``) merges or drops segments that do not support a copy number change:

- ``--filter ci``: Call a segment as copy-neutral if its confidence interval (from
  :ref:`segmetrics` ``--ci``) includes the neutral log2 ratio, and merge adjacent
  segments with such intervals. Segments whose interval lies entirely above or below
  the neutral log2 ratio are preserved individually.
- ``--filter sem``: Like ``ci``, but constructs a 95% confidence interval from the
  standard error of the mean (from :ref:`segmetrics` ``--sem``).
- ``--filter cn``: After copy number calling, merge adjacent segments that have
  the expected neutral copy number (e.g. 2 for autosomes, 1 for chrX in males, in a
  diploid genome), rounded to an integer. Non-neutral segments are preserved
  individually even if adjacent segments share the same CN.
- ``--filter ampdel``: Keep only segments with 5 copies or more, or with 0 copies,
  and drop all others, including single-copy gains and losses.

The ``ci`` and ``sem`` filters state that a segment is neutral in the "cn" column, and in "cn1" and "cn2" if these are present, but do not set its log2 ratio to a neutral value.
Outputs that use the log2 ratio, such as SEG files and heatmaps, therefore still show the measured value.
The rules are:

- The neutral log2 ratio is 0 on the autosomes.
  On chromosome X, it depends on the sex of the sample and the reference; see the table in :doc:`sex`.
  On chromosome Y, it is 0 in a male sample; in a female sample, these filters do not apply to chromosome Y.
  If ``--diploid-parx-genome`` is given, it is 0 in the pseudoautosomal regions of X, and the filters do not apply to those of Y.
  Segments whose neutral log2 ratios or neutral copy numbers differ are not merged.
- The neutral copy number is assigned regardless of the calling method, and of any cutoffs given with ``-t``.
- A segment that the calling method assigns 0 copies remains at 0 copies and is not merged, however wide its interval, so that a focal homozygous deletion is not dismissed.
- A segment without an interval is called by its log2 ratio, and is not merged.
  This applies to ``sem`` for segments of a single bin, which have no standard error.
- With ``-m none``, segments are only merged.
  Those that the default method would assign 0 copies, with the same ploidy, purity and cutoffs, are not merged.
- An interval that does not include the neutral log2 ratio has no effect on the call.
  The segment can still be called as neutral by its log2 ratio.

The wider the interval, the more segments are called as neutral, including some that have a true copy number change.
This matters most in samples of low purity, where the log2 ratios of single-copy changes are close to 0.
A segment of few bins also has a wide interval if its bins disagree.

**Merging** (``--merge``) addresses over-segmentation by combining adjacent
segments that likely represent the same event:

- ``--merge bic``: Use the Bayesian Information Criterion to decide whether
  adjacent segments should be merged based on their log2 values. This runs
  before copy number calling. The variance of each segment is taken from the
  ``stdev`` column (from :ref:`segmetrics` ``--stdev``) if present, or else
  estimated from the segment's weight.
  Segments that would be called as 0 copies are merged only with each other, so
  that a focal homozygous deletion is not averaged with its neighbors. As with the
  ``ci`` and ``sem`` filters, the default method decides this if ``-m none`` is
  given.
- ``--merge cn``: Merge any adjacent segments with the same integer copy number.
  Unlike ``--filter cn`` which only merges neutral segments, this merges all
  same-CN segments (e.g. two adjacent cn=1 losses).

Where segments are merged, "probes" and "nbaf" are summed, while "log2" and "baf" are averaged, weighted by the segments' weights.
If the file has no "weight" column, as in the output of :ref:`import-seg`, the segments are weighted by "probes" instead.
If that column is missing, too, they are weighted equally, and the output gains a "probes" column that counts the merged segments, not bins.
The average "baf" leaves out segments without a value, and mirrors the other values to the same side of 0.5, since 0.1 and 0.9 indicate the same allelic imbalance.

Segments on different chromosomes are never merged.
With a VCF (``-v``), ``--filter cn``, ``--filter ampdel`` and ``--merge cn`` also do not merge segments with different allele-specific copy numbers, even if the total copy number is the same.
A segment without heterozygous SNPs has no allele-specific copy numbers.
These options merge it with its neighbors where their values agree, or where only one neighbor has values; between neighbors whose values differ, it remains a separate segment.

The ``ci``, ``sem`` and ``bic`` options are applied before copy number calling, so "baf", "nbaf" and the allele-specific copy numbers are calculated from all heterozygous SNPs in the merged segment.
The ``ci`` and ``sem`` filters do not merge two segments if their allele frequencies would give them different allele-specific copy numbers at the neutral copy number, i.e. in a diploid genome, if only one of them has lost heterozygosity.
The ``bic`` merge does not consider allele frequencies.
Even in combination with ``ci`` or ``sem``, it can merge a segment with copy-neutral loss of heterozygosity into a neighbor without it.

Filters and merges can be combined. The order of operations is:

1. Re-centering (``--center``, ``--center-at``)
2. Merging by the intervals (``ci``, ``sem``)
3. The merge that uses the log2 ratios (``bic``)
4. Rescaling for purity, and copy number calling (threshold/clonal), where the
   intervals (``ci``, ``sem``) take precedence as described above
5. Filters that use the copy number (``cn``, ``ampdel``)
6. The merge that uses the copy number (``cn``)

The steps that use the copy number are not available with ``-m none``.

Example usage::

    # Call and merge neutral segments by their intervals, and apply the BIC merge
    cnvkit.py segmetrics sample.cnr -s sample.cns --ci -o sample.segmetrics.cns
    cnvkit.py call sample.segmetrics.cns --filter ci --merge bic

    # Merge all adjacent segments with the same copy number
    cnvkit.py call sample.cns --merge cn

    # Multiple filters
    cnvkit.py call sample.segmetrics.cns --filter ci --filter cn
