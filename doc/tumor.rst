Tumor analysis
==============

CNVkit has been used most extensively on solid tumor samples sequenced with a
target panel or whole-exome sequencing protocol. Several options and approaches
are available to support this use case:

- If you have unpaired tumor samples, or no normal samples sequenced on the same
  platform, see the :ref:`reference` command for strategies.

- Use ``--drop-low-coverage`` to ignore bins with log2 normalized coverage
  values below -15.  Most tumor samples are not completely homogeneous. Even
  in regions of homozygous deletion in the largest tumor-cell clonal
  population, some sequencing reads will be obtained from contaminating normal
  cells without the deletion. Therefore, extremely low log2 copy ratio values
  usually do not indicate homozygous deletions but failed sequencing or mapping
  in all cells regardless of copy number status at that site, which are not
  informative for copy number. This option in the
  :ref:`batch` command applies to segmentation and the segment statistics; the option
  is also available in the :ref:`segment`, :ref:`metrics`, :ref:`segmetrics`,
  :ref:`genemetrics` and :ref:`call` commands. See :doc:`estimators` for its effect in
  each.

    - Why -15? The null log2 value substituted for bins with zero coverage is
      -20 (about 1 millionth the average bin's coverage), and the maximum
      positive shift that can be introduced by normalizing to the reference is 5
      (for bins with 1/32 the average coverage; bins below this are masked out
      by the reference). In a .cnr file, any bins with log2 value below -15 are
      probably based on dummy values corresponding to zero-coverage (perhaps
      unmappable) bins, and not real observations. A bin with a read depth of
      0 is treated the same way whatever its log2 value, which covers coverage
      computed with ``--zero-coverage-floor half-read`` (see
      :ref:`zero_coverage_floor`).

    - The rationale above assumes contaminating normal cells. In a sample of
      very high tumor purity, such as a flow-sorted population or some cell
      lines, a homozygous deletion may yield no reads at all, and this option
      then removes it from the segmentation; leave the option off for such
      samples.

- The :ref:`batch` command emits default-threshold integer copy number calls in
  each sample's ``.call.cns`` file, applying no tumor purity or ploidy
  correction (see :ref:`batch`). For purity-aware integer copy number, re-run
  the :ref:`call` command with the ``--purity`` or ``--purity-file`` option to
  calculate copy number for each sample individually using known or estimated
  tumor-cell fractions, which :doc:`heterogeneity` describes how to obtain.

- If SNV calls are available in VCF format, use the ``-v``/``--vcf`` option in
  the :ref:`call` and :ref:`scatter` commands to calculate or plot b-allele
  frequencies alongside each segment's total copy number or log2 ratio. These
  values reveal allelic imbalance and loss of heterozygosity (LOH), supporting
  and extending the inferred CNVs.
