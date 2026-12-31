Plots and graphics
==================

The :ref:`scatter` and :ref:`heatmap` plots can be used in two ways:

1. Open the plot in an interactive window with zoom and other features. This
   is also compatible with Jupyter/IPython notebooks to render the plots inline.
2. Generate a static image plot with the ``--output``/``-o`` option.

    - While PDF is a good choice to generate publication-quality figures that
      can be easily edited in Inkscape or Adobe Illustrator, other formats will
      work, indicated by the output filename extension -- e.g. "-o myplot.png"
      to create PNG, or "-o myplot.svg" to create SVG.

(The :ref:`diagram` command can only generate a PDF file.)

As with any CNVkit command, the ``-h`` option will show the complete list of
options available::

    cnvkit.py scatter -h
    cnvkit.py diagram -h
    cnvkit.py heatmap -h


.. _scatter:

``scatter``
-----------

Plot bin-level log2 coverages and segmentation calls together.  Without any
further arguments, this plots the genome-wide copy number in a form familiar to
those who have used array CGH.

::

    cnvkit.py scatter Sample.cnr -s Sample.cns
    # Shell shorthand
    cnvkit.py scatter -s TR_95_T.cn{s,r}

.. image:: _static/TR_95_T-scatter.png


The options ``--chromosome`` and ``--gene`` (or their single-letter equivalents)
focus the plot on the specified region::

    cnvkit.py scatter -s Sample.cn{s,r} -c chr7
    cnvkit.py scatter -s Sample.cn{s,r} -c chr7:140434347-140624540
    cnvkit.py scatter -s Sample.cn{s,r} -g BRAF

In the latter two cases, the genes in the specified region or with the specified
names will be highlighted and labeled in the plot.
The arguments ``-c`` and ``-g`` can be combined to e.g. highlight specific genes
in a wider context::

    # Show a chromosome arm, highlight one gene
    cnvkit.py scatter -s Sample.cn{s,r} -c chr5:100-50000000 -g TERT
    # Show the whole chromosome, highlight two genes
    cnvkit.py scatter -s Sample.cn{s,r} -c chr7 -g BRAF,MET
    # Highlight two genes in a specified range
    cnvkit.py scatter -s TR_95_T.cn{s,r} -c chr12:50000000-80000000 -g CDK4,MDM2

.. image:: _static/TR_95_T-CDK4-MDM2-scatter.png

In a plot of a chromosome or region, the size of each point increases with the
bin's weight in segmentation -- a relatively small point indicates a less reliable
bin.
Therefore, if you see a cluster of smaller points in a short segment (or where
you think there ought to be a segment, but there isn't one), then you can cast
some doubt on the copy number call in that region. The dispersion of points
around the segmentation line also visually indicates the level of noise or
uncertainty.

The bin-level log2 ratios or coverages can also be plotted without segmentation
calls::

    cnvkit.py scatter Sample.cnr

This can be useful for viewing the raw, un-corrected coverage depths when
deciding which samples to use to build a profile, or simply to see the coverages
without being helped/biased by the called segments.

The ``--trend`` option (``-t``) adds a smoothed trendline to the plot. This can
be helpful if the segmentation is not available, or if you're skeptical of the
segmentation in a region.

Selection and highlighting
``````````````````````````

Chromosome-level views are controlled with the ``--chromosome``/``-c`` and
``--gene``/``-g`` options:

- A gene name (e.g. ``-g TERT``) or multiple gene names separated by commas
  (e.g. ``-g CDK4,MDM2``) will plot the genomic region around that gene, or genes,
  and highlight the gene or genes with a vertical gold stripe.

    - Each locus where a name occurs is highlighted separately, grouped as the
      :ref:`genemetrics` command groups bins into genes.
    - If multiple genes, they must all be on the same chromosome. A name
      occurring on more than one chromosome likewise needs one chosen with
      ``-c``, e.g. ``-c chr7 -g <name>``; only its loci on that chromosome are
      plotted.
    - The ``--width``/``-w`` argument sets the margin, in base pairs, shown on each
      side of the selected genes (1 Mb by default).
    - Any other genes in the plotted region will not be shown unless also
      specified with ``-g``.

- A chromosome name alone (e.g. ``-c chr5``) plots the whole chromosome. (No
  genes are highlighted.)
- A region label with chromosome name and 1-based start and end coordinates
  (e.g. ``-c chr5:1000000-4000000``) plots the specified region, with the start
  and end coordinates as the x-axis limits. All genes in this region (that are
  labeled in the input .cnr file) are highlighted and labeled, each locus of a
  recurring name separately, as with ``-g``. Genes that share a locus, as
  overlapping genes labeled in one bin do, are labeled together on one stripe.

    - If the start or end coordinate is left off (e.g. ``-c chr5:-4000000`` or
      ``-c chr7:140000000-``), the region is extended to the end of the
      chromosome in the direction of the open coordinate. If both are left off
      (e.g. ``-c chrY:-``), the whole chromosome is shown, as with ``-c chrY``, and
      no genes are highlighted.
    - The ``-g`` option overrides the default behavior of showing all genes in
      the selection -- only the genes specified with ``-g`` will be highlighted
      and labeled. To not show any genes, specify an empty string: ``-g ''``.
      Only the loci that lie entirely within the selected region are highlighted; if
      a named gene has no such locus, that is reported as an error.
    - Only the specified region is shown, and ``-w`` adds no margin, with one
      exception. If the region contains no genes and is shorter than 10 times ``-w``
      (10 Mb by default), the region itself is highlighted and labeled "Selection",
      with a margin of ``-w`` on each side. With ``-g ''``, the region is plotted
      without this highlight and margin.

To create multiple region-specific plots at once, the regions of interest can be
listed in a separate file and passed to the ``scatter`` command with the
``-l``/``--range-list`` option. This is equivalent to creating the plots
separately with the ``-c`` option and then combining the plots into a single
multi-page PDF, named with ``-o``. The ``-g`` option has no effect on these plots.

.. note:: Only targeted genes can be highlighted and labeled; genes that are not
    included in the list of targets are not labeled in the .cnn or .cnr files and
    are therefore invisible to CNVkit.


SNV b-allele frequencies
````````````````````````

The allelic frequencies of heterozygous SNPs can be viewed alongside copy number
by passing variants as a :ref:`vcfformat` file with the ``-v`` option.
These allele frequencies are rendered in a subplot below the CNV scatter plot.

::

    cnvkit.py scatter Sample.cnr -s Sample.cns -v Sample.vcf

If only the VCF file is given by itself, just the allelic frequencies are
plotted::

    cnvkit.py scatter -v Sample.vcf

When given segments, the plot will show the median b-allele frequency values above
and below 0.5 of SNVs falling within each segment. Divergence from 0.5 indicates
loss of heterozygosity (LOH) or allelic imbalance in the tumor sample.

::

    cnvkit.py scatter -s Sample.cns -v Sample.vcf -i TumorID -n NormalID

Given a VCF with only the tumor sample called, it is difficult to focus on just
the informative SNPs because it's not known which SNVs are present and
heterozygous in normal, germline cells.
The results are better with a VCF of paired tumor and normal samples, in which somatic variants are flagged and the pair is named.
Without a paired normal sample, the VCF should be restricted to known SNP sites.
See :doc:`baf` for preparing the VCF and naming the samples.


Highlighting LOH evidence and somatic mutations
```````````````````````````````````````````````

By default, the VAF panel shows only heterozygous germline SNPs and their
median VAF within each segment, which is the appropriate signal for
detecting allelic imbalance. Two related variant classes are filtered out of
this view because including them in the segment medians would bias them:

- **Tumor-homozygous loci at germline-heterozygous positions** are evidence of
  loss of heterozygosity (LOH), the canonical second-hit mechanism for
  tumor-suppressor inactivation in genes such as ``TP53``, ``RB1``, ``PTEN``,
  and the ``BRCA1``/``BRCA2`` family.
- **Somatic SNVs** (VCF ``SOMATIC`` flag, or T/N-inferred when matched normal
  data are present) can be useful visual context alongside copy-number calls,
  for example to assess tumor mutation burden over deleted segments.

The ``--show-snvs`` flag overlays these subsets in the VAF panel with
distinct colors, while the segment medians are still calculated from the
heterozygous SNPs only::

    cnvkit.py scatter Sample.cnr -s Sample.cns -v Sample.vcf --show-snvs with-loh
    cnvkit.py scatter Sample.cnr -s Sample.cns -v Sample.vcf --show-snvs with-somatic
    cnvkit.py scatter Sample.cnr -s Sample.cns -v Sample.vcf --show-snvs all

When a matched normal sample is available, LOH evidence is restricted to loci
that are heterozygous in the normal and homozygous in the tumor -- the
stricter T/N-aware definition. In tumor-only flows the selector falls back to
any tumor-homozygous locus, with the caveat that true germline-homozygous
positions are then indistinguishable from LOH-induced homozygosity. The overlays
are also drawn where no SNP is heterozygous, as on a chromosome with complete LOH
in a tumor-only VCF.

Equal-width bins
````````````````

The x-axis normally shows genomic coordinates, so on a targeted panel most of
its width is the unprobed sequence between baits and the bins themselves are
crowded into slivers. The ``--by-bin`` flag replaces those coordinates with
bin indices, giving every bin the same width::

    cnvkit.py scatter Sample.cnr -s Sample.cns -v Sample.vcf --by-bin

Variants that share a bin are spread evenly across its width, so that they remain individually visible.
A variant between two bins is drawn on the boundary between them, because the gap has no width on this axis.
A variant before the first bin or after the last bin of its chromosome is omitted, because its distance from the bins could not be shown, and the number omitted is logged.

Each variant is assigned to a segment by its genomic coordinates, so the b-allele frequency drawn over each segment is the same as on the genomic axis, except that the omitted variants do not contribute to it.


.. _diagram:

``diagram``
-----------

Draw copy number (either individual bins (.cnn, .cnr) or segments (.cns)) on
chromosomes as an ideogram. If both the bin-level log2 ratios and segmentation
calls are given, show them side-by-side on each chromosome (segments on the left
side, bins on the right side).

::

    cnvkit.py diagram Sample.cnr
    cnvkit.py diagram -s Sample.cns
    cnvkit.py diagram -s Sample.cns Sample.cnr

Genes whose absolute log2 ratio is at least the ``-t``/``--threshold`` value (0.5 by default), in a segment or gene of at least ``-m``/``--min-probes`` bins (3 by default), are labeled on the plot.
If segments are given, their log2 ratios decide which genes are labeled.
This plot style works best with target panels of a few hundred genes at most;
with whole-exome sequencing there are often so many genes affected by CNAs that
the individual gene labels become difficult to read.

The output is a PDF file, named after the sample (e.g. ``Sample-diagram.pdf``) unless ``-o`` is given.

The bin side of a chromosome shows summarized features, because the page has only about 220 points along a chromosome of a whole genome drawn in two rows, or about 490 for a single contig, and each feature is one typographic point (1/72 inch) wide:

- Each targeted gene is one feature, with the log2 ratio that :ref:`genemetrics` reports for it without segments.
- Bins without a gene name, that is, off-target bins and all bins of an unannotated file, are combined into one feature per typographic point.
- Genes that share a point are combined, which mainly affects annotated whole-genome files. Where genes and off-target bins share a point, only the genes decide the color.

A combined feature shows the biweight location of its bins, so that a few bins without coverage do not appear as a deletion (see :doc:`estimators`).
Combining features does not affect the gene labels.

The option ``--no-squash-genes`` draws one feature per bin instead.
The result is legible only where a chromosome has few bins, such as in a small genome or a short contig.

.. image:: _static/TR_95_T-diagram.png

By default, the sex chromosomes X and Y are colorized relative to the expected
ploidy, i.e. for male samples analyzed with default options, where the X
chromosome in the input .cnr and .cns files has a log2 copy ratio near -1.0, in
the output diagram it will be shown as neutral copy number (white or faint
colors) rather than a loss (blue), because the sample's X chromosome (and Y) is
recognized and expected to be haploid. (See :doc:`sex`.)
The sample sex can be specified with the ``-x``/``--sample-sex`` option, or will
otherwise be guessed automatically.
This visual correction is done by default, but can be disabled with the option
``--no-shift-xy``.

To get the same results in text form, i.e. a table of the amplified and deleted
genes in a sample, use the :ref:`genemetrics` command.

Reducing cluttered gene labels
``````````````````````````````

With tumor WGS or exome samples, the ``diagram`` output often appears
extremely cluttered with hundreds or thousands of genes labeled.

You can reduce the number of labels by using a higher threshold (``diagram -t``)
to limit labeling to deep deletions and high-level amplifications. The
:ref:`genemetrics` command can help you determine the log2 value of genes of
interest, and then a ``-t`` value slightly below that will display only
alterations at least that extreme.

The ``-t``/``--threshold`` option is symmetric: it labels any gene whose
absolute log2 ratio meets the threshold. To label only gains or only losses,
use the directional options instead:

- ``--threshold-high`` labels only gain segments at or above the given log2
  ratio (e.g. ``--threshold-high 0.5`` shows amplifications only).
- ``--threshold-low`` labels only loss segments at or below the given log2
  ratio, which is normally negative (e.g. ``--threshold-low -0.5`` shows
  deletions only). Setting it very low, such as ``--threshold-low -25``,
  suppresses loss labels entirely.

Both directional options may be given together to apply asymmetric cutoffs to
gains and losses. The directional options are mutually exclusive with the
symmetric ``-t``/``--threshold``.

To label a specific set of genes rather than every gene that meets the
threshold, pass their names (comma-separated) to ``--gene``::

    cnvkit.py diagram -s Sample.cns --gene MYC,ERBB2,KRAS

Only the named genes are labeled, among those that pass the threshold; other
genes co-binned with a requested gene are not shown. (Unlike :ref:`scatter`,
``diagram`` has no ``-g`` short form for this option, because ``-g`` is the
deprecated alias for ``--sample-sex``.)

To reduce the number of false-positive calls in the .cns file (see
:doc:`calling`), consider:

- Making the initial segmentation more stringent with ``segment -t`` or a larger
  bin size
- Filtering segments by confidence interval via :ref:`segmetrics --ci
  <segmetrics>` and :ref:`call --filter ci <call>`

Alternatively, simply stick to the :ref:`scatter` and :ref:`heatmap` plots for
visualizing these samples.


.. _heatmap:

``heatmap``
-----------

Draw copy number (either bins (.cnn, .cnr) or segments (.cns)) for multiple
samples as a heatmap.

To get an overview of the larger-scale CNVs in a cohort, use the
"heatmap" command on all .cns files::

    cnvkit.py heatmap *.cns

.. image:: _static/heatmap-tr-nod.png

The color range can be subtly rescaled with the ``-d`` option to de-emphasize
low-amplitude segments, which are likely spurious CNAs::

    cnvkit.py heatmap *.cns -d

.. image:: _static/heatmap-tr.png

A heatmap can also be drawn from bin-level log2 coverages or copy ratios (.cnn,
.cnr), but this can be slow to render at the genome-wide level.
Consider doing this with a smaller number of samples and only for one chromosome
or chromosomal region at a time, using the ``-c`` option::

    cnvkit.py heatmap TR_9*T.cnr -c chr12
    cnvkit.py heatmap TR_9*T.cnr -c chr7:125000000-145000000

.. image:: _static/heatmap-tr-chr12.png

If an output file name is not specified with the ``-o`` option, an interactive
matplotlib window will open, allowing you to select smaller regions, zoom in,
and save the image as a PDF or PNG file.

The samples are shown in the order in which they are given on the command line.
The shell expands a pattern such as ``*.cns`` alphabetically; to use another order,
list the files individually. You can use
the Unix shell to take the names from a file, e.g.::

    cnvkit.py heatmap `cat filenames.txt`


As with :ref:`diagram`, the sex chromosomes X and Y are colorized relative to
the expected ploidy, based on the sample and reference sex (see :doc:`sex`).
This correction can be disabled with the option ``--no-shift-xy``.


.. _plotcustom:

Customizing plots
-----------------

The plots generated with the :ref:`scatter` and :ref:`heatmap` commands use the
Python plotting library matplotlib.

To quickly adjust the displayed area of the genome in a plot, run either
plotting command without the ``-o`` option to generate an interactive plot in a
new window. You can then resize that plot up to the full size of your screen,
use the plot window's selection mode to select a smaller area of the genome, and
use the plot window's save button to save the plot in your preferred format.

You can customize font sizes and other aspects of the plots by `configuring
matplotlib <https://matplotlib.org/stable/users/explain/customizing.html>`_.
If you're running CNVkit on the command line and not using it as a Python
library, you can place a ``matplotlibrc`` configuration file in the current
working directory (matplotlib also reads one from its configuration directory, which
``matplotlib.get_configdir()`` reports).  For example, to shrink
the font size of the x- and y-axis labels, put this line in the configuration
file::

    axes.labelsize      : small

For more control, in the Python interpreter (or a script, or a Jupyter notebook),
import the :doc:`cnvlib` module and call the ``do_scatter`` or ``do_heatmap``
function to create a plot. Set default font sizes before creating the plot; afterward,
you can modify the plot elements with matplotlib::

    from glob import glob
    from matplotlib import pyplot as plt
    import cnvlib

    plt.rcParams["font.size"] = 9.0
    segments = [cnvlib.read(f) for f in glob("*.cns")]
    ax = cnvlib.do_heatmap(segments)
    ax.set_title("All my samples")
    plt.show()
