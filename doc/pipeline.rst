Copy number calling pipeline
============================

.. image:: _static/workflow.png
    :align: right

Each operation is invoked as a sub-command of the main script, ``cnvkit.py``.
A listing of all sub-commands can be obtained with ``cnvkit.py --help`` or ``-h``,
and the usage information for each sub-command can be shown with the ``--help``
or ``-h`` option after each sub-command name::

    cnvkit.py -h
    cnvkit.py target -h

Most commands choose an output file name if none is given.
The :ref:`target`, :ref:`access`, :ref:`bintest`, :ref:`purity <purity>` and text reporting commands, and most :ref:`export` formats, print to standard output by default.
The matplotlib-based plotting commands (not ``diagram``) display the plots interactively on the screen by default.


.. _batch:

``batch``
---------

Run the CNVkit pipeline on one or more BAM, CRAM or :ref:`bedGraph <bedgraph_input>` files::

    # From baits and tumor/normal BAMs
    cnvkit.py batch *Tumor.bam --normal *Normal.bam \
        --targets my_baits.bed --annotate data/refFlat_hg38.txt \
        --fasta hg38.fasta --access data/access-5k-mappable.hg38.bed \
        --output-reference my_reference.cnn --output-dir results/ \
        --diagram --scatter

    # Reusing a reference for additional samples
    cnvkit.py batch *Tumor.bam -r Reference.cnn -d results/

    # Building a new reference, but no analysis. The targets are divided into bins
    # again; the given antitargets are used as they are
    cnvkit.py batch -n *Normal.bam --output-reference new_reference.cnn \
        -t my_targets.bed -a my_antitargets.bed \
        -f hg38.fasta -g data/access-5k-mappable.hg38.bed

    # Self-reference QC: build a pooled reference from the normals and analyze
    # each of them against it, computing each sample's coverage only once
    cnvkit.py batch *Normal.bam --normal *Normal.bam \
        --targets my_targets.bed -f hg38.fasta -g data/access-5k-mappable.hg38.bed \
        --output-reference normals_reference.cnn --output-dir qc/

With the ``-p`` option, process each of the BAM files in parallel, as separate
subprocesses. The status messages logged to the console will be somewhat
disorderly, but the pipeline will take advantage of multiple CPU cores to
complete sooner::

    cnvkit.py batch *.bam -r my_reference.cnn -p 8

A BAM file may appear in both the tumor/test set and the ``--normal`` set. This
supports a self-reference quality-control workflow, in which presumed-normal
samples are analyzed against a pooled reference built from themselves to identify
noisy or aberrant samples. When a sample is supplied in both roles, its target
and antitarget coverage are computed once, during reference construction, and
reused for the per-sample analysis rather than recomputed. Supplying two distinct
files that share a sample name (the filename without its extension) is an
error, since their per-sample outputs would overwrite each other.

For hybrid capture with normal samples, and with the accessible regions given by ``--access``, the pipeline executed by the ``batch`` command is equivalent to::

    cnvkit.py autobin *Normal.bam -t baits.bed -g access.hg38.bed [--annotate data/refFlat_hg38.txt --short-names]
    # Bin the off-target regions again, at the average size that autobin printed,
    # for example 120000
    cnvkit.py antitarget baits.target.bed -g access.hg38.bed --avg-size 120000 -o baits.antitarget.bed

    # For each sample...
    cnvkit.py coverage Sample.bam baits.target.bed -o Sample.targetcoverage.cnn
    cnvkit.py coverage Sample.bam baits.antitarget.bed -o Sample.antitargetcoverage.cnn

    # With all normal samples...
    cnvkit.py reference *Normal.{,anti}targetcoverage.cnn --fasta hg38.fa -o my_reference.cnn

    # For each tumor sample...
    cnvkit.py fix Sample.targetcoverage.cnn Sample.antitargetcoverage.cnn -r my_reference.cnn -o Sample.cnr
    cnvkit.py segment Sample.cnr -o Sample.segment.cns.tmp

    # Post-processing for each tumor sample...
    cnvkit.py segmetrics Sample.cnr -s Sample.segment.cns.tmp --ci --alpha 0.5 -o Sample.cns
    cnvkit.py call Sample.cns --method none --filter ci -o Sample.call.cns.tmp
    cnvkit.py call Sample.call.cns.tmp --center median --filter ci -o Sample.centered.cns.tmp
    cnvkit.py segmetrics Sample.cnr -s Sample.centered.cns.tmp --t-test -o Sample.call.cns
    cnvkit.py bintest Sample.cnr -s Sample.call.cns.tmp --target -o Sample.bintest.cns

    # Optionally, with --scatter and --diagram
    cnvkit.py scatter Sample.cnr -s Sample.call.cns -o Sample-scatter.png
    cnvkit.py diagram Sample.cnr -s Sample.call.cns -o Sample-diagram.pdf

Filenames with a ``.tmp`` suffix above stand for intermediate results that
``batch`` keeps in memory and never writes to disk.

Without ``--access``, ``batch`` does not run :ref:`access` for a hybrid capture.
It then places the off-target bins as :ref:`antitarget` does without that file.

The listing reproduces the steps ``batch`` takes, but not necessarily its numbers
to the last digit: ``batch`` hands full-precision values from one step to the
next, while the files written here round to six significant digits. Since each
segment's bootstrap is seeded from its own values, a difference that small
redraws the whole resample, so the confidence intervals differ slightly, and if a
bound lies near the neutral log2 ratio, the ``ci`` filter can treat the segment as
neutral in one and not the other.

For targeted amplicon sequencing or whole-genome sequencing, use the ``--method``
option with the value ``amplicon`` or ``wgs``, respectively (see :doc:`nonhybrid`).
The default is ``hybrid``.

The post-processing steps shown above always run, so each analyzed sample yields
three segment files rather than one:

- ``Sample.cns`` -- the segments inferred by :ref:`segment`, with a bootstrap
  confidence interval for each segment's log2 value.
- ``Sample.call.cns`` -- segments with an integer copy number assigned in the
  ``cn`` column (see :ref:`call`). Except where they are called as 0 copies,
  segments whose confidence interval includes the neutral log2 ratio have been
  called as copy-neutral, and merged where they are adjacent (see
  :ref:`filter_merge`), so this file may contain fewer segments than
  ``Sample.cns``.
- ``Sample.bintest.cns`` -- the separate test for focal events affecting single
  target bins (see :ref:`bintest`).

Downstream analyses that need segment log2 ratios should therefore use
``Sample.cns``, and those that need integer copy number ``Sample.call.cns``.

The final calling step re-centers the log2 values before assigning copy number,
which is why the ``log2`` column of ``Sample.call.cns`` does not match that of
``Sample.cns``. A single constant -- the median of the per-chromosome median log2
values on the autosomes -- is subtracted from every segment, so the whole profile
shifts by the same amount. The shift is small in an already well-centered sample,
but it is rarely exactly zero, and because the integer calls are derived from the
shifted values, a segment lying near a cutoff can be called differently than its
``Sample.cns`` log2 value would suggest. The confidence interval in ``ci_lo`` and
``ci_hi`` is shifted by the same constant.

``batch`` calls copy number with the default method and cutoffs described
under :ref:`call_methods`, and exposes none of the options that would change them:
there is no way to select another calling method, custom
``-t``/``--thresholds``, ``--purity`` or ``--ploidy`` through ``batch``, whose
own ``-m``/``--method`` selects the sequencing protocol rather than the calling
method. Of ``call``'s options, only the sample's chromosomal sex
(``-x``/``--sample-sex``), the reference's chromosome X ploidy (``-y``) and
``--diploid-parx-genome`` are passed through.
To call copy number with an estimated tumor purity, a different ploidy, or
custom cutoffs, run ``call`` on the ``.call.cns`` file afterward::

    cnvkit.py call Sample.call.cns --purity 0.65 -o Sample.purity.call.cns

The segments in that file are already merged and re-centered.
The copy numbers are assigned anew; add ``--filter ci`` to use the confidence intervals for this, as ``batch`` does.
To start from the segments as they were inferred, use ``Sample.cns`` instead.
With ``--center median``, the shift can then differ from that of ``batch``, which merges segments before it calculates the center.
In a sample of low purity, starting from ``Sample.cns`` is preferable: ``batch`` does not merge segments that it would call as 0 copies, but judges this as for a pure sample, and the log2 ratio of a homozygous deletion may not reach the cutoff for 0 copies.

See the rest of the commands below to learn about each of these steps and other
functionality in CNVkit.


.. _target:

``target``
----------

Prepare a BED file of baited regions for use with CNVkit.

::

    cnvkit.py target my_baits.bed --annotate data/refFlat_hg38.txt --split -o my_targets.bed

The BED file should be the baited genomic regions for your target capture kit,
as provided by your vendor. The ``--annotate`` and ``--short-names`` options
rewrite the region labels. The :ref:`batch` command runs this step for you,
writing a processed ``*.target.bed`` next to its other output files.

Vendor bait files sometimes repeat a region, or list baits that overlap --
for instance, two rows with the same coordinates but different symbols for a
pair of synonymous or nested genes. Every CNVkit bin must cover a distinct
stretch of the genome, so ``target`` merges overlapping baits into a single
bin labeled with the joined names of the baits it covers. Left in place,
repeated coordinates propagate through :ref:`coverage` into the
:ref:`reference` and abort :ref:`fix` with a "Duplicated genomic coordinates"
error, and overlapping baits count the reads in the shared stretch twice.

Whether the bins you get back follow your bait file's own boundaries depends
on ``--split``:

- **Without** ``--split``, only overlaps are resolved. Baits that merely abut
  each other stay separate, so a bait file you have already curated into
  meaningful capture regions comes through with its boundaries -- and its gene
  labels -- intact.
- **With** ``--split``, target sizes are normalized instead: runs of
  contiguous baits are joined and then divided into pieces of about
  ``--avg-size``, discarding the original boundaries within each run. Joining
  first is what allows a kit that tiles its exons with small baits to reach the
  requested bin size at all, since dividing alone can only make bins smaller.
  Each resulting bin is labeled for the baits it actually covers, not for the
  whole run it was cut from -- unless ``--annotate`` supplies the labels
  instead.

Since exons are of unequal size, ``--split`` is the right choice for raw
vendor baits, and the one :ref:`batch` applies.

If you don't have the capture regions BED file, but you do know which commercial
exome capture kit was used to prepare your samples, you might find the file you
need in `Astra-Zeneca's reference data repository
<https://github.com/AstraZeneca-NGS/reference_data>`_.
Otherwise, try searching the vendor's website or contacting their customer
support for the right file.  Failing that, you can try the :doc:`script
guess_baits.py <scripts>` included with the CNVkit distribution, along with the
known exonic regions for your reference genome.  But CNVkit will work much
better if you have the real capture region coordinates -- contact your
sequencing lab for help with this step.


Bin size and resolution
```````````````````````

If you need higher resolution, you can select a smaller average size for your
target and :ref:`antitarget` bins.

Unless ``--target-avg-size`` is given, the :ref:`batch` command estimates the target bin size of a hybrid capture from the normal samples (see :ref:`autobin`).
For amplicon sequencing, or with a flat reference, the default size applies.
For whole-genome sequencing, see :ref:`wgs`.

Exons in the human genome have an average size of about 200bp. The target bin
size default of 267 is chosen so that splitting larger exons will produce bins
with a minimum size of 200. Since bins that contain fewer reads result in a
noisier copy number signal, this approach ensures the "noisiness" of the bins
produced by splitting larger exons will be no worse than average.

Setting the average size of target bins to 100bp, for example, will yield about
twice as many target bins, which might result in higher-resolution segmentation.
However, the number of reads counted in each bin will be reduced by about half,
increasing the variance or "noise" in bin-level coverages.
An excess of noisy bins can make visualization difficult, and since the noise
may not be normally distributed, especially in the presence of many bins with
zero reads, the segmentation algorithm could produce less accurate results on
low-coverage samples.
In practice we see good results with an average of 200--300 reads per bin; we
therefore recommend an overall on-target sequencing coverage depth of at least
200x to 300x with a read length of 100bp to justify reducing the average target
bin size to 100bp.

For hybrid capture, if your targets are not **tiled with uniform density** --
for example, if your target panel is designed with a subset of targets having
twice or half the usual number of tiles for a fixed number of genomic bases --
you do not need to do anything in particular to compensate for this as long as
you are using a pooled :ref:`reference`. When a test sample's read depths are
normalized to the pooled reference, the log2 ratios will even out. However, the
"spread" of those bins in your pooled reference, and the "weight" of the
corresponding bins in the test sample's .cnr file, will be correspondingly
higher or lower.

If some targets are enriched separately for each sample via **spike-in**, rather
than as part of the original capture panel (which is assumed to have a fairly
consistent capture efficiency across targets for all test and control samples),
then the spike-in capture efficiency will typically vary too much to be useful
as a copy number signal. In that case, the spike-in region should **not** be
included in the target BED file, and **excluded** from the :ref:`access` regions
(which determine :ref:`antitarget` regions) by using the ``-x`` option.



Labeling target regions
```````````````````````

In case the vendor BED file does not label each region with a corresponding gene
name, the ``--annotate`` option can add or replace these labels.
Gene annotation databases, e.g. RefSeq or Ensembl, are available in "flat"
format from UCSC (e.g. `refFlat.txt for hg38
<http://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/refFlat.txt.gz>`_).
A pre-downloaded ``refFlat_hg38.txt`` is included in the ``data/`` directory of the
CNVkit source repository.
UCSC's ``refGene.txt.gz`` and GFF files work too; see :ref:`genepredformat` and
:ref:`gffformat`.

In other cases the region labels are a combination of human-readable gene names
and database accession codes, separated by commas (e.g.
"ref|BRAF,mRNA|AB529216,ens|ENST00000496384"). The ``--short-names`` option
splits these labels on commas and, for each run of consecutive regions that share an
accession, applies the shortest shared accession as the new label, without its
database prefix (e.g. "BRAF" for "ref|BRAF"). (You may find it simpler to just
apply the refFlat annotations.)

The targets do not need to be genes, but for convenience CNVkit's documentation
and source code generally refer to consecutive targeted regions with the same
label as "genes".

.. note::
    **The annotation must match your targets' genome build and chromosome
    naming.** Gene names are assigned by *coordinate overlap*, so a refFlat (or
    other annotation) from a different assembly -- or one using ``1`` where your
    targets use ``chr1`` -- will leave regions mislabeled or unlabeled. CNVkit
    raises an error when the chromosome names don't overlap at all, and warns
    when an annotation shares chromosome names but matches no coordinates (the
    usual sign of a wrong-build file).

    **Review the annotated output before relying on it.** The ``target`` command
    writes a 4-column BED whose fourth column is the gene label; spot-check that
    most regions are named (not the ``-`` placeholder) and that your genes of
    interest are present::

        cnvkit.py target my_baits.bed --annotate refFlat_hg38.txt -o my_targets.bed
        # How many regions are unlabeled ("-") vs. total?
        cut -f4 my_targets.bed | grep -c -x -- '-'
        wc -l my_targets.bed
        # Is a gene of interest present?
        grep -w EGFR my_targets.bed

    These labels carry through to the ``.cnn``/``.cnr``/``.cns`` files and the
    final calls, so a region left unlabeled here stays unlabeled downstream.


.. _access:

``access``
----------

Calculate the sequence-accessible coordinates in chromosomes from the given
reference genome, output as a BED file.

::

    cnvkit.py access hg38.fa -x excludes.bed -o access-excludes.hg38.bed
    cnvkit.py access mm10.fasta -s 10000 -o access-10kb.mm10.bed

Many fully sequenced genomes, including the human genome, contain large regions
of DNA that are inaccessible to sequencing. (These are mainly the centromeres,
telomeres, and highly repetitive regions.) In the reference genome sequence
these regions are filled in with large stretches of "N" characters.
These regions cannot be mapped by resequencing, so CNVkit avoids them when
calculating the :ref:`antitarget` bin locations.

The ``access`` command computes the locations of the accessible sequence regions
for a given reference genome based on these masked-out sequences, treating long
spans of 'N' characters as the inaccessible regions and outputting the
coordinates of the regions between them.

Other known unmappable, variable, or poorly sequenced regions can be
excluded with the ``-x``/``--exclude`` option.
This option can be used more than once to exclude several BED files listing
different sets of regions.

For the human genome, a curated list of such regions is the `ENCODE Blacklist
<https://github.com/Boyle-Lab/Blacklist>`_ (`Amemiya et al. 2019
<https://doi.org/10.1038/s41598-019-45839-z>`_), which covers regions of low
mappability and regions with anomalously high signal in sequencing experiments
regardless of cell type or assay. Version 2 of the list supersedes the ENCODE
DAC and Duke excludable-region lists from which the hg19 access file below was
built, and it excludes considerably more sequence: about 106 Mb outside the
assembly gaps of hg38, compared with about 10 Mb for the DAC and Duke lists on
hg19. To build a mappability-filtered access file for hg38 from the UCSC genome
sequence::

    curl -LO https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz
    curl -LO https://github.com/Boyle-Lab/Blacklist/raw/v2.0/lists/hg38-blacklist.v2.bed.gz
    cnvkit.py access hg38.fa.gz -x hg38-blacklist.v2.bed.gz -o access-5k-mappable.hg38.bed

Both the genome sequence and the exclusion files may be gzip-compressed. The
``access`` command omits mitochondrial and alternative contigs, so the result
covers chr1--22, chrX and chrY.

The same repository publishes the list for hg19 and other assemblies. The
original DAC and Duke lists for hg19 remain available from `UCSC
<https://hgdownload.soe.ucsc.edu/goldenPath/hg19/encodeDCC/wgEncodeMapability/>`_.

If there are many small excluded/inaccessible regions in the genome, then small,
less-reliable antitarget bins would be squeezed into the remaining accessible
regions. To avoid this, accessible regions separated by less than
``-s``/``--min-gap-size`` bases (5000 by default) are joined, allowing larger
antitarget bins to overlap the gap between them. This applies to the regions given
with ``-x``, too: a region shorter than this size is not excluded.


Precomputed access files
````````````````````````

The ``data/`` directory of the CNVkit source repository includes precomputed
access files for the human genome. They are not installed with the Python
package.

``data/access-5k-mappable.hg38.bed``
    The recommended file for hg38/GRCh38, used in the examples throughout this
    documentation. It is the output of the commands above, using version 2.0
    of the ENCODE Blacklist and the default joining distance of 5 kb, so it can
    be regenerated exactly.

``data/access-10kb.hg38.bed``
    The hg38 file distributed since CNVkit 0.9.11. Accessible regions separated by
    less than 10 kb are joined, and about 72 Mb is excluded in addition to the
    assembly gaps, mostly in regions of low mappability. The source of those
    exclusions was not recorded, so this file cannot be regenerated; it is
    retained so that existing analyses can be reproduced.

``data/access-5k-mappable.hg19.bed`` and ``data/access-5k-mappable.grch37.bed``
    The hg19 counterparts, for legacy workflows, differing from each other only
    in chromosome naming. They exclude the ENCODE DAC and Duke lists described
    above, with the default joining distance of 5 kb.

``data/access-10kb.hg19.bed``
    The hg19 assembly gaps only, joined at 10 kb, with no mappability
    exclusion.

Antitarget bins are placed within the access regions, so the access file
determines the antitarget bins and therefore the contents of the resulting
``.cnn``, ``.cnr`` and ``.cns`` files. A pooled reference and the samples
analyzed against it must share the same bins, so a reference built with
``data/access-10kb.hg38.bed`` remains valid for its samples, while changing to
another access file requires building a new reference.


.. _antitarget:

``antitarget``
--------------

Given a "target" BED file that lists the chromosomal coordinates of the tiled
regions used for targeted resequencing, derive a BED file of
off-target/"antitarget" regions.

::

    cnvkit.py antitarget my_targets.bed -g data/access-5k-mappable.hg38.bed -o my_antitargets.bed

Certain genomic regions cannot be mapped by short-read resequencing (see
:ref:`access`); we can avoid them when calculating the antitarget locations by
passing the locations of the accessible sequence regions with the ``-g`` or
``--access`` option. CNVkit will then compute "antitarget" bins only within the
accessible genomic regions specified in the "access" file. Without that option, the
bins cover each targeted chromosome from 150 kb after its start to its last target.

When normal samples of a hybrid capture are given, the :ref:`batch` command
automatically runs :ref:`autobin` to estimate
appropriate on- and off-target bin sizes from the normal sample BAM, CRAM, or
:ref:`bedGraph <bedgraph_input>` files. A bedGraph does not record chromosome
lengths, so for a hybrid capture the off-target bin size is estimated over the
accessible regions given with ``--access``, or else over those that
:ref:`access` finds in the ``--fasta`` reference genome; with neither, the
default off-target bin size applies. The default sizes also apply with a flat
reference. You can override the computed sizes with
the ``--target-avg-size`` and ``--antitarget-avg-size`` options if needed.


Off-target bin size
```````````````````

An appropriate off-target bin size is proportional to the level of on-target
enrichment, such that roughly the same number of reads are mapped to on- and
off-target bins on average. The :ref:`autobin` command prints the average on- and
off-target depths and the bin sizes estimated from them.

.. note::
    The generated off-target bins are given the label "Antitarget". CNVkit also
    accepts the label "Background", which was used by versions before 0.9.0.


.. _autobin:

``autobin``
-----------

Quickly estimate read counts or depths in a BAM, CRAM, or :ref:`bedGraph
<bedgraph_input>` file to estimate reasonable on- and (if relevant) off-target
bin sizes. If multiple files are given, use the file with median file size.

Generates target and antitarget BED files (the latter is empty for ``-m amplicon``
and ``-m wgs``), and prints a table of
estimated average read depths and recommended bin sizes on standard output.

::

    cnvkit.py autobin *.bam -t my_targets.bed -g data/access-5k-mappable.hg38.bed
    cnvkit.py autobin *.bam -m amplicon -t my_targets.bed
    cnvkit.py autobin *.bam -m wgs -b 50000 -g data/access-5k-mappable.hg38.bed --annotate data/refFlat_hg38.txt

The BAM index (.bai) is used to quickly determine the total number of reads
present in a file, and random sampling of targeted regions (``-t``) is used to
estimate average on-target read depth much faster than the :ref:`coverage`
command.

A bedGraph has neither an index of read counts nor chromosome lengths, so for a
bedGraph every depth is measured in a random sample of regions, each trimmed to
at most 10 kb: the targets, the accessible regions (``-g``) for ``-m wgs``, and
the accessible regions on targeted chromosomes minus the targets for the
off-target depth of ``-m hybrid``. Without ``-g``, or when ``-g`` leaves no
off-target region on a targeted chromosome, ``-m hybrid`` on a bedGraph
estimates only the on-target bin size, with a warning, and the antitarget BED
file it writes is empty.


.. _coverage:

``coverage``
------------

Calculate coverage in the given regions from BAM or CRAM read depths, or from a
:ref:`bedGraph <bedgraph_input>` of per-base depth.

By default, coverage is calculated via mean read depth from a pileup.
Alternatively, the ``--count`` option scans each read individually with pysam
and counts the bases it aligns within each interval, instead of using a
samtools pileup.

For short-insert libraries where the two mates of a read pair overlap --
common in FFPE and other degraded-DNA samples -- the default pileup and
``--count`` calculations both count the overlapping bases twice, inflating
apparent depth and occasionally producing artifactual focal copy-number
calls. The ``--no-overlap`` option, available on both the :ref:`coverage` and
:ref:`batch` commands, counts each fragment's mate-overlap bases once instead
(the same semantics as ``samtools depth -s``). It implies the ``--count``
algorithm, since ``samtools bedcov`` has no equivalent overlap-aware mode, and
that switch carries two further consequences: bases spanned by a read's
deletion are not counted, and the per-read scan is slower than the
samtools pileup, so ``-p``/``--processes`` is advisable on large inputs. Under
:ref:`batch`, note that automatic bin sizing (:ref:`autobin`) still estimates
depth with the overlapping bases counted twice, so when mate overlap is substantial,
the bins hold fewer reads than intended.

::

    cnvkit.py coverage Sample.bam targets.bed -o Sample.targetcoverage.cnn
    cnvkit.py coverage Sample.bam antitargets.bed -o Sample.antitargetcoverage.cnn

Summary statistics of read counts and their binning are printed to standard
error when CNVkit finishes calculating the coverage of each sample (through
either the :ref:`batch` or :ref:`coverage` commands).

.. _zero_coverage_floor:

Bins without reads
``````````````````

A bin that no read overlaps has no finite log2 depth. By default
(``--zero-coverage-floor fixed``) it is written
with a depth of 0 and a placeholder log2 value of -20, far below any measured
value, and the later commands treat it as described in :doc:`estimators`.

The ``--zero-coverage-floor half-read`` option, available on both the
:ref:`coverage` and :ref:`batch` commands, writes instead the log2 depth that
half of one read aligned across the bin would give. The value is then in the
units of the data: an empty bin lies one log2 unit below a bin that holds a
single read, at any bin size and sequencing depth. With 100-base reads and
250-base bins, for example, the floor is a depth of 0.2. Relative to an average
depth of 200, that is 10 log2 units below the typical bin; relative to an
average of two reads per bin (a depth of 0.8), it is 2 log2 units below. Empty
bins scattered among sparsely covered bins then lower a segment mean by a
fraction of a log2 unit where the placeholder lowers it by several, while an
empty bin in a deeply sequenced panel remains far below a single-copy loss.

Every bin with reads keeps its exact value, and an empty bin keeps its depth of
0, by which ``--drop-low-coverage`` and the other commands continue to
recognize it. A sample processed with this option can be normalized to an
existing reference. The sample's empty bins take different values from those
at the default setting, and its bins with reads can change slightly where the
floor lies within the range of their values, because the bias corrections in
:ref:`fix`, and the centering of the antitarget bins, include the empty bins.
A reference built from normal samples processed with the option is a different
reference: its values differ in the bins where some of those samples have no
reads, and so do the samples normalized to it.

The option has these limits:

- It takes the read length from the alignments, so it does not apply to
  :ref:`bedGraph <bedgraph_input>` input, where it is ignored with a warning,
  or to :ref:`import-picard`. Both keep the placeholder.
- The floor is not a lower bound on measured values: a bin that a single read
  overlaps by a few bases has a depth below it.
- At very low depth the floor approaches the values of the bins that hold
  reads, so a run of empty bins is less clearly distinguished as a deletion.
  Larger bins (see :ref:`autobin`) remain the remedy for bins that are too
  small for the sequencing depth.
- Sex inference from a segmented .cns file loses part of its chromosome Y
  check; see :doc:`sex`.

BAM file preparation
````````````````````

For best results, use an aligner such as `BWA-MEM
<https://bio-bwa.sourceforge.net/>`_, with the option to mark secondary mappings
of reads, and flag PCR
duplicates with a program such as `SAMBLASTER
<https://github.com/GregoryFaust/samblaster>`_, `SAMBAMBA
<https://github.com/biod/sambamba>`_, or the MarkDuplicates script in
`Picard tools <https://broadinstitute.github.io/picard/>`_, so that CNVkit will skip
these reads when calculating read depth.

.. note::
    **Marking duplicates is enough -- you don't need to remove them.** CNVkit
    excludes reads flagged as duplicates (along with unmapped, secondary, and
    QC-failed reads) from both the depth and ``--count`` coverage calculations.
    A BAM with duplicates *marked* by Picard MarkDuplicates (or SAMBLASTER,
    SAMBAMBA) therefore yields the same coverage as one with the duplicates
    physically removed. (Exception: for amplicon sequencing, do *not* mark
    duplicates at all -- see :doc:`nonhybrid`.)

CNVkit does not read base quality scores when calculating coverage, so base
quality score recalibration does not affect it. GATK ApplyBQSR rewrites the
quality scores and, apart from GATK's default filter for malformed reads, passes
every read through with its alignment and flags unchanged, so the MarkDuplicates
output and the recalibrated output yield the same coverage.

You will probably want to index the finished BAM file using `samtools
<https://samtools.sourceforge.net/>`_ or SAMBAMBA.  But if you haven't done this
beforehand, CNVkit will automatically do it for you.

.. note::
    **The BAM file must be sorted by coordinate.** CNVkit checks the order of the
    first 50 reads, and raises an error if they are not sorted. A file that becomes
    unsorted further on cannot be indexed, so CNVkit stops with an error from
    samtools instead.

.. note::
    **If you've prebuilt the BAM index file (.bai), make sure its timestamp is
    later than the BAM file's.** CNVkit will automatically index the BAM file
    if needed -- that is, if the .bai file is missing, *or* if the timestamp
    of the .bai file is older than that of the corresponding .bam file. This
    is done in case the BAM file has changed after the index was initially
    created. (If the index is wrong, CNVkit will not catch this, and coverages
    will be mysteriously truncated to zero after a certain point.) *However,*
    if you copy a set of BAM files and their index files (.bai) together over
    a network, the smaller .bai files will typically finish downloading first,
    and so their timestamp will be earlier than that of the corresponding BAM
    file. CNVkit will then consider the index files to be out of date and will
    attempt to rebuild them. To prevent this, use the Unix command ``touch``
    to update the timestamp on the index files after all files have been
    downloaded.

.. note::
    **Long-chromosome genomes are indexed automatically with CSI.** The BAI
    index format cannot address chromosomes longer than about 537 Mb, which
    excludes some plant and amphibian
    genomes such as wheat, barley, and salamander. When CNVkit indexes such a
    BAM it builds a CSI index (``.csi``) rather than BAI, and it reuses an existing
    ``.csi`` file for these genomes. No extra options
    or manual indexing are required (equivalent to running ``samtools index
    -c`` yourself).

CRAM input
``````````

CNVkit accepts CRAM files wherever it accepts BAM files, including the
:ref:`batch`, :ref:`coverage`, and :ref:`autobin` commands. Most CRAM files store
each read as its differences from an external reference genome, which is then
needed to read the file. Supply the FASTA file that the CRAM files were written
against with the ``-f``/``--fasta`` option::

    cnvkit.py coverage Sample.cram targets.bed -f hg38.fa -o Sample.targetcoverage.cnn

    cnvkit.py batch *Tumor.cram --normal *Normal.cram --targets my_targets.bed \
        --fasta hg38.fa --output-reference my_reference.cnn --output-dir results/

The :ref:`batch` command also accepts ``-f`` together with ``-r``/``--reference``,
for applying an existing copy number reference to new CRAM files. As with BAM
files, CNVkit builds a missing or outdated CRAM index (``.crai``) automatically.

.. note::
    **Without** ``-f``, **reading a CRAM file can take many hours or fail.**
    CNVkit reads alignments through pysam and HTSlib. HTSlib looks for each
    reference sequence, in order: by name in the FASTA file given with ``-f``;
    by the MD5 checksum in the ``M5`` tag of the CRAM header's ``@SQ`` line,
    first in the ``REF_CACHE`` directory and then in each location listed in
    ``REF_PATH``; and by name in the local FASTA file named in the ``@SQ``
    line's ``UR`` tag. If ``REF_PATH`` is set and none of these supplies the
    sequence, HTSlib reports ``Unable to fetch reference`` and ``Failure to
    decode slice``, and CNVkit stops with an error. If ``REF_PATH`` is not set,
    the outcome depends on the HTSlib version:

    - HTSlib 1.21 and earlier (bundled with pysam 0.23 and earlier) use the
      European Bioinformatics Institute's reference server as the default
      ``REF_PATH``, downloading each sequence and storing it in a local cache,
      ``~/.cache/hts-ref`` unless ``REF_CACHE`` is set. Fetching every chromosome
      of a large genome this way can take many hours, and is a common reason for
      CRAM processing to run far slower than BAM processing of the same data.
      HTSlib logs a warning beginning ``[W::cram_populate_ref] Creating
      reference cache directory`` only when it creates the default cache
      directory; later downloads into that directory are silent.
    - Later HTSlib versions (bundled with pysam 0.24 and later) have no default
      server, and fail with the errors above.

    Passing the matching FASTA file with ``-f`` avoids both outcomes. Where that
    is not possible, the ``seq_cache_populate.pl`` script distributed with
    samtools builds a local directory of sequences named by their MD5
    checksums, and prints the path template to assign to ``REF_CACHE``, such
    as ``/data/ref_cache/%2s/%2s/%s``. Assign the same template to ``REF_PATH``,
    so that HTSlib 1.21 and earlier do not fall back to the EBI server for a
    sequence missing from the cache. HTSlib's `reference sequence
    documentation <https://www.htslib.org/doc/reference_seqs.html>`_ describes
    these variables in full.

.. note::
    **The FASTA file must contain the same sequences the CRAM files were written
    against.** Where it differs, HTSlib reports an ``MD5 checksum reference
    mismatch``, and CNVkit stops with an error rather than computing coverage
    from misread alignments. A warning such as ``[W::sanitise_SQ_lines] Header
    @SQ length mismatch for ref chr1, 249250621 vs 248956422`` means that the
    FASTA file's sequence lengths disagree with the CRAM header, which typically
    indicates a different genome assembly (here, a CRAM header from hg19 and a
    FASTA file from hg38). Decoding can still succeed where the two sequences
    happen to agree over the region being read, so treat the warning as a sign
    that the wrong FASTA file was given, even when no error follows.

A CRAM file and a BAM file holding the same alignments yield identical coverage,
in both the default and ``--count`` calculations. Duplicate flags are
honored in CRAM input exactly as in BAM input (see the note on marking
duplicates above), and since coverage does not depend on base quality scores,
CRAM's lossy quality-score compression options do not affect it either.

.. _bedgraph_input:

bedGraph input
``````````````

The :ref:`coverage`, :ref:`autobin`, and :ref:`batch` commands also accept a
precomputed per-base read depth profile in bedGraph format, compressed with
bgzip and indexed with tabix (a ``.bed.gz`` file with a ``.tbi`` or ``.csi``
index), in place of a BAM or CRAM file. A depth profile carries no read
sequences, so it can be shared for copy number analysis where the alignments
themselves cannot. The per-base output of `mosdepth
<https://github.com/brentp/mosdepth>`_ (``{prefix}.per-base.bed.gz``) is in this
format, as is the output of ``bedtools genomecov -bg`` after ``bgzip`` and
``tabix -p bed``::

    cnvkit.py coverage Sample.per-base.bed.gz targets.bed -o Sample.targetcoverage.cnn

    cnvkit.py batch *Tumor.per-base.bed.gz --normal *Normal.per-base.bed.gz \
        --targets my_targets.bed --fasta hg38.fa --output-reference my_reference.cnn

A chromosome missing from the bedGraph is treated as having zero depth, and
chromosome names that differ only by a ``chr`` prefix are matched.

The depths are those that the program writing the bedGraph counted, so the
options that select reads -- ``-q``/``--min-mapq``, ``-c``/``--count``, and
``--no-overlap`` -- have no effect on a bedGraph and are ignored with a warning.
``--zero-coverage-floor`` is likewise ignored with a warning, because a depth
profile carries no reads to size the floor by (see :ref:`zero_coverage_floor`).
For coverage comparable to that from a BAM file, exclude the same reads that
CNVkit excludes: unmapped, secondary, QC-failed, and duplicate reads (SAM flag
0x704). mosdepth excludes these by default (``-F 1796``), and also counts the
overlapping bases of a read pair once, as ``--no-overlap`` does, unless run with
``--fast-mode``.


.. _reference:

``reference``
-------------

Compile a copy-number reference from the given files or directory (containing
normal samples). If given a reference genome (-f option), also calculate the GC
content and repeat-masked proportion of each region.

The reference can be constructed from zero, one or multiple control samples (see
below).

A reference should be constructed specifically for each target capture panel,
using a BED file listing the genomic coordinates of the baited regions.
Ideally, the control or "normal" samples used to build the reference should
match the type of sample (e.g. FFPE-extracted or fresh DNA) and library
preparation protocol or kit used for the test (e.g. tumor) samples.

A normal sample that was captured with a different bait kit than the tumor sample cannot be used as its reference, even if it comes from the same patient, because the read depth at each bait depends on the kit.
Treat such a tumor sample as one without a matched normal: use a pooled reference of normal samples captured with the same kit as the tumor, a pool of tumor samples with few CNVs (see :ref:`pooled_reference`), or a :ref:`flat reference <flat_reference>`.

For :doc:`target amplicon or whole-genome sequencing <nonhybrid>` protocols, the
"antitarget" BED and .cnn files can be omitted. Otherwise, ensure the filename
prefixes are the same for each pair of ".targetcoverage.cnn" and
".antitargetcoverage.cnn" files (as it's done by default).


.. _pooled_reference:

Paired or pooled normals
````````````````````````

Provide the ``*.targetcoverage.cnn`` and ``*.antitargetcoverage.cnn`` files
created by the :ref:`coverage` command::

    cnvkit.py reference *coverage.cnn -f hg38.fa -o Reference.cnn

To analyze a cohort sequenced on a single platform, we recommend combining all
normal samples into a pooled reference, even if matched tumor-normal pairs were
sequenced -- our benchmarking showed that a pooled reference performed slightly
better than constructing a separate reference for each matched tumor-normal
pair.
Furthermore, even matched normals from a cohort sequenced together can exhibit
distinctly different copy number biases (see `Plagnol et al. 2012
<https://doi.org/10.1093/bioinformatics/bts526>`_ and `Backenroth et al. 2014
<https://doi.org/10.1093/nar/gku345>`_); reusing a pooled reference across the
cohort provides some consistency to help diagnose such issues.

Notes on sample selection:

* You can use ``cnvkit.py metrics *.cnr -s *.cns`` to see if any samples are
  especially noisy. See the :ref:`metrics` command.

* CNVkit will usually call larger CNAs reliably down to about 10x on-target
  coverage, but there will tend to be more spurious segments, and smaller-scale
  or subclonal CNAs can be hard to infer below that point.
  This is well below the minimum coverage thresholds typically used for SNV
  calling, especially for targeted sequencing of tumor samples that may have
  significant normal-cell contamination and subclonal tumor-cell populations.
  So, a normal sample that passes your other QC checks will probably be OK to
  use in building a CNVkit reference -- assuming it was sequenced on the same
  platform as the other samples you're calling.

If normal samples are not available, it will sometimes be acceptable to build the
reference from a collection of tumor samples. You can use the ``scatter`` command
on the raw ``.cnn`` coverage files to help choose samples with relatively
minimal and non-recurrent CNVs for use in the reference.

.. _flat_reference:

With no control samples
```````````````````````

Alternatively, you can create a "flat" reference of the expected neutral copy number
for each bin from the target and antitarget interval files. Its log2 values are 0 on
the autosomes, -1 on chromosome Y, and 0 on chromosome X, or -1 with ``-y``. This
still computes the GC content of each region if the reference genome is given.

::

    cnvkit.py reference -o FlatReference.cnn -f hg38.fa -t targets.bed -a antitargets.bed

Possible uses for a flat reference include:

1. Extract copy number information from one or a small number of tumor samples
   when no suitable reference or set of normal samples is available. The copy
   number calls will not be quite as accurate, but large-scale CNVs should still
   be visible.
2. Create a "dummy" reference to use as input to the ``batch`` command to
   process a set of normal samples. Then, create a "real" reference from the
   resulting ``*.targetcoverage.cnn`` and ``*.antitargetcoverage.cnn`` files,
   and re-run ``batch`` on a set of tumor samples using this updated reference.
3. Evaluate whether a given paired or pooled reference is suitable for an
   analysis by repeating the CNVkit analysis with a flat reference and comparing
   the CNAs found with both the original and flat reference for the same
   samples.

How it works
````````````

CNVkit uses robust methods to extract a usable signal from the reference
samples.

Each input sample is first median-centered, then read-depth :doc:`bias
corrections <bias>` (the same used in the :ref:`fix` command) are performed on
each of the normal samples separately.

The samples' median-centered, bias-corrected log2 read depth values are then combined
to take the weighted average (Tukey's biweight location) and spread (Tukey's
biweight midvariance) of the values at each on- and off-target genomic bin
among all samples.
(For background on these statistical methods see `Lax (1985)
<https://doi.org/10.1080/01621459.1985.10478177>`_ and `Randal (2008)
<https://doi.org/10.1016/j.csda.2008.04.016>`_.)
To adjust for the lower statistical reliability of a smaller number of samples
for estimating parameters, a "pseudocount" equivalent to one sample of neutral
copy number is included in the dataset when calculating these values.

These values are saved in the output "reference.cnn" file as the "log2" and
"spread" columns, indicating the expected read depth and the reliability of this
estimate.

If a FASTA file of the reference genome is given, for each genomic bin the
fraction of GC (proportion of "G" and "C" characters among all "A", "T", "G" and
"C" characters in the subsequence, ignoring "N" and any other ambiguous
characters) and repeat-masked values (proportion of lowercased non-"N"
characters in the sequence)
are calculated and stored in the output "reference.cnn" file as columns "gc" and
"rmask". In a reference built from normal samples, "rmask" is filled only for the
off-target bins, because the RepeatMasker correction applies only to them.
For efficiency, the samtools FASTA index file (.fai) is used to locate the
binned sequence regions in the FASTA file.
If the GC or RepeatMasker bias corrections of the normal samples are skipped using
the ``--no-gc`` or ``--no-rmask`` options, then those columns are omitted from the
output file; if both are skipped, then the genome FASTA file (if provided) is not
examined at all.

The result is a reference copy-number profile that can then be used to correct
other individual samples.


.. note::
    As with BAM files, CNVkit will automatically index the FASTA file if the
    corresponding .fai file is missing or out of date. If you have copied the
    FASTA file and its index together over a network, you may need to use the
    ``touch`` command to update the .fai file's timestamp so that CNVkit will
    recognize it as up-to-date.


.. _fix:

``fix``
-------

Combine the uncorrected target and antitarget coverage tables (.cnn) and
:doc:`correct for biases <bias>` in regional coverage and GC content, according to
the given reference. Output a table of copy number ratios (.cnr).

::

    cnvkit.py fix Sample.targetcoverage.cnn Sample.antitargetcoverage.cnn -r Reference.cnn -o Sample.cnr

How it works
````````````

The "observed" on- and off-target read depths are each median-centered and
:doc:`bias-corrected <bias>`, as when constructing the :ref:`reference`.
The corresponding "expected" normalized log2 read-depth values from the
reference are then subtracted for each set of bins.

Bias corrections use the GC and RepeatMasker information from the "gc" and
"rmask" columns of the reference .cnn file; if those are missing (i.e. the
reference was built without those corrections), ``fix`` will skip them too (with
a warning). If you constructed the reference but then called ``fix`` with a
different set of bias correction flags, the biases could be over- or
under-corrected in the test sample -- so use the options ``--no-gc``,
``--no-rmask`` and ``--no-edge`` consistently or not at all. The same holds for
the options ``--bias-smoother`` and ``--smoothing-window-fraction``, which set how
each correction smooths over the bins; see :doc:`bias` for the defaults.

CNVkit removes the bins that meet any of these fixed conditions in the reference:

- a log2 read depth below -5 or above 5;
- a spread of log2 read depths among the normal samples above 1.0;
- a read depth of 0;
- a GC fraction below 0.3 or above 0.7, if the reference has a "gc" column (also
  with ``fix --no-gc``).

A weight between 0 and 1 is assigned to each remaining bin.
It is an estimate of 1 minus the variance of the bin's log2 ratio, and depends on:

1. The size of the bin;
2. The variability of the sample's bins, estimated separately for on- and off-target
   bins;
3. The "spread" of the bin in the reference.

The last applies only if at least one normal/control sample was used to build the reference, and then determines 90% of the bin's weight.

Finally, the on- and off-target bins are combined, their log2 ratios are centered on the median of the per-chromosome medians of the autosomes (see :doc:`estimators`), and the result is written to a .cnr file.


.. _segment:

``segment``
-----------

Infer discrete copy number segments from the given coverage table::

    cnvkit.py segment Sample.cnr -o Sample.cns

The ``cbs``, ``haar`` and ``none`` methods segment each chromosome arm independently, and can process the arms in parallel with the ``-p`` option, similar to ``batch``.
The HMM methods fit one model to the whole genome, in a single process.

The option ``--threshold``/``-t`` adjusts the sensitivity of the segmentation
method, and its meaning depends on the method:

- ``cbs``: the significance level (``alpha``) of DNAcopy's test for accepting a
  breakpoint. Default 1e-4.
- ``haar``: the false discovery rate (q-value) for accepting a breakpoint.
  Default 1e-4.
- ``hmm``, ``hmm-tumor``, ``hmm-germline``: the width, in bins, of the
  smoothing window applied to the log2 ratios before segmentation. The value is
  truncated to an integer, which must be at least 2. Widths from 2 to 7 give
  identical results, because the smoothing filter spans at least 7 bins. By default
  the width is estimated from the data, and is usually far larger.
- ``none``: not used.

For ``cbs`` and ``haar``, a smaller value yields fewer, larger segments. When
``batch`` processes whole-genome data (``-m wgs``) with either of these methods,
it segments with a threshold of 1e-6 rather than the default; ``batch`` has no
option to change the threshold, so to use another value, run ``segment`` on the
``.cnr`` file afterward. This option is unrelated to the log2 ratio cutoffs
that ``call --thresholds`` assigns to copy number states.

.. note::
   **CBS sensitivity.** CBS segmentation often changes little across a wide
   range of ``--threshold`` values. On three samples from CNVkit's test data
   (1,433 to 165,626 bins), every value from 1e-10 up to the default 1e-4
   produced the same number of segments; 0.01 added 2 to 7 segments per sample,
   and 0.05 added 5 to 26.

   Two effects account for the lower end of that range. First, a breakpoint
   supported by many bins tends to have a p-value far below any threshold from
   1e-10 to 1e-4. Second, in an interval of 200 bins or fewer, DNAcopy tests
   each candidate breakpoint by 10,000 random permutations alone, without an
   analytic approximation, and 10,000 permutations cannot resolve a p-value
   smaller than 1e-4. In such an interval, every threshold below 1e-4 gives the
   same result, which differs from the result at the default of 1e-4 only for
   a breakpoint for which exactly one permuted statistic equals or exceeds the
   observed statistic. This limit applies to every interval of 200 bins or
   fewer that CBS tests, including those it reaches by splitting a long
   chromosome arm. On longer intervals, smaller values can still remove
   breakpoints.

   To detect more, smaller segments, raise the threshold to 0.01 or more.
   Higher values also admit more breakpoints that reflect noise, and they make
   more of the segmentation depend on DNAcopy's random permutations. On the
   47-arm exome fixture described under *Permutation significance* in the next
   section, 16 different random seeds gave more than one segmentation for 1 arm at
   1e-4 and
   for 4 arms at 0.01. Trying more seeds can reveal more such arms, as that
   note reports for the default. At 0.05, CBS was also several times
   slower on the three samples above.


Segmentation methods
````````````````````

The following segmentation algorithms can be specified with the ``-m`` option:

- ``cbs`` -- the default, circular binary segmentation (CBS). This method
  performed best in our benchmarking on mid-size target panels and exomes.
  Requires R and the R package DNAcopy; no other method needs R.
- ``haar`` -- a pure-Python implementation of `HaarSeg
  <https://doi.org/10.1093/bioinformatics/btn272>`_,
  a wavelet-based method. Very fast and dependency-free, making it a good
  fallback when R is unavailable.
- ``hmm`` -- Hidden Markov Model with distance-dependent transitions and joint
  log2/BAF emissions. Estimates tumor purity and ploidy via grid search over
  marginal likelihood. Suitable for most samples.
- ``hmm-tumor`` -- HMM with an expanded state space (up to 8 copies) for
  finer-grained segmentation of tumor samples. Can detect focal amplifications
  within larger-scale gains, or focal deep deletions within hemizygous losses.
- ``hmm-germline`` -- HMM with fixed purity=1 and ploidy=2 (no grid search),
  suitable for germline samples and single-cell sequencing of mostly-diploid
  genomes.
- ``none`` -- simply calculate the weighted mean log2 value of each chromosome
  arm. Useful for testing or debugging, or as a baseline for benchmarking other
  methods.


If you installed CNVkit with ``conda`` as recommended, R and DNAcopy should have been
installed for you automatically. If you installed the R packages in a nonstandard or
non-default location, you can specify the location of the right ``Rscript``
executable you want to use with ``--rscript-path``.

The ``hmm`` and ``hmm-tumor`` methods segment the sample with the purity and
ploidy that score best in their grid search. The ``--purity-output`` option
saves that grid search, best first, in the table format of the :ref:`purity <purity>`
command, so that it can be passed to :ref:`call`::

    cnvkit.py segment Sample.cnr -m hmm-tumor -o Sample.cns --purity-output Sample.purity.tsv
    cnvkit.py call Sample.cns -m clonal --purity-file Sample.purity.tsv -o Sample.call.cns

With the other methods, including ``hmm-germline``, which assumes purity 1 and
ploidy 2, ``--purity-output`` writes no file and logs a warning.

.. note::
   **Smoothing.** By default, ``cbs`` segments the log2 ratios directly, without
   any pre-smoothing. The ``--smooth-cbs`` option enables an additional smoothing
   pass before CBS (via DNAcopy's ``smooth.CNA``), which can increase sensitivity
   on noisy data; it is opt-in and applies only to the ``cbs`` method.

   A separate Savitzky-Golay smoother draws the trend line of ``scatter --trend``
   (see :ref:`scatter`), is applied to the log2 ratios by the ``hmm`` methods, and
   provides the rolling average for ``--drop-outliers`` with every method. When it
   produces a value slightly outside the input range, it logs a ``Smoothing
   overshot ...`` message, which is informational only. (The ``haar`` method
   segments the unsmoothed log2 ratios, because HaarSeg estimates the noise from
   them.)

.. note::
   **Permutation significance.** CBS tests each candidate breakpoint against a
   permutation reference distribution, so its p-value is itself an estimate
   carrying Monte Carlo error. CNVkit fixes DNAcopy's random seed, which
   establishes two properties: repeated runs on identical input produce
   identical segments, at any ``-p`` process count, and each chromosome arm's
   segmentation is independent of what else the input file contained, so
   segmenting one chromosome reproduces that chromosome's rows from a
   whole-genome run.

   A breakpoint whose p-value falls near ``--threshold`` can still depend on
   which random stream the test draws, because the decision compares an
   estimated p-value against a fixed cutoff. Measured on a 47-arm exome
   fixture, 44 arms give the same segmentation under every seed tried, and 3
   yield more than one; raising DNAcopy's permutation count enough makes those
   three agree on the segmentation the fixed seed already produces.


Bin filtering
`````````````

Bins with a weight of 0 are dropped before segmentation. If the input file has
no "weight" column, all bins are weighted equally, each counting as 1.
Additional filters:

- ``--drop-low-coverage`` -- drop bins with a read depth of 0, or a log2 value below
  -15. Typically used with tumor samples; see :doc:`tumor` for the reasons and
  exceptions, and :doc:`germline` for samples where it should not be used.
  Without this option, such bins are segmented as though their placeholder
  log2 values were measurements, which lowers the means of the
  segments containing them and fragments haar segmentation. When at least 1%
  of autosomal bins are affected, the ``segment`` command logs a warning that
  also estimates the resulting downward shift in segment means where it is
  appreciable. See :doc:`estimators` for how each command treats these bins, and for
  why larger bins are often the better remedy.
- ``--drop-outliers FACTOR`` -- drop bins whose log2 value is further from a rolling
  average than FACTOR times the 95th percentile of such distances in the surrounding
  window. Applied by default with a factor of 10; ``--drop-outliers 0`` disables it.

The "probes" column of a segment counts the bins that remain after these filters, and its "log2" value is calculated from them.
The "weight", "depth" and "gene" columns are calculated from all input bins within the segment, including those dropped.


SNP allele frequencies
``````````````````````

If a :ref:`vcfformat` file is given with the
``--vcf`` option (and accompanying options ``-i``, ``-n``, ``-z``, and
``--min-variant-depth``, which work as in other commands), the b-allele
frequencies (BAFs) of heterozygous SNPs are used to refine segmentation, so that
allelic imbalance -- including copy-neutral loss of heterozygosity (LOH), where
the log2 ratio is flat but one allele is lost -- produces its own breakpoints. A
``baf`` column (the median mirrored BAF per segment) is added to the output,
except by the HMM methods. If the VCF has no heterozygous SNPs with allele read
counts, the segments are the same as without a VCF and ``baf`` is missing.

How the BAF is incorporated depends on the method:

- ``hmm``, ``hmm-tumor``, ``hmm-germline``: BAF is modeled *jointly* with the
  log2 ratio in a single pass (allele-specific copy-number states).
- ``haar``: a fast path for whole-genome sequencing -- HaarSeg is run separately
  on the log2 signal and on the per-bin BAF, and the **union** of their
  breakpoints is taken. A BAF shift with flat depth thus yields a breakpoint
  (catching copy-neutral LOH) without the cost of the HMM.
- ``cbs``, ``none``: after segmenting log2 ratios, a second pass
  re-segments the SNP allele frequencies within each log2-ratio-based segment
  that has more than 50 heterozygous SNPs (a 2-state HMM on the mirrored BAF). The
  parts of a segment that is split keep its log2 value, and their "probes" column
  counts SNPs.

With ``--vcf`` and a method other than HMM, versions of CNVkit before 0.9.15 could
give a segment the ``baf`` value of another. In versions 0.9.13 and 0.9.14, this
option and the ``haar`` method could also write segments that overlap. To correct such
a .cns file, run ``segment`` again on the .cnr file; running ``call`` again is not enough.

See also :doc:`calling` for suggestions on how to interpret and post-process the
resulting segments.


.. _call:

``call``
--------

Given segmented log2 ratio estimates (.cns), derive each segment's absolute
integer copy number using either:

- a list of threshold log2 values, one for each copy number state
  (``-m threshold``, the default); or
- rounding to the nearest integer copy number, after rescaling for the tumor cell
  fraction and ploidy if these are given (``-m clonal``).

::

    cnvkit.py call Sample.cns -o Sample.call.cns
    cnvkit.py call Sample.cns -y -m threshold -t=-1.1,-0.4,0.3,0.7 -o Sample.call.cns
    cnvkit.py call Sample.cns -y -m clonal --purity 0.65 -o Sample.call.cns
    cnvkit.py call Sample.cns -y -v Sample.vcf -m clonal --purity 0.7 -o Sample.call.cns

The output is another .cns file, with an additional "cn" column listing each
segment's absolute integer copy number. This .cns file is still compatible with
the other CNVkit commands that accept .cns files, and can be plotted the same
way with the :ref:`scatter`, :ref:`heatmap` and :ref:`diagram` commands.
To get these copy number values in another format, e.g. BED or VCF, see the
:ref:`export` command.

With a VCF file of SNVs (``-v``/``--vcf``), the output also has each segment's
b-allele frequency and its major and minor allele-specific copy numbers (see
:ref:`call_alleles`)::

    cnvkit.py call Sample.cns -y -v Sample.vcf -o Sample.call.cns

The ``-m none`` option performs rescaling, re-centering, and
extracting b-allele frequencies from a VCF (if requested), but does not add a
"cn" column or allele copy numbers::

    cnvkit.py call Sample.cns -v Sample.vcf --purity 0.8 -m none -o Sample.call.cns


Transformations
```````````````

**Centering.**
The ``call`` command can optionally re-center the log2 values, before any other step, though
this will typically not be needed since the .cnr files are automatically
median-centered by the :ref:`fix` command when normalizing to a reference and
correcting biases. However, if the analyzed genome is highly aneuploid and
contains widespread copy number losses or gains unequally, the default median
centering may place copy-number-neutral regions slightly above or below the
expected log2 value of 0.0. To address such cases, alternative centering
approaches can be specified with the ``--center`` option::

    cnvkit.py call -m none Sample.cns --center mode

The ``--center-at`` option subtracts a given value instead. With either option,
the averages and intervals added by :ref:`segmetrics` (``mean``, ``median``,
``mode``, ``ci_lo``, ``ci_hi``, ``pi_lo``, ``pi_hi``) are shifted together with
log2, before any ``--filter`` is applied. A ``p_ttest`` column is not
recalculated, and still refers to the log2 values before the shift.
:ref:`batch`, in contrast, applies its ``ci`` filter both before and after it
re-centers the log2 values.

**Purity and ploidy.**
If the fraction of tumor cells in the sample is known (see the page on :doc:`tumor heterogeneity <heterogeneity>`), the ``--purity`` option rescales the log2 ratios to the values expected in a completely pure tumor sample.
Each observed log2 ratio is treated as a mixture of tumor cells, in the fraction given by ``--purity``, and normal cells with the neutral copy number: ``--ploidy`` on the autosomes, and on chromosomes X and Y the number that follows from the sample's sex.
Solving for the copy number of the tumor cells gives the rescaled log2 ratio, which is written to the output and used for calling.
A copy number below 0, which can result for a deeply deleted segment in a sample of low purity, is replaced by 0.

The ``--ploidy`` value is that of the organism's normal cells, and the log2
ratios are taken to be relative to it in the tumor cells as well: whole-genome
duplication of the tumor is not modeled. The exception is ``--purity-file``,
which reads a purity and a tumor ploidy that were estimated together, for example
by the :ref:`purity <purity>` command. The normal cells then still have the copy number
given by ``--ploidy``, but a log2 ratio of 0 corresponds to the tumor ploidy in
the tumor cells.

**Sex chromosomes.**
If the option ``-y`` / ``--male-reference`` / ``--haploid-x-reference`` was used when constructing the :ref:`reference`, specify the same option here, because it changes the log2 ratio that is expected of a neutral chromosome X.
The sample sex can be given with ``-x``/``--sample-sex``; otherwise it is inferred from the coverage of chromosomes X and Y relative to the autosomes (see :doc:`sex`).


.. _call_methods:

Calling methods
```````````````

After the above adjustments, the "threshold" and "clonal" methods calculate the
absolute integer copy number of each segment.

The "clonal" method converts the log2 values to absolute scale using the given
``--ploidy`` (or the tumor ploidy in the ``--purity-file``), then simply rounds
the absolute copy number values to the nearest integer (halves down). This method
is reasonable for germline samples, highly pure tumor samples (e.g. cell lines), or
when the tumor fraction is accurately known and specified with ``--purity``.

The "threshold" method applies fixed log2 ratio cutoff values for each
integer copy number state. This approach can be an alternative to specifying
and adjusting for the tumor cell fraction or purity directly. However, if
``--purity`` is specified, then the log2 values will still be rescaled before
applying the copy number thresholds.

The thresholds map to integer copy numbers in order, starting from zero:
log2 ratios up to the first threshold value are assigned a copy number 0, log2
ratios between the first and second threshold values get copy number 1, and so
on. The default thresholds are:

=====================================   ===========
If log2 value is up to                  Copy number
-------------------------------------   -----------
-1.1                                    0
-0.25                                   1
0.2                                     2
0.7                                     3
...                                     ...
=====================================   ===========

Above the last threshold, the log2 ratio is converted to absolute scale as for a
pure sample and rounded up, so in a diploid genome, a log2 ratio just above 0.7 is
called as 4 copies.

The default threshold values are for diploid genomes: they apply if ``--ploidy``
(or the tumor ploidy in the ``--purity-file``) is between 1.9 and 2.1. At any other
ploidy, if ``-t``/``--thresholds`` is not given, each segment is assigned the
nearest integer copy number, as by the "clonal" method. Without rescaling for
purity, a single-copy change in e.g. a tetraploid genome is then only called if it
is present in more than half of the cells. Thresholds given with ``-t`` are used as
they are at any ploidy, so they need to be calculated for the ploidy, as shown at
the end of this section.

The default threshold values are reasonably "safe" for a tumor sample with
purity of at least 30%.
They are calibrated for a diploid tumor at roughly 50% tumor-cell clonality --
two normal copies alongside two tumor copies -- in which a tumor copy number of
CN is expected at a log2 ratio of ``log2((2 + CN) / 4)``::

    >>> import numpy as np
    >>> print(np.log2((2 + np.arange(5)) / 4))
    [-1.         -0.4150375   0.          0.32192809  0.5849625 ]

Each default cutoff sits between 0.10 and 0.17 away from one of these
expectations, an allowance for random noise, but the inner and outer cutoffs are
displaced in opposite directions. The inner cutoffs of -0.25 and +0.2 are
displaced inward, toward the neutral value of 0.0, so that a single-copy loss or
gain is easier to reach; the outer cutoffs of -1.1 and +0.7 are displaced
outward, so that a homozygous deletion (0 copies) or high-level amplification
(4 or more copies) is harder to reach.

Equivalently, in terms of purity rather than clonality: the log2 ratio expected
for a diploid sample of purity ``p`` in copy number state CN is
``log2((1 - p) + p * CN / 2)``. Solving for ``p`` at each default cutoff gives
the purity at which that state just reaches the cutoff:

- A single-copy gain reaches +0.2 at 30% purity, and a single-copy loss reaches
  -0.25 at 32%, so the inner cutoffs are sensitive to a tumor fraction (or
  subclone cellularity) of about 30%.
- A homozygous deletion reaches -1.1 only at 53% purity, and a four-copy
  amplification reaches +0.7 only at 62%.

The outer cutoffs are thus not calibrated for a pure sample -- in a fully pure
tumor those two states would fall at negative infinity and +1.0, far beyond the
cutoffs -- but they do demand more evidence than the inner cutoffs, so an
extreme copy number is assigned only where the log2 ratio clearly supports it.

For a germline or otherwise homogeneous sample, tighter inner cutoffs, as in ``-t=-1.1,-0.4,0.3,0.7``, or ``-m clonal`` may yield more precise calls.
These inner cutoffs are close to the diploid midpoints derived at the end of this section.

**Chromosomes X and Y.**
The copy numbers above are for chromosomes that have the full ``--ploidy`` in the
reference, except chromosome X in a male sample, which is described below. On
chromosome Y, and on chromosome X with a haploid X reference (``-y``), the reference
has half as many copies. With the default thresholds, log2 ratios up to -0.25 are
called as 0 copies there, and those up to 0.7 as 1 copy. Above the last threshold,
the copy number is rounded to the nearest integer, not up: 2 copies are expected at
a log2 ratio of 1, and are called up to 1.32. This includes the two copies of X in a
female sample. A gain of chromosome X in a female sample with many normal cells can
therefore be missed with ``-y``; rescaling for ``--purity`` avoids this.

Chromosome X in a male sample is called in the same way with either reference type.
With a diploid X reference, 1 is added to its log2 ratios before the thresholds are
applied, also those given with ``-t``, because its single copy is expected at a log2
ratio of -1. With the default thresholds, original log2 ratios up to -1.25 are thus
called as 0 copies, those up to -0.3 as 1 copy, and those up to 0.32 as 2 copies.
The "log2" column does not change. PAR1 and PAR2 are called like autosomes instead
if ``--diploid-parx-genome`` is given.

**Calculating cutoffs.**
For homogeneous samples of known ploidy, you can calculate cutoffs
by log-transforming the integer copy number values of interest, plus .5 (for
rounding), divided by the ploidy. For a diploid genome::

    >>> import numpy as np
    >>> copy_nums = np.arange(5)
    >>> print(np.log2((copy_nums+.5) / 2))
    [-2.         -0.4150375   0.32192809  0.80735492  1.169925  ]

Or, in R::

    > log2( (0:4 + .5) / 2)
    [1] -2.0000000 -0.4150375  0.3219281  0.8073549  1.1699250

For normal and tumor cells of the same ploidy, the purity can be included in the cutoffs, which are then applied to log2 ratios that have not been rescaled.
Do not combine such cutoffs with ``--purity``, which would correct for the purity twice::

    > purity = 0.6
    > ploidy = 4
    > log2( (1 - purity) + purity * (0:6 + .5) / ploidy )
    [1] -1.0740006 -0.6780719 -0.3677318 -0.1124747  0.1043367  0.2927817  0.4594316


.. _call_alleles:

Allele frequencies and counts
`````````````````````````````

If a VCF file with SNV calls for the same sample, and optionally a matched normal, is given with the ``-v``/``--vcf`` option, the b-allele frequencies (BAFs) of the heterozygous, non-somatic SNVs within each segment are mirrored to the same side of 0.5.
Their median is written to the "baf" column, and the number of SNVs it is based on to the "nbaf" column.
If the log2 ratios are rescaled for purity, the BAF is also rescaled, to estimate its value in pure tumor cells (clamped to [0, 1]); it is missing where the tumor has zero copies.

Allele-specific integer copy numbers are inferred from the total copy number and the BAF, and written to the "cn1" and "cn2" columns.
A difference between the two indicates allelic imbalance, and a "cn2" of 0 with a "cn1" above 0 indicates loss of heterozygosity.

The VCF must contain heterozygous germline SNVs.
See :doc:`baf` for the calculation, VCF preparation requirements, naming the tumor and normal samples, and troubleshooting.


Filtering and merging segments
``````````````````````````````

The option ``--filter`` merges or drops segments, and ``--merge`` merges adjacent segments, according to their confidence intervals, copy numbers or log2 values.
The filters ``ci`` and ``sem`` also call segments as copy-neutral by their confidence intervals.
See :ref:`filter_merge` for each choice, the order in which they are applied, and how the columns of merged segments are recalculated.


Files from earlier versions
```````````````````````````

Versions of CNVkit before 0.9.15 differ from the description above, and running ``call`` again on the segmented .cns file, with the same options, corrects their output:

- In version 0.9.14, with ``--purity-file``, the ploidy in the file was also used for the normal cells, so the copy numbers of tumors with a ploidy other than 2 could be wrong.
- ``--center`` and ``--center-at``, and the re-centering in :ref:`batch`, shifted only the "log2" column, so the averages and intervals from :ref:`segmetrics` did not correspond to it, and ``--filter ci`` tested the intervals from before the shift.
- The default thresholds for diploid genomes were used at every ploidy, so a log2 ratio of 0 was called as 2 copies.
- With ``-y``, a neutral chromosome X in a female sample was called as 3 copies if its log2 ratio was slightly above 1.
- With a diploid X reference, the threshold method did not consider the sample sex, so a neutral chromosome X in a male sample was called as 0 copies if its log2 ratio was -1.1 or below.
- In version 0.9.14, the "nbaf" column also counted SNPs without a known allele frequency, and the counts of merged segments were averaged instead of added.
- ``--filter ci`` and ``--filter sem``, and the final step of :ref:`batch`, called a segment as a gain or loss by its log2 ratio even if its interval included the neutral value. The two filters also compared the intervals with 0 on chromosome X, merged segments without an interval, and could merge a homozygous deletion or a segment with copy-neutral loss of heterozygosity into a neutral neighbor.
- In version 0.9.14, ``--merge bic`` could merge a homozygous deletion into a neighbor with more copies.
- With ``--diploid-parx-genome``, the filters ``cn``, ``ci`` and ``sem`` could merge a pseudoautosomal region with the rest of chromosome X in a male sample, although their neutral copy numbers differ.

Three further differences are described where they apply: the rescaling of BAF for purity (:ref:`baf-rescaling`), VCF files without heterozygous variants (:ref:`baf-troubleshooting`), and ``--diploid-parx-genome`` (:doc:`sex`).


.. _bintest:

``bintest``
-----------

Call focal copy number changes at the level of single bins.

::

    cnvkit.py bintest Sample.cnr -s Sample.cns -o Sample.bintest.cns

Each bin in a .cnr file is tested individually for a difference from its surroundings.
The bin's log2 value is first expressed relative to the segment that contains it, or, without ``-s``, relative to the median of its chromosome.
This difference is tested against a normal distribution with a mean of 0 and a standard deviation calculated from the bin's weight, so the .cnr file must have a "weight" column.
The p-values are corrected for multiple hypothesis testing by the Benjamini-Hochberg method.
Bins whose weight, log2 value or segment mean is missing, or whose weight is above 1, are skipped with a warning and do not count as tests.

The output lists the bins whose corrected p-value is below ``--alpha``/``-a`` (default 0.005), in the .cnr format.
Its "log2" column holds the difference described above, not the input value.
The columns "probes", which is always 1, and "p_bintest", the corrected p-value, are added.

The :ref:`batch` command runs this step automatically, with its ``ci``-filtered segments as ``-s`` and on target bins only (the ``-t``/``--target`` option), writing ``Sample.bintest.cns``.

.. note::
    With ``-s``, only differences from the segment are reported.
    A bin inside an altered segment can therefore be listed with a log2 value of the opposite sign to the alteration, and bins that no segment covers are not tested.
