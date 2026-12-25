Allele frequencies and copy number
==================================

What is BAF?
------------

In this context, the "B" allele is the non-reference allele observed in a germline
heterozygous SNP, i.e. in the normal/control sample. Since the tumor cells' DNA
originally derived from normal cells' DNA, most of these SNPs will also be
present in the tumor sample. But due to allele-specific copy number alterations,
loss of heterozygosity or allelic imbalance, the allelic frequency of these SNPs
may be different in the tumor, and that's evidence that one (or both) of the
germline copies was gained or lost during tumor evolution.

The shift in b-allele frequency is calculated relative to the expected
heterozygous frequency 0.5, and minor allele frequencies are "mirrored" above
and below 0.5 so that it does not matter which allele is considered the
reference -- the relative shift from 0.5 will be the same either way. (Multiple
alternate alleles are not considered here.)


How does it work?
-----------------

Estimation from SNP b-allele frequencies works by comparing the shift in
allele frequency of heterozygous, germline SNPs in the tumor sample from the
expected ~50% -- e.g. a 3-copy segment in a diploid genome would have log2
ratio of +0.58 and heterozygous SNPs would have an average BAF of 67% or 33% if
the tumor sample is fully clonal, and closer to log2 0.0 and BAF 0.5 if there
is normal-cell contamination and/or :doc:`tumor heterogeneity <heterogeneity>`.

Use SNP b-allele frequencies from a VCF in these commands:

- :ref:`segment`
- :ref:`call`
- :ref:`purity <purity>`
- :ref:`scatter`
- :ref:`export` ``nexus-ogt`` and ``theta``


.. _baf-vcf-prep:

Preparing a VCF
---------------

CNVkit's BAF analysis requires a VCF that contains heterozygous **germline**
SNVs in the analyzed sample. Somatic-only variant calls cannot be used --
their allele frequencies do not encode the allelic-imbalance signal that BAF
analysis depends on. The clearest setup is:

- A joint tumor/normal VCF produced by an SNV caller such as FreeBayes,
  VarDict, or MuTect, with both samples present.
- Germline SNVs are kept in the file (do not strip them out). For MuTect,
  this typically means keeping the ``REJECT`` records.
- Somatic variants are flagged with the ``SOMATIC`` tag in the INFO column.
  CNVkit excludes these from the b-allele frequencies.
- Structural variants are ignored. A symbolic allele such as ``<DEL>`` covers
  the whole span its ``END`` or ``SVLEN`` declares, and its genotype records
  whether the rearrangement is present rather than an allelic balance at each
  position within it, so it is not a b-allele frequency. Alleles that share a
  record with such a variant are ignored too, because a VCF record's ``END``
  describes its longest alternate allele and no narrower position can be
  recovered for the others. Both are reported in the log when they occur.
  Ordinary insertions and deletions written as sequences are kept.

If you do not have a matched normal sample, you can use 1000 Genomes common
SNP sites to extract likely germline SNVs from a tumor-only VCF and use just
those sites. Note that without a paired normal, sample-level somatic filtering
is weaker (see below).

If you are calling somatic variants, configure the caller to also emit germline
genotypes -- a somatic-only VCF gives CNVkit no heterozygous SNPs to use:

- **GATK Mutect2:** re-run with ``--genotype-germline-sites true
  --genotype-pon-sites true`` to keep the germline SNP sites in the same VCF.
- **Strelka:** run its *germline* workflow, not the somatic one. Strelka's
  somatic VCF contains only somatic variants and omits the ``GT`` field, so it
  has no usable germline SNPs.

If the caller cannot be re-run, genotype the known SNP sites directly from the
BAM files instead; see :ref:`baf-snpfilter` below.

An `example VCF
<https://github.com/etal/cnvkit/blob/master/test/formats/na12878_na12882_mix.vcf?raw=true>`_
constructed from the 1000 Genomes samples NA12878 and NA12882 is included in
CNVkit's test suite.

See also: :ref:`vcfformat`.

.. _baf-snpfilter:

Genotyping known SNP sites with ``snpfilter.py``
````````````````````````````````````````````````

The script ``snpfilter.py``, installed with CNVkit, builds a VCF that CNVkit
can use for BAF analysis from the sample's BAM file and a list of known SNP
sites. It piles up the reads at each site and calls genotypes there with
bcftools -- the copy bundled with pysam, so no separate installation is
needed -- and records each sample's genotype (``GT``) and allele depths
(``AD``, ``DP``)::

    snpfilter.py Sample.bam common_snps.vcf.gz -f hg38.fa -n Normal.bam -o Sample.snps.vcf
    cnvkit.py call Sample.cns -v Sample.snps.vcf -o Sample.call.cns

- **Sites.** Any VCF of known SNP positions will do: common SNPs from dbSNP or
  the 1000 Genomes Project, or a normal sample's germline calls. Only the
  positions are read, so a sites-only VCF without sample columns is fine.
- **Reference.** ``-f`` is required, and must be the FASTA the reads were
  aligned to. If it has no index (``.fai``), one is created beside it.
- **Chromosome names** must match between the BAM, the FASTA, and the sites
  VCF (e.g. ``chr1`` versus ``1``). Sites on chromosomes absent from the BAM
  or the FASTA are skipped and counted in the log; if no site remains, the
  script stops with an error and writes no VCF.
- **Sample names** in the output are the BAM filenames without directory or
  extension, as in CNVkit's own output files. Given a matched normal BAM
  (``-n``), the script genotypes both BAMs together and declares the pair in
  the output's PEDIGREE header, so :ref:`call`, :ref:`scatter` and
  :ref:`segment` read it as a tumor-normal VCF without ``--sample-id`` and
  ``--normal-id``.
- **Without a matched normal**, the tumor's own genotype decides which sites
  are heterozygous. A site where the tumor has lost one allele entirely is
  called homozygous and excluded. At high read depth, a site with strong but
  incomplete allelic imbalance -- the signal BAF analysis looks for -- can be
  called homozygous too (for example, an alternate-allele fraction of 0.8 at
  300 reads), because bcftools' diploid genotype model finds a 50% allele
  fraction implausible there. To classify sites by allele frequency instead,
  pass ``--zygosity-freq`` (``-z``) with the lowest minor-allele fraction to
  keep: ``-z 0.1`` treats sites with an alternate-allele fraction from 0.1 up
  to 0.9 as heterozygous. A site without allele counts keeps its genotype. With
  a matched normal, the normal's genotype selects the heterozygous sites, so
  neither problem arises.


Sample identification in VCFs
-----------------------------

When the VCF contains multiple samples, CNVkit needs to know which is the
tumor and which is the normal. There are two ways:

- **PEDIGREE header tag.** Add a PEDIGREE tag to the VCF header declaring the
  tumor sample(s) as ``Derived`` and the normal as ``Original``. CNVkit will
  detect this automatically. In the absence of this tag, it uses the sample names
  that MuTect and Mutect2 record in their own header lines.
- **Command-line options.** Pass ``-i``/``--sample-id`` to identify the tumor
  sample and ``-n``/``--normal-id`` to identify the matched normal. These
  options are accepted by all of the commands listed above.

The command-line options take precedence. A PEDIGREE tag records how the file
was made, which is not always how it is being analyzed, so naming a sample
overrides the header rather than being overridden by it -- you do not have to
rewrite a VCF to analyze a pairing its writer did not anticipate. Displacing a
declared pairing is reported in the log.

The four combinations resolve as follows, with whichever half of the pair you
leave out filled in from the PEDIGREE tag when the VCF has one and from the
order of the samples in the file otherwise:

- ``--sample-id`` and ``--normal-id``: the named pair is used as given.
- ``--sample-id`` alone: if the header declares that sample as a tumor, the
  normal declared with it is used; otherwise the sample is analyzed unpaired.
- ``--normal-id`` alone: the tumor declared against that normal is used; if the
  header declares none, the first other sample in the file is taken as the
  tumor.
- Neither: the declared pair is used; with nothing declared, the first sample
  in the file is analyzed unpaired.

Naming the same sample as both the tumor and its own matched normal is an
error rather than a request to analyze it unpaired; omit ``--normal-id`` for
that.

What the pairing changes is whose genotype the analysis reads. With a matched
normal, a locus that is variant in the tumor but homozygous reference in the
normal is dropped as somatic, the heterozygous sites are then selected by the
*normal's* genotype rather than the tumor's, and ``--min-variant-depth``
applies to the normal's read depth. Analyzed unpaired, the sample's own
genotype is all there is: a variant that appears heterozygous only because it
is somatic and subclonal is indistinguishable from a germline SNP. Only the
``SOMATIC`` INFO flag remains to exclude it, so a tumor-with-somatic-only VCF
will look superficially heterozygous to CNVkit. This is a common cause of
incorrect BAF output (see :ref:`baf-troubleshooting`), and it is why a
tumor-only VCF should be restricted to common SNP sites (:ref:`baf-vcf-prep`).


.. _baf-rescaling:

BAF rescaling for purity
------------------------

When ``cnvkit.py call --purity P`` is run with a VCF, the per-segment observed
BAF is rescaled to estimate the BAF of pure tumor cells. The model assumes
the observed BAF is a mixture of tumor and normal contributions, each in
proportion to the DNA it adds to the segment. Tumor cells with :math:`n` copies
of a segment, at tumor purity :math:`p`, contribute the share

.. math::

    s = \frac{p \cdot n}{p \cdot n + (1 - p) \cdot N}

of the segment's DNA, where :math:`N` is the copy number of the normal cells: the
value of ``--ploidy``, 2 by default, or on chromosome X or Y the number of copies
expected for the sample's sex. The observed BAF is then

.. math::

    \text{obs\_baf} = s \cdot \text{tumor\_baf} + (1 - s) \cdot \text{normal\_baf}

where the normal contribution is at the heterozygous baseline
:math:`\text{normal\_baf} = 0.5`. Solving for the tumor BAF:

.. math::

    \text{tumor\_baf} = \frac{\text{obs\_baf} - 0.5 \cdot (1 - s)}{s}

Here :math:`n` is the tumor copy number calculated from the segment's log2 ratio
and the given purity and ploidy (with ``--purity-file``, the tumor ploidy in that
file), before rounding (see :ref:`call`). In a segment with the same copy number
in tumor and normal cells, :math:`s` equals the purity.

For example, at 50% purity in a diploid organism, a segment that has lost one
copy in the tumor has :math:`s = 1/3`, and its observed BAF is 0.667 (or 0.333,
for the other allele). The tumor BAF is then 1.0, as expected where only one
allele remains.

Equivalently, the tumor's deviation from 0.5 is the observed deviation
amplified by :math:`1/s`: when purity or copy number is low, small mis-modeled
deviations in the observed BAF are amplified into large deviations in the
rescaled output. Where the tumor copy number rounds to 0, the reads come from the
normal cells, and the BAF is written as a missing value.

Versions of CNVkit before 0.9.15 used the purity as :math:`s` in every segment,
which is correct only for copy-neutral segments. In other segments, the
``baf``, ``cn1`` and ``cn2`` values from those versions can be wrong, for example
showing loss of heterozygosity where both alleles remain.

When the input matches the model assumptions, the rescaled tumor BAF lies in
[0, 1]. If the rescaled value falls outside that interval, the values are
clamped to [0, 1] and a warning is logged. See :ref:`baf-troubleshooting`.


Allele-specific copy number and LOH
-----------------------------------

The :ref:`call` command pairs the rescaled BAF with the integer total copy
number to split each segment into its two allelic copy numbers, output as
columns ``cn1`` (major) and ``cn2`` (minor) in the ``.cns`` file. The
calculation follows `PSCBS <https://doi.org/10.1093/bioinformatics/btr329>`_:
the total copy number (with ``-m clonal``, its value before rounding) is multiplied
by the upper-half BAF and rounded to the nearest integer, with the constraint
:math:`\text{cn1} \geq \text{cn2}` and :math:`\text{cn1} + \text{cn2} = \text{cn}`.

Allelic imbalance, including copy-number-neutral loss of heterozygosity
(LOH), is apparent when ``cn1`` and ``cn2`` differ. Specifically:

- ``cn1 == cn2``: balanced segment (e.g. ``1/1`` for diploid neutral, ``3/3``
  for a balanced 6-copy gain).
- ``cn1 != cn2``: allelic imbalance (e.g. ``2/1`` for a single-copy gain).
- ``cn2 == 0`` with ``cn > 0``: complete loss of heterozygosity for that
  segment (e.g. ``2/0`` for copy-number-neutral LOH, ``1/0`` for hemizygous
  loss).

The ``nbaf`` column is the number of heterozygous SNPs that the segment's BAF is
based on. If the segment had no overlapping heterozygous SNPs with a known allele
frequency, ``nbaf`` is 0 and the ``baf``, ``cn1``, and ``cn2`` columns are written
as missing values (NaN), except that a segment with zero copies has zero copies of
each allele. With a ``--purity`` below 1, ``baf`` is also missing where the tumor
has zero copies, whether or not there are SNPs.


.. _baf-troubleshooting:

Troubleshooting
---------------

The two most common BAF problems are summarized below.

Tumor BAF outside [0, 1] after purity rescaling
```````````````````````````````````````````````

Symptom: ``cnvkit.py call --purity`` logs a warning like::

    WARNING: 17 segment(s) had tumor BAF outside [0, 1] after purity
    rescaling (purity=0.37); values clamped. The purity estimate may be
    too low, or the input VCF may contain somatic variants.

This means observed BAFs were too far from 0.5 for the rescaling model
(see :ref:`baf-rescaling`). Likely causes:

- **The VCF contains somatic-only variants** (most common). Re-run with a
  VCF that includes germline heterozygous SNPs. See :ref:`baf-vcf-prep`.
- **Sample IDs not specified.** With ``-i``/``-n`` missing in a paired
  tumor/normal VCF that declares no pairing of its own, CNVkit cannot apply
  genotype-based somatic filtering. Set ``--sample-id`` and ``--normal-id``
  (or add a PEDIGREE header).
- **Purity estimate is too low.** If the purity passed to ``--purity`` is
  below the actual tumor cell fraction, observed deviations from 0.5 get
  amplified beyond the [0, 1] range during rescaling.
- **The tumor has undergone whole-genome duplication.** Without a tumor ploidy
  from ``--purity-file``, its copy numbers are underestimated, and so is its share
  of the DNA.

Out-of-range values are clamped to [0, 1] on output, but the underlying
input issue should be investigated.

Versions of CNVkit before 0.9.14 wrote these values without clamping them, so a ``.cns`` file from such a version can hold ``baf`` values below 0 or above 1.
Run :ref:`call` again on the segmented ``.cns`` file, with the same VCF and purity, to correct it.

"No heterozygous variants" or "Median allele frequency far from 0.5"
````````````````````````````````````````````````````````````````````

Symptom: a log message at load time, e.g.::

    WARNING: No heterozygous variants remain after filtering.

or::

    WARNING: Median allele frequency 0.93 is far from the 0.5 expected for
    heterozygous germline SNPs.

Both indicate the loaded variants don't look like germline heterozygous
SNPs. Re-check the VCF preparation (see :ref:`baf-vcf-prep`) and sample
identification.

When no variant is heterozygous, the VCF says nothing about allelic balance.
:ref:`call` then writes ``baf``, ``cn1`` and ``cn2`` as missing values for every
segment (except that a segment with zero copies has zero copies of each allele),
and :ref:`segment` and :ref:`purity <purity>` use the log2 ratios alone. Versions of
CNVkit before 0.9.15 used the allele frequencies of the homozygous variants instead,
which are near 0 or 1, and so reported loss of heterozygosity in most segments
containing SNPs.

Three kinds of VCF can be affected although the sample has informative SNPs:

- **The caller reports haploid or homozygous genotypes** at sites where both
  alleles have reads. Pass ``--zygosity-freq`` (``-z``) to classify the sites by
  allele frequency instead.
- **The sample has lost heterozygosity throughout the sites in the VCF**, as in a
  near-haploid cell line, and there is no matched normal. Germline heterozygous
  SNPs are then called homozygous in the tumor and cannot be told apart from
  SNPs that are homozygous in the germline. A matched normal is needed to
  identify them.
- **The matched normal has no genotypes other than 0/0, and no allele counts.**
  CNVkit then cannot tell germline SNPs from somatic variants, and logs a
  warning. (Mutect2 also writes 0/0 for the normal sample at every site, but with
  allele counts in ``AD``; CNVkit infers the genotypes from those, as with
  ``-z``.)

``baf`` is missing in (nearly) every segment
````````````````````````````````````````````

Symptom: the ``.cns`` output has no ``baf`` value in most or all
segments, although the VCF contains heterozygous SNPs (the log
reports that many heterozygous records were kept).

Cause: CNVkit derives each SNP's allele frequency from per-sample
allele-*count* FORMAT fields, not from the genotype alone. It reads, in order
of preference, ``AD`` (GATK, VarScan2), ``CLCAD2`` (Qiagen CLC), ``AO`` with
``DP`` (FreeBayes), Strelka's per-base tier counts (``AU``/``CU``/``GU``/``TU``),
or -- for an unpaired VCF with no per-sample genotypes -- the INFO ``AF``
field. If a record has a genotype (``GT``) but *none* of these count fields,
its allele frequency is unknown.

Such sites are excluded from the per-segment BAF. If all heterozygous SNPs in a
segment lack counts, that segment's ``baf`` is written as missing (NaN). When
no heterozygous SNP in the file has a known allele frequency, a warning at load
time says so (``None of the N heterozygous variants has a known allele
frequency``), and every segment's ``baf`` is missing. The ``haar`` and ``hmm``
segmentation methods, which use the read counts, also ignore these sites.

The remedy is to call variants with a tool that emits allele depths, or re-run the
caller so that one of the fields above is present; a ``GT``-only VCF does
not carry enough information for BAF.

Versions of CNVkit before 0.9.14 read an unknown allele frequency as 0, so these
segments have a ``baf`` of 0 in their output. Run :ref:`call` again on the segmented
``.cns`` file, with the same VCF, to correct it.
