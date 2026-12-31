Chromosomal sex
===============

Why CNVkit cares about chromosomal sex
--------------------------------------

CNVkit's job is to produce correct copy-number calls — including on chromosomes
X and Y. The expected number of copies on chrX depends on the sample's sex: a
female has two copies, a male has one. Without that information, a normal
male's chrX would systematically look like a heterozygous loss, a normal
female's chrY would look like a homozygous deletion, and any BAF/LOH
calculation on chrX would use the wrong baseline.

So **sex inference in CNVkit is a means, not an end.** It exists so that
:ref:`call`, :ref:`diagram`, :ref:`export`, and :ref:`genemetrics` can apply
the right expected ploidy on the sex chromosomes. The :ref:`sex` command is
provided as a **diagnostic** — it exposes the same inference those commands
use internally, so you can verify it on each sample and override with
``-x``/``--sample-sex`` when it disagrees with what you know about the
sample.

The :ref:`reference` command, also as part of :ref:`batch`, logs the coverage ratios
behind each inference; see `How sex is inferred from coverage`_ below for how to read
them. The other commands log only the sex that they assume.

Reference sex-chromosome ploidy
-------------------------------

By default, copy number calls and log2 ratios will be relative to a diploid X
chromosome and haploid Y. This happens regardless of the control samples used in
the :ref:`reference` command; if any input samples are male (haploid X), their X
chromosome coverage depths are doubled in order to be equivalent to diploid X.

However, some users prefer calls relative to a haploid X chromosome -- this is
how array CGH data are usually presented, for example. In that context it's
often referred to as a "male reference". This convention can be enabled in
CNVkit by using the ``-y`` / ``--male-reference`` / ``--haploid-x-reference``
option.  Note that this does not require any of the control samples to be male;
female control samples' X coverage depth is automatically halved so that it
appears as haploid in the CNVkit pipeline. Chromosome Y is always treated as
haploid in either case.

When building a reference, CNVkit infers the sex of each control sample; see
`Control samples in a reference`_ below.

Sample sex in calling absolute copy number
------------------------------------------

If ``-y`` is used to construct a reference, then the same option should also be
used with the commands :ref:`call`, :ref:`export` (``bed`` and ``vcf``),
:ref:`genemetrics`, :ref:`diagram` and :ref:`heatmap` for
samples processed with that reference, and with :ref:`batch` when it reuses the
reference (``-r``). The option is not recorded in the reference file.

Versions of CNVkit before 0.9.14 did not pass ``-y`` from :ref:`batch` to its copy number calling step, so the ``Sample.call.cns`` file of a ``batch -y`` run could report a normal chromosome X as a gain in a female sample, and as 2 copies instead of 1 in a male sample.
Run :ref:`call` with ``-y`` on ``Sample.call.cns`` to correct such a file.

Note that the options ``-x``/``--sample-sex`` and ``-y`` / ``--male-reference``
/ ``--haploid-x-reference`` are different: If a female sample is run with a
haploid-X reference, segments on chromosome X with log2-ratio +1 will be treated
as copy-number-neutral, because that's the expected copy number, while an
X-chromosome segment with log2-ratio 0 will be treated as a hemizygous loss.

The interaction between sample sex and reference type is most easily read
off a small table. The "expected" log2 of a copy-neutral chrX segment is:

============================== ============== ==============
Reference                      Female sample  Male sample
============================== ============== ==============
Diploid X (default)             0              −1
Haploid X (``-y``)              +1             0
============================== ============== ==============

The :ref:`call` command takes both into account, so with either reference type, a
normal chromosome X is called as ``cn=2`` in a female sample and as ``cn=1`` in a
male sample. The cutoffs are listed under :ref:`call_methods`. If
the sample sex was not inferred correctly, specify it with ``-x``.

In exports, ``export vcf`` and ``export bed --show variant`` compare each segment with the copy number expected for the sample's sex.
The default of ``export bed``, ``--show ploidy``, compares it with ``--ploidy`` regardless of sex; see :ref:`export`.

Overriding the inferred sex with --sample-sex
---------------------------------------------

The auto-inference is robust on typical capture panels and WGS data, but
some samples fall outside its assumptions: small panels with very few chrX
bins; cancer samples with chrX or chrY copy-number aberrations that bias
the per-chromosome medians; samples where chrY coverage was masked or
stripped during sequencing.

For those cases, all sex-aware commands accept ``-x``/``--sample-sex``
with one of ``female``/``f``/``x`` or ``male``/``m``/``y`` (the deprecated
synonym ``-g``/``--gender`` is also recognized on individual subcommands,
but not on ``batch`` because ``-g`` there means ``--access``)::

    cnvkit.py call sample.cns -y -x female -o sample.call.cns
    cnvkit.py diagram -s sample.cns -x female
    cnvkit.py export bed sample.call.cns -x female -o sample.bed

    # The batch command applies the same option to copy number calling and the
    # diagram of the test samples, but not to the control samples of a reference
    cnvkit.py batch sample.bam -r reference.cnn -x female

When the supplied sex disagrees with what the coverage shows, the command logs a warning.
When the inference was indeterminate (e.g. yeast, or a tiny panel), it logs none.

In the :ref:`reference` command, ``-x`` sets the sex of all control samples at once, so samples of different sexes cannot be specified individually.
If some of them are inferred incorrectly, see the `FAQ`_ below.

How sex is inferred from coverage
---------------------------------

For each input sample, CNVkit computes the difference between the median
log2 ratio of chromosome X and the median of the autosomes (and the same
for chromosome Y) and asks, for each chromosome, how close that observed
difference sits to the male expected position versus the female expected
position. On chromosome X the two expected positions are determined by
``-y`` / ``--haploid-x-reference``: a male reference puts male at log2=0
and female at log2=+1, while the default (diploid X) reference puts male
at log2=-1 and female at log2=0. On chromosome Y the female expected
position is the "no reads" sentinel (``NULL_LOG2_COVERAGE = -20``) and the
male expected position is autosome-median, which makes the chrY check act
as a wide-margin presence/absence detector.

The two per-chromosome "maleness" ratios are combined with an AND-gate: a
sample is called male only when *both* chrX and chrY independently look
more male than female. Otherwise it is called female, the safe default. A sample
whose chrY bins are present but empty, as in a BAM file from which the chrY reads
were removed after alignment, is therefore called female regardless of what chrX
shows. The :ref:`reference` command logs both ratios for each sample, e.g.::

    Relative log2 coverage of chrX=-0.95, chrY=-19
    (maleness chrX=19, chrY=0.0526) --> assuming female

Reading this line: ``chrX=-0.95`` is the median log2 on chrX minus the
autosome median (here, chrX sits nearly one log2 below autosomes —
consistent with haploid/male against a diploid-X reference, whose male
expected position is −1). ``chrY=-19`` is the same for chrY: with no
reads on chrY the log2 floors near the ``NULL_LOG2_COVERAGE = -20``
sentinel. ``chrX=19`` is the chrX maleness ratio (residual to the female
expectation 0 divided by residual to the male expectation −1) and
``chrY=0.0526`` is the chrY maleness ratio (residual to female −20
divided by residual to male 0). The chrX axis votes male (19 > 1), the
chrY axis votes female (0.0526 < 1), and the AND-gate gives
``female``. A sample like this one may be male, with its chrY reads lost in capture
or sequencing. If you know that it is, pass ``--sample-sex male``.

The boundary of 1.0 is the midpoint between the two expected positions in log2
scale.

A chrY bin of a sample with a read depth of 0 is evaluated at the sentinel
unless its log2 value already lies near it, below -15. The log2 value alone
does not always mark such a bin as empty: centering a sample of very low depth
raises the sentinel toward the boundary, and :ref:`import-rna` records a gene
without reads at a floor of -5. A chrY with no reads at all could then lie on
the male side of the boundary, so the depth decides. A pooled reference is not
treated this way, because its depth column
summarizes samples of both sexes. Versions of CNVkit before 0.9.15 used the
log2 value in every case, and so could infer a female sample to be male.

The same rule keeps the chrY check a test of presence for coverage computed
with ``--zero-coverage-floor half-read`` (see :ref:`zero_coverage_floor`),
where an empty bin has a finite log2 value: bin-level files (.cnn and .cnr)
give the same chrY vote at either floor. A segmented .cns file does not. The
depth of a segment is 0 only if none of its bins holds a read, or if it spans
no weighted bin; otherwise the mean of a mostly empty chrY segment lies near
the finite floor instead of near -20, and the chrY axis may vote male for a
female sample, leaving the call to chrX alone. Where the sex of such a sample
is known, specify it with ``--sample-sex``.

When no chromosome-Y data is present at all -- for example, a female
reference profile that excluded chrY from the panel, or a target list with
no chrY bins -- the AND-gate naturally collapses to a chrX-only check
(``is_male = chrx_male_lr > 1.0``). The same 1.0 midpoint boundary still
applies, and the strict inequality means a sample sitting exactly at the
chrX midpoint ties to female (the safe default).

Control samples in a reference
``````````````````````````````

The :ref:`reference` command infers the sex of each control sample separately from
its target and antitarget coverage. These can disagree: antitarget bins on
chromosome Y are often too sparse to distinguish a male's Y from a female's
absent Y, which can make a genuinely male sample look female in the antitargets.
When the two sources conflict, CNVkit uses the source with the more decisive
chromosome X coverage, or the targets in case of a tie. The status log reports the
conflict and the chosen source, e.g. ``...looks like male in targets but female in
antitargets; preferring targets``. Versions of CNVkit before 0.9.14 always used the
antitargets, so a reference built by such a version may treat some male control
samples as female.

VCF heterozygous-SNP confirmer
``````````````````````````````

When a VCF is supplied to :ref:`call`, CNVkit additionally runs an
independent confirmer of chrX ploidy. A diploid X chromosome has
heterozygous SNPs at roughly the same population rate as autosomes
(~30% of polymorphic sites in panel-typical populations); a haploid X
has essentially zero heterozygous calls, modulo sequencing-error noise.
Observing many het SNPs on chrX is therefore strong evidence that chrX
is diploid -- evidence that the presence of a chromosome Y *cannot
fake* (a chrY+haploid-chrX male has no chrX het sites; a Klinefelter
XXY does).

CNVkit runs a one-sided binomial test of the observed chrX het count
against a permissive haploid-X null (5% error-rate ceiling) at
α = 0.001. If the haploid-X null is rejected and coverage had
inferred male, ``call`` treats the sample as female in that run, so chrX is expected to
be diploid when copy numbers are assigned. The other commands infer the sex from
the coverage alone; give them ``--sample-sex female``. The override is logged
at WARNING level with the het/total counts and the p-value, and is
suppressed when the user supplies ``--sample-sex`` explicitly. The
test requires at least 10 chrX SNPs in the VCF; smaller panels skip
the test silently (non-evidence in either direction).

This is a one-way upgrade toward female (the safe direction in the
"no positive male evidence" sense of the AND-gate above); a no-het
VCF never flips a coverage-female call to male, because absent het
SNPs are consistent with either true haploid X or simply not enough
data.

PAR handling
------------

Some reference genomes (files) have hard-masked (i.e. replaced with Ns) the
pseudoautosomal regions on chromosome Y. This means that male samples have
doubled coverage on chromosome X within PAR1/2 (since chromosome Y cannot be
covered at all). This will bias the reference creation as well as the copy
number calling. For example, in a mixed run with male & female samples, the
male samples are biased towards a copy number gain in PAR1/2 since they do have
similar coverage compared to the female samples. Conversely, the female samples
seem to exhibit a copy number loss there (they should have doubled coverage but
haven't).

In order to avoid this, the option ``--diploid-parx-genome <genome-build>`` can
be used for all affected commands. This will cause cnvkit to treat the PAR1/2
on chromosome X as effectively autosomal (i.e. the expected copy number is the
same for females and males, the sex prediction expects the same coverage on X
in PAR1/2 for both sexes, etc.), and to expect no copies of PAR1/2 on chrY.

The option should be given to every command that accepts it, starting with
:ref:`reference`. If the reference was built without it, the log2 ratios in
PAR1/2 depend on the sexes of the samples in the reference and on
``--male-reference``, and the later commands do not correct them. A bin or
segment that extends beyond PAR1/2 is treated like the rest of chromosome X.

The supported builds are ``grch37`` and ``grch38``; the UCSC names ``hg19`` and
``hg38`` are accepted as aliases, since their chromosome X and Y coordinates
are identical to GRCh37 and GRCh38, and names are not case-sensitive. The
chromosome naming style (``chrX`` or ``X``) does not matter. The build should
be the one the bin coordinates come from: CNVkit cannot detect a mismatch, and
the PAR coordinates differ between the two builds. PAR1 differs only near its
boundaries, but the two builds' PAR2 regions do not overlap at all, so with the
wrong build the real PAR2 is not treated as autosomal and a stretch of
X-specific sequence is.

When ``--male-reference`` (see above) is also used, the reference copy number
for PAR1/2 on X is still 2 (same as for the autosomes).

Versions of CNVkit before 0.9.15 did not apply the option to the copy numbers
assigned by :ref:`batch`, by :ref:`call` without ``--purity`` or with
``-m threshold``, or by ``export bed`` to segments without a "cn" column. Those
versions also adjusted PAR1/2 like the rest of chromosome X in :ref:`genemetrics`,
:ref:`diagram`, :ref:`heatmap` and the diagram drawn by ``batch``.

See also:

- https://en.wikipedia.org/wiki/Pseudoautosomal_region
- https://gatk.broadinstitute.org/hc/en-us/articles/360041155232-Reference-Genome-Components

Plots and sex chromosomes
-------------------------

:ref:`diagram` adjusts the sex chromosomes for sample and reference sex so
that gains and losses on chromosomes X and Y are highlighted and labeled
appropriately.

:ref:`heatmap` adjusts them in the same way. On either command the adjustment
can be disabled with ``--no-shift-xy``.

:ref:`scatter` does not adjust the sex chromosomes for sample or reference sex.

Non-human and Roman-numeral genomes
-----------------------------------

CNVkit recognizes chromosomes named with arabic numerals (``1`` / ``chr1``)
and Roman numerals (``chrI`` / ``XVI``). This means yeast (*S. cerevisiae*)
and other organisms that use Roman-numeral chromosome names are supported
out of the box.

For genomes where no recognizable autosome naming convention is detected
(e.g. an in-progress assembly with scaffold-style names), the
``autosomes()`` selection falls back permissively to returning the entire
dataset and logs a warning. This is intentional: it is better to plot
everything (and trust the user) than to silently discard data.

Sex-chromosome handling is activated when the data contain a chromosome named ``X``
or ``chrX``, unless the chromosome names are recognized as Roman numerals. In yeast —
where ``chrX`` is the 10th chromosome by Roman numeral rather than a sex chromosome —
sex-chromosome inference is automatically disabled. The same applies to
ZW-sex species (birds, reptiles, butterflies) whose chrZ/chrW are not
recognized, and to any custom assembly without a chromosome named ``X``. In all
these cases:

* ``cnvkit.py sex`` reports the sample as ``Unknown`` with ``NA`` for
  both log-ratios, rather than silently presenting the safe female
  default as a positive call.
* Commands that consume the inference internally (e.g. :ref:`call`,
  :ref:`diagram`) fall back to the safe female default, without a warning.

FAQ
---

Why does chromosome X/Y show a gain/loss?
`````````````````````````````````````````

The copy number status of sex chromosomes may be surprising if you are unsure
about the sex of the samples and reference used:

- Female samples normalized to a male reference will show a doubling of
  chromosome X (log2 value about +1.0) and complete loss of chromosome Y (log2
  value below -3.0, usually far below).
- Male samples normalized to a female reference will show a single-copy loss of
  chromosome X (log2 value about -1.0). The chromosome Y value should be near
  0.0, but the log2 values may be noisier and less reliable than on autosomes.

In the output of the :ref:`diagram`, :ref:`call`, and :ref:`export` commands,
the X-chromosome copy number may be wrong if the X-ploidy of the
reference (``-y``) or sample (``-x``) was not specified correctly. If
sample sex was not specified on the command line, check the command's logged
status messages to see if the sample's sex was guessed incorrectly.

If the sexes were specified or inferred correctly, the CNV might be real.

CNVkit is not detecting my sample's sex correctly. What can I do?
`````````````````````````````````````````````````````````````````

In lower-quality samples, particularly tumor samples analyzed without a robust
reference (see :doc:`tumor`), there may be many bins with no coverage which bias
the segment means; the :ref:`segment` command warns when this is the case. For
a bulk tumor sample, try repeating the :ref:`segment` command with the
``--drop-low-coverage`` option if you did not do so originally. Otherwise,
recompute coverage with larger bins (see :ref:`autobin`), since that option
also removes genuine homozygous deletions.

If a small number of samples in your reference pool look like they were
inferred incorrectly (e.g. three males among forty samples are reported as
female because their chrY coverage is too sparse; see
`Control samples in a reference`_ above), the options are:

1. **Build separate reference pools** for male and female samples and
   run each test sample against the matching pool, e.g.
   ``cnvkit.py reference ... --sample-sex male -y`` for a male-only pool.
   This is the cleanest answer when you have enough of each sex.
2. **Drop the borderline samples** from the reference. Three controls
   out of forty are unlikely to change the pooled values materially.

If instead the sex of a test sample is inferred incorrectly, specify it with
``-x``/``--sample-sex`` in ``batch`` or in the commands that process the sample. This
does not change the reference.

See also: https://www.biostars.org/p/210080/
