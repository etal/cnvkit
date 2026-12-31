Bias corrections
================

The sequencing coverage depth obtained at different genomic regions is variable,
particularly for targeted capture. Much of this variability is due to known
biochemical effects related to library prep, target capture and sequencing.
Normalizing the read depth in each on- and off-target bin to the expected read
depth derived from a reference of normal samples removes much of
the bias attributable to GC content and target density. However, these biases
also vary between samples, and must still be corrected even when a normal
reference is available.

To correct each of these known effects, CNVkit calculates the relationship
between observed bin-level read depths and the values of some known biasing
factor, such as GC content. This relationship is fitted using a smoothing
method -- a rolling median by default -- and then subtracted from the original
read depths in a sample to yield corrected estimates.

In the case of many similarly sized target regions, there is the potential for
the bias value to be identical for many targets, including some spatially near
each other.
To ensure that the calculated biases are independent of genomic position, the
probes are randomly shuffled before being sorted by bias value.

The GC content and repeat-masked fraction of each bin are calculated during
generation of the :ref:`reference` from the user-supplied genome. The bias
corrections are then performed in the :ref:`reference` and :ref:`fix` commands.
On-target bins are corrected for GC content and then for targeting density;
off-target bins are corrected for GC content and then for sequence repeats. The
:ref:`batch` command corrects for targeting density only in hybrid capture, not with
``-m amplicon`` or ``-m wgs``.


Smoother choice
---------------

By default, CNVkit fits the bias-vs-trait relationship with a rolling median,
which is robust to outlier bins but plateaus at the extremes of the sort axis:
the boundary values collapse toward the inner-window median rather than
following the trend. The bins with the most extreme GC content (or other
biasing trait) are therefore the bins whose correction is least informed by
the surrounding data.

As an alternative, the ``--bias-smoother loess`` option of the :ref:`fix`,
:ref:`reference`, and :ref:`batch` commands fits the relationship with a
locally weighted regression (LOWESS). LOWESS retains the slope of the
underlying trend at the boundaries rather than plateauing, which can improve
correction at extreme-GC or low-complexity regions where the rolling median's
flat-edge artifact under-corrects systematic bias.

Whether LOWESS produces better calls on a given dataset depends on the capture kit,
library prep, and the
extent of vendor-side GC-bias mitigation already applied upstream; users are
encouraged to compare the two options on representative samples from their
own data.


Smoothing window
----------------

The smoother estimates the bias of each bin from a window of bins with similar values of the biasing trait.
The width of the window is a fraction of the number of bins being corrected.
The :ref:`reference` command, for each normal sample that goes into a pooled reference, and the :ref:`fix` command, for the test sample, choose that fraction by the same rule: :math:`\max(0.01, 1/\sqrt{n})`, where :math:`n` is the number of target or antitarget bins.
The window is therefore 0.1 for 100 bins and narrows to 0.01 for 10,000 bins or more, where it holds at least 100 bins.
When there are fewer than 100 bins, the window is wider than 0.1.
The two sets of bins are counted separately, and ``fix`` counts only the bins that pass its filters, so the two commands can differ slightly in the fraction they use for the same panel.

Whatever the fraction, the window holds at least 7 bins for the rolling median and 10 bins for LOWESS, or all of the bins if there are fewer.
With the default rule, the minimum widens the window in sets of 16 bins or fewer for the rolling median, and of fewer than 100 bins for LOWESS.
No trend is fitted to fewer than 4 bins with the rolling median, or fewer than 7 bins with LOWESS; the median of the set is then subtracted from each bin, which centers the bins without correcting a trend.
At and near bins with extremely low log2 ratios, such as homozygous deletions, LOWESS can be left without usable neighbors; the rolling median then estimates the bias there.

A narrow window follows the bias trend more closely where it bends, in particular at the extremes of GC content, where a wide window flattens the fitted trend and under-corrects.
A wide window averages over more bins, so the fitted trend carries less of the sample's own noise into the corrected values.
The error that a narrow window adds is small beside the spread of the bins themselves, whereas the error that a wide window leaves is systematic: it recurs in the same bins of every sample.
On the hybrid-capture test panels distributed with CNVkit, which have 6,000 to 7,000 target bins, a window of 0.1 in both commands left the 2% of target bins with the highest GC content 0.2 to 0.3 log2 units away from the other bins, against 0.03 to 0.06 with the default rule.

The option ``--smoothing-window-fraction`` of ``reference``, ``fix`` and :ref:`batch` sets the fraction directly, for both the target and antitarget bins.
Use the same value to build a reference and to correct the samples that are compared with it; ``batch`` does so when it builds the reference itself.
A reference and a sample that were corrected with different windows do not cancel what each correction leaves behind, which raises the bin-level spread of the copy ratios.

The rule has changed between versions.
Through CNVkit 0.9.9, both commands used a window of 0.1.
In versions 0.9.10 to 0.9.14, ``fix`` used the rule above while ``reference`` still used 0.1.
A reference built with version 0.9.14 or earlier was therefore corrected with a window of 0.1, and should be rebuilt before it is used with a later version.
Where that is not possible, ``fix --smoothing-window-fraction 0.1`` matches the window of the existing reference.

In version 0.9.14, the first with ``--bias-smoother loess``, LOWESS had no minimum window, and its fitted trend could equal the data, so that the correction removed the sample's own signal.
By default this affected every bin in a set of 15 bins or fewer in ``fix``, or of fewer than 40 bins in ``reference``.
In sets of up to a few hundred bins, it could also set a bin with a very low log2 ratio, such as a homozygous deletion, to zero.
Results obtained with this option on small panels should be recalculated, including the reference.
In version 0.9.14 and earlier, the rolling median likewise removed the signal from a set of exactly 2 bins, such as 2 antitarget bins.


GC content
----------

Genomic regions with extreme GC content, the fraction of sequence composed of
guanine or cytosine bases, are less amenable to hybridization, amplification and
sequencing, and will generally appear to have lower coverage than regions of
average GC content.

To correct this bias in each sample, CNVkit calculates the association between
each bin's GC content (stored in the reference) and observed read depth, fits a
trendline through the bin read depths ordered by GC value, and subtracts this
trend from the original read depths.


Sequence repeats
----------------

Repetitive elements in the genome can be masked out with `RepeatMasker
<https://www.repeatmasker.org/>`_ -- and the genome sequences provided by the
`UCSC Genome Bioinformatics Site <https://genome.ucsc.edu/>`_ have this masking
applied already. The fraction of each genomic bin masked out for repetitiveness
indicates both low mappability and the susceptibility to Cot-1 blocking, both of
which can reduce the bin's observed coverage.

CNVkit removes the association between repeat-masked fraction and bin read
depths for each sample similarly to the GC correction, in the off-target bins only.


Targeting density
-----------------

In hybridization capture, two biases occur near the edge of each baited region:

- Within the baited region, read depth is lower at the "shoulders" where
  sequence fragments are not completely captured.
- Just outside the baited region, in the "flanks", read depth is elevated
  to nearly that of the adjacent baited sites due to the same effect.
  If two targets are very close together, the sequence fragments captured for
  one target can increase the read depth in the adjacent target.

CNVkit roughly estimates the potential for these two biases based on the size
and position of each baited region and its immediate neighbors.
The biases are modeled together as a linear decrease in read depth from inside
the target region to the same distance outside.
These biases occur within a distance of the interval edges equal to the sequence
fragment size (also called the insert size for paired-end sequencing reads).
Density biases are calculated from the start and end positions of a bin and its
neighbors within a fixed window around the target's genomic coordinates equal to
the sequence fragment size.

*Shoulder effect:* Letting *i* be the insert size, for which CNVkit uses a fixed value
of 250 bases, and *t* be the target
interval size, the negative bias at interval shoulders is calculated as
:math:`i/4t` at each side of the interval, or :math:`i/2t` for the whole interval.
When the interval is smaller than the sequence fragment size, the portion of the
fragment extending beyond the opposite edge of the interval should not be
counted in this calculation.
Thus, if :math:`t < i`, the negative bias value must be increased (absolute
value reduced) by :math:`\frac{(i-t)^2}{2it}`.

*Flank effect:* Additionally letting *g* be the size of the gap between
consecutive intervals, the positive bias that occurs when the gap is smaller
than the insert size (:math:`g<i`) is :math:`\frac{(i-g)^2}{4it}`.
If the target interval and gap together are smaller than the insert size, the
reads flanking the neighboring interval may extend beyond the target, and this
flanking portion beyond the target should not be counted.
Thus, if :math:`t+g < i`, the positive value must be reduced by
:math:`\frac{(i-g-t)^2}{4it}`.
If a target has no close neighbors (:math:`g>i`, the common case), the "flank"
bias value is 0.

These values are combined into a single value by subtracting the estimated
shoulder biases from the flank biases.
The result is a negative number between -1 and 0, or 0 for a target with
immediately adjacent targets on both sides.  Thus, subdividing a large targeted
interval into adjacent targets that are at least as long as the insert size does not
change the average "density" value over the interval, although only the targets at its
two ends then carry the bias.

The association between targeting density and bin read depths is then fitted and
subtracted, as with GC and RepeatMasker.

CNVkit applies the density bias correction to only the on-target bins; the
negative "shoulder" bias is not expected to occur in off-target regions because
those regions are not specifically captured by baits, and the positive "flank"
bias from neighboring targets is avoided by allocating off-target bins around
existing targets with a margin of twice the expected insert size.
