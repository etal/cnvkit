Bias corrections
================

The sequencing coverage depth obtained at different genomic regions is variable,
particularly for targeted capture. Much of this variability is due to known
biochemical effects related to library prep, target capture and sequencing.
Normalizing the read depth in each on-- and off-target bin to the expected read
depths derived from a reference of normal samples removes much of
the biases attributable to GC content, target density. However, these biases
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


Smoother choice
---------------

By default, CNVkit fits the bias-vs-trait relationship with a rolling median,
which is robust to outlier bins but plateaus at the extremes of the sort axis:
the boundary values collapse toward the inner-window median rather than
following the trend. The bins with the most extreme GC content (or other
biasing trait) are therefore the bins whose correction is least informed by
the surrounding data.

As an alternative, the ``--bias-smoother loess`` option on ``cnvkit fix``,
``cnvkit reference``, and ``cnvkit batch`` fits the relationship with a
locally weighted regression (LOWESS). LOWESS retains the slope of the
underlying trend at the boundaries rather than plateauing, which can improve
correction at extreme-GC or low-complexity regions where the rolling median's
flat-edge artifact under-corrects systematic bias.

The LOWESS option is opt-in. The default remains ``median`` so that existing
pipelines and validated outputs are unchanged. Whether LOWESS produces better
calls on a given dataset depends on the capture kit, library prep, and the
extent of vendor-side GC-bias mitigation already applied upstream; users are
encouraged to compare the two options on representative samples from their
own data.


Smoothing window
----------------

The smoother estimates the bias of each bin from a window of bins with similar
values of the biasing trait. The width of the window is a fraction of the number
of bins being corrected, and the two commands that correct biases choose it
differently:

- :ref:`reference` uses a window of 0.1 (10% of the bins) for each normal
  sample that goes into a pooled reference.
- :ref:`fix` uses :math:`\max(0.01, 1/\sqrt{n})` for the test sample, where
  :math:`n` is the number of bins that pass the filters, calculated separately
  for the target and antitarget bins. The window is therefore 0.1 for 100 bins
  and narrows to 0.01 for 10,000 bins or more, where it holds at least 100 bins.
  For fewer than 100 bins it is wider than 0.1. This is the default since
  CNVkit 0.9.10; earlier versions used 0.1 in both commands.

A narrow window follows the bias trend more closely where it bends, in
particular at the extremes of GC content, where a wide window flattens the
fitted trend and under-corrects. A wide window averages over more bins, so the
fitted trend carries less of the sample's own noise into the corrected values,
and 0.1 is the same fraction that the normal samples in a pooled reference
received. The rolling median never uses a window of fewer than 7 bins.

The option ``--smoothing-window-fraction`` on ``cnvkit fix`` sets the window
for the test sample directly, for both the target and antitarget bins. On a
panel of several thousand bins or more, where the default approaches 0.01, a
larger value such as 0.1 can reduce the bin-level spread of the copy ratios.
The effect
varies between panels and is not uniform across metrics: a wider window can
lower the spread between neighboring bins while leaving more residual trend for
segmentation to follow. Compare the outputs of :ref:`metrics` and the number of
segments at the default and at 0.1 on representative samples before changing
the value in an established pipeline. The option is not available in
:ref:`batch`, which always uses the default.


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
depths for each sample similarly to the GC correction.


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

*Shoulder effect:* Letting *i* be the average insert size and *t* be the target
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
interval into a consecutive series of smaller targets does not change the net
"density" calculation value.

The association between targeting density and bin read depths is then fitted and
subtracted, as with GC and RepeatMasker.

CNVkit applies the density bias correction to only the on-target bins; the
negative "shoulder" bias is not expected to occur in off-target regions because
those regions are not specifically captured by baits, and the positive "flank"
bias from neighboring targets is avoided by allocating off-target bins around
existing targets with a margin of twice the expected insert size.
