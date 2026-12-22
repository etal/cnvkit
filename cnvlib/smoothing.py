"""Signal-smoothing functions."""

from __future__ import annotations

import logging
import math
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
from scipy.signal import savgol_coeffs, savgol_filter
from statsmodels.nonparametric.smoothers_lowess import lowess as _sm_lowess

from . import descriptives

if TYPE_CHECKING:
    from numpy import ndarray

# Fewest finite values to which `loess` fits a trend. In smaller sets the fit
# follows a single altered bin too closely; at 7 values, a fit to the whole set
# already corrects a GC trend better than centering alone does.
LOESS_MIN_VALUES = 7
# Fewest finite values in a `loess` window, or all of them if there are fewer.
# Chosen by measurement: compared with the rolling median, a window of 7 removes
# more of the sample's signal, and one of 15 leaves more bias at extreme GC.
LOESS_MIN_WINDOW = 10


def check_inputs(
    x: pd.Series | ndarray,
    width: int | float,
    as_series: bool = True,
    weights: ndarray | None = None,
) -> (
    tuple[ndarray, int, pd.Series]
    | tuple[ndarray, int, ndarray, ndarray]
    | tuple[ndarray, int, ndarray]
):
    """Transform width into a half-window size.

    `width` is either a fraction of the length of `x` or an integer size of the
    whole window. The output half-window size is truncated to the length of `x`
    if needed.
    """
    x = np.asarray(x, dtype=float)
    wing = _width2wing(width, x)
    signal = _pad_array(x, wing)
    if as_series:
        signal = pd.Series(signal)
    if weights is None:
        return x, wing, signal

    weights = _pad_array(weights, wing)
    # Linearly roll-off weights in mirrored wings
    weights[:wing] *= np.linspace(1 / wing, 1, wing)
    weights[-wing:] *= np.linspace(1, 1 / wing, wing)
    if as_series:
        weights = pd.Series(weights)
    return x, wing, signal, weights


def _width2wing(width: int | float, x: ndarray, min_wing: int = 3) -> int:
    """Convert a fractional or absolute width to integer half-width ("wing")."""
    if 0 < width < 1:
        wing = math.ceil(len(x) * width * 0.5)
    elif width >= 2 and int(width) == width:
        # Ensure window width <= len(x) to avoid TypeError
        width = min(width, len(x) - 1)
        wing = int(width // 2)
    else:
        raise ValueError(
            "width must be either a fraction between 0 and 1 "
            + f"or an integer greater than 1 (got {width})"
        )
    wing = max(wing, min_wing)
    wing = min(wing, len(x) - 1)
    assert wing >= 1, f"Wing must be at least 1 (got {wing})"
    return wing


def _pad_array(x: ndarray, wing: int) -> ndarray:
    """Pad the edges of the input array with mirror copies."""
    return np.concatenate((x[wing - 1 :: -1], x, x[: -wing - 1 : -1]))


def rolling_median(x: pd.Series, width: float) -> ndarray:
    """Rolling median with mirrored edges.

    With 3 values or fewer, not counting missing ones, each smoothed value is
    the median of the finite values.
    """
    x = pd.Series(x, dtype=float)
    if x.count() <= 3:
        # Guard before check_inputs, which can't form a window for 0 or 1 values
        # (#891). For 2 values, the mirrored window holds the value itself twice
        # and its neighbor once, so its median would be the input value. For 3,
        # every window already has the overall median, unless there are missing
        # values as well.
        return np.full(len(x), x[np.isfinite(x)].median())
    x, wing, signal = check_inputs(x, width)  # type: ignore[misc]
    rolled = signal.rolling(2 * wing + 1, 1, center=True).median()  # type: ignore[union-attr]
    # if rolled.hasnans:
    #     rolled = rolled.interpolate()
    return np.asarray(rolled[wing:-wing], dtype=float)


def loess(x: pd.Series | ndarray, frac: float) -> ndarray:
    """Locally weighted scatterplot smoothing (LOWESS / LOESS).

    Provides an alternative to ``rolling_median`` for bias-vs-trait
    smoothing in ``cnvlib.fix.center_by_window``. Unlike a mirror-padded
    rolling median, LOESS retains the slope of the underlying trend at
    the boundaries of the sort axis rather than collapsing to the
    inner-window median. This is the property requested by #1028,
    where the rolling-median's flat-edge artifact under-corrects bias
    at the most GC-extreme or low-complexity bins.

    Parameters
    ----------
    x : pd.Series or ndarray
        Values to smooth, ordered along the sort axis (e.g. by GC
        content). The caller is responsible for sorting; this function
        smooths along sequential index for consistency with
        ``rolling_median``.
    frac : float
        Fraction of the data used when estimating each smoothed value,
        in the same family as ``rolling_median``'s ``width`` argument.
        A fraction that selects fewer than 10 finite values is raised to
        select 10, or all of them if there are fewer.

    Returns
    -------
    ndarray
        Smoothed values, same length and order as input. With fewer than 7
        finite values no trend is fitted, and each smoothed value is their
        median. Where LOWESS has no usable neighbors for a value, the smoothed
        value is the rolling median.
    """
    x_arr = np.asarray(x, dtype=float)
    finite = x_arr[np.isfinite(x_arr)]
    n_finite = len(finite)
    if n_finite < LOESS_MIN_VALUES:
        return np.full(len(x_arr), pd.Series(finite).median())
    # The farthest point in a LOWESS window has no weight, so in a window of 3
    # points or fewer the fit is the input value itself, and a slightly larger
    # window still follows single values closely. Compare the fraction with the
    # number of finite values, as LOWESS does after dropping the others.
    min_frac = min(1.0, LOESS_MIN_WINDOW / n_finite)
    if 0 <= frac < min_frac:
        frac = min_frac
    # Use sequential index as the predictor so behavior matches
    # rolling_median's position-based smoothing rather than depending on the
    # value of the caller's sort key (which has already been used to order x).
    position = np.arange(len(x_arr), dtype=float)
    trend = _sm_lowess(
        endog=x_arr,
        exog=position,
        frac=frac,
        # At finite values, the same fit as without xvals, except where the
        # robust reweighting has left fewer than 2 points with any weight,
        # typically around extreme outliers. There the result is NaN instead of
        # the input value.
        xvals=position,
        missing="drop",
    )
    failed = np.isnan(trend)
    if failed.any():
        # Interpolating from the nearest fits would be worse: the same outliers
        # distort those the most. The window is a number of bins because
        # rolling_median rejects a fraction of 1, which `frac` is for 10 finite
        # values or fewer.
        window = round(frac * len(x_arr))
        trend[failed] = rolling_median(x_arr, window)[failed]
    return trend  # type: ignore[no-any-return]


def rolling_quantile(x: pd.Series, width: int, quantile: float) -> ndarray:
    """Rolling quantile (0--1) with mirrored edges."""
    if len(x) < 2:
        return np.asarray(x, dtype=float)
    x, wing, signal = check_inputs(x, width)  # type: ignore[misc]
    rolled = signal.rolling(2 * wing + 1, 2, center=True).quantile(quantile)  # type: ignore[union-attr]
    return np.asarray(rolled[wing:-wing], dtype=float)


def rolling_std(x, width):
    """Rolling quantile (0--1) with mirrored edges."""
    if len(x) < 2:
        return np.asarray(x, dtype=float)
    x, wing, signal = check_inputs(x, width)  # type: ignore[misc]
    rolled = signal.rolling(2 * wing + 1, 2, center=True).std()  # type: ignore[union-attr]
    return np.asarray(rolled[wing:-wing], dtype=float)


def convolve_weighted(
    window: ndarray, signal: ndarray, weights: ndarray, n_iter: int = 1
) -> tuple[ndarray, ndarray]:
    """Convolve a weighted window over a weighted signal array.

    Source: https://stackoverflow.com/a/46232913/10049
    """
    assert len(weights) == len(signal), (
        f"len(weights) = {len(weights)}, len(signal) = {len(signal)}, window_size = {len(window)}"
    )
    y, w = signal, weights
    window /= window.sum()
    for _i in range(n_iter):
        logging.debug("Iteration %d: len(y)=%d, len(w)=%d", _i, len(y), len(w))
        D = np.convolve(w * y, window, mode="same")
        N = np.convolve(w, window, mode="same")
        y = D / N
        # Update weights to account for the smoothing
        w = np.convolve(window, w, mode="same")
    return y, w


def convolve_unweighted(window, signal, wing, n_iter=1):
    """Convolve a weighted window over array `signal`.

    Input array is assumed padded by `_pad_array`; output has padding removed.
    """
    window /= window.sum()
    y = signal
    for _i in range(n_iter):
        y = np.convolve(window, y, mode="same")
    # Chop off the ends of the result so it has the original size
    y = y[wing:-wing]
    return y


def guess_window_size(x: pd.Series, weights: pd.Series | None = None) -> int:
    """Choose a reasonable window size given the signal.

    Inspired by Silverman's rule: bandwidth is proportional to signal's standard
    deviation and the length of the signal ^ 4/5.
    """
    if weights is None:
        sd = descriptives.biweight_midvariance(x)
    else:
        sd = descriptives.weighted_std(x, weights)
    width = 4 * sd * len(x) ** (4 / 5)
    width = max(3, round(width))
    width = min(len(x), width)
    return int(width)


def kaiser(x, width=None, weights=None, do_fit_edges=False):
    """Smooth the values in `x` with the Kaiser windowed filter.

    See: https://en.wikipedia.org/wiki/Kaiser_window

    Parameters
    ----------
    x : array-like
        1-dimensional numeric data set.
    width : float
        Fraction of x's total length to include in the rolling window (i.e. the
        proportional window width), or the integer size of the window.
    """
    if len(x) < 2:
        return x
    if width is None:
        width = guess_window_size(x, weights)
    x, wing, *padded = check_inputs(x, width, False, weights)
    # Apply signal smoothing
    window = np.kaiser(2 * wing + 1, 14)
    if weights is None:
        (signal,) = padded
        y = convolve_unweighted(window, signal, wing)
    else:
        signal, weights = padded
        y, _w = convolve_weighted(window, signal, weights)
    if do_fit_edges:
        _fit_edges(x, y, wing)  # In-place
    return y


def savgol(
    x: pd.Series | ndarray,
    total_width: int | None = None,
    weights: ndarray | None = None,
    window_width: int = 7,
    order: int = 3,
    n_iter: int = 1,
) -> ndarray:
    """Savitzky-Golay smoothing.

    Fitted polynomial order is typically much less than half the window width.

    `total_width` overrides `n_iter`.
    """
    if len(x) < 2:
        return x

    # If the effective (total) window width is not specified explicitly, compute it.
    if total_width is None:
        total_width = n_iter * window_width

    # Pad the signal.
    if weights is None:
        x, total_wing, signal = check_inputs(x, total_width, False)  # type: ignore[misc]
    else:
        x, total_wing, signal, weights = check_inputs(x, total_width, False, weights)  # type: ignore[misc]

    # If the signal is short, the effective window length originally requested may not
    # be possible. Because of this, we recalculate it given the actual wing length
    # obtained.
    total_width = 2 * total_wing + 1

    # In case the signal is *very* short, the smoothing parameters will have to be
    # adjusted as well.
    window_width = min(window_width, total_width)
    order = min(order, window_width // 2)

    # Given the adjusted window widths (one-iteration and total), calculate the number
    # of iterations we can do.
    n_iter = max(1, min(1000, total_width // window_width))

    # Apply signal smoothing.
    logging.debug(
        "Smoothing in %s iterations with window width %s and order %s for effective bandwidth %s",
        n_iter,
        window_width,
        order,
        total_width,
    )
    if weights is None:
        y = signal
        for _i in range(n_iter):
            try:
                y = savgol_filter(y, window_width, order, mode="interp")
            except np.linalg.LinAlgError as exc:
                # mode='interp' uses np.polyfit at the array edges; lstsq can
                # fail on numerically degenerate inputs (#508: WGS
                # flat-reference data triggered an MKL DGELSD error -- and
                # the non-MKL path raised "SVD did not converge in Linear
                # Least Squares" -- on the edge polyfit). Fall back to
                # mode='nearest', which extends the boundary value instead
                # of polyfitting it, so the smoother degrades gracefully
                # instead of crashing the whole segmentation run.
                logging.warning(
                    "Savitzky-Golay edge polyfit failed (%s); "
                    "falling back to mode='nearest'",
                    exc,
                )
                y = savgol_filter(y, window_width, order, mode="nearest")
        # y = convolve_unweighted(window, signal, wing)
    else:
        # TODO fit edges here, too
        window = savgol_coeffs(window_width, order)
        y, _w = convolve_weighted(window, signal, weights, n_iter)
    # Safety: flag smoothed values that overshoot the input's finite range.
    # Bounds are taken over finite bins only: non-finite bins (NaN/inf, e.g.
    # zero-depth antitargets on WGS that reach savgol via smooth_log2 without a
    # prior drop) make a plain x.max()/x.min() NaN, which silently disables this
    # check (every comparison against NaN is False) and, on older numpy, emitted
    # "invalid value encountered in less/greater" RuntimeWarnings (#543).
    finite = np.isfinite(x)
    if finite.any():
        xf = x[finite]
        lo, hi = xf.min(), xf.max()
        bad_idx = (y > hi) | (y < lo)
        if bad_idx.any():
            logging.warning(
                "Smoothing overshot at %s / %s indices: (%s, %s) vs. original (%s, %s)",
                bad_idx.sum(),
                len(bad_idx),
                np.nanmin(y),
                np.nanmax(y),
                lo,
                hi,
            )
    return y[total_wing:-total_wing]


def _fit_edges(x, y, wing, polyorder=3) -> None:
    """Apply polynomial interpolation to the edges of y, in-place.

    Calculates a polynomial fit (of order `polyorder`) of `x` within a window of
    width twice `wing`, then updates the smoothed values `y` in the half of the
    window closest to the edge.
    """
    window_length = 2 * wing + 1
    n = len(x)
    # Fit each of the two array edges (start and end)
    _fit_edge(x, y, 0, window_length, 0, wing, polyorder)
    _fit_edge(x, y, n - window_length, n, n - wing, n, polyorder)
    # TODO - fix the discontinuities at wing, n-wing


def _fit_edge(
    x, y, window_start, window_stop, interp_start, interp_stop, polyorder
) -> None:
    """
    Given a 1-D array `x` and the specification of a slice of `x` from
    `window_start` to `window_stop`, create an interpolating polynomial of the
    sliced sub-array, and evaluate that polynomial from `interp_start` to
    `interp_stop`.  Put the result into the corresponding slice of `y`.
    """
    # Get the edge into a (window_length, -1) array.
    x_edge = x[window_start:window_stop]
    # Fit the edges.  poly_coeffs has shape (polyorder + 1, -1),
    # where '-1' is the same as in x_edge.
    poly_coeffs = np.polyfit(
        np.arange(0, window_stop - window_start), x_edge, polyorder
    )
    # Compute the interpolated values for the edge.
    i = np.arange(interp_start - window_start, interp_stop - window_start)
    values = np.polyval(poly_coeffs, i)
    # Put the values into the appropriate slice of y.
    y[interp_start:interp_stop] = values


# Outlier detection


def outlier_iqr(a, c=3.0):
    """Detect outliers as a multiple of the IQR from the median.

    By convention, "outliers" are points more than 1.5 * IQR from the median,
    and "extremes" or extreme outliers are those more than 3.0 * IQR.
    """
    a = np.asarray(a)
    dists = np.abs(a - np.median(a))
    iqr = descriptives.interquartile_range(a)
    return dists > (c * iqr)


def outlier_mad_median(a):
    """MAD-Median rule for detecting outliers.

    X_i is an outlier if::

         | X_i - M |
        _____________  > K ~= 2.24

         MAD / 0.6745

    where $K = sqrt( X^2_{0.975,1} )$,
    the square root of the 0.975 quantile of a chi-squared distribution with 1
    degree of freedom.

    This is a very robust rule with the highest possible breakdown point of 0.5.

    Returns
    -------
    np.array
        A boolean array of the same size as `a`, where outlier indices are True.

    References
    ----------
    - Davies & Gather (1993) The Identification of Multiple Outliers.
    - Rand R. Wilcox (2012) Introduction to robust estimation and hypothesis
      testing. Ch.3: Estimating measures of location and scale.
    """
    K = 2.24

    a = np.asarray(a)
    dists = np.abs(a - np.median(a))
    mad = descriptives.median_absolute_deviation(a)
    return (dists / mad) > K


def rolling_outlier_iqr(x, width, c=3.0):
    """Detect outliers as a multiple of the IQR from the median.

    By convention, "outliers" are points more than 1.5 * IQR from the median (~2
    SD if values are normally distributed), and "extremes" or extreme outliers
    are those more than 3.0 * IQR (~4 SD).
    """
    if len(x) <= width:
        return np.zeros(len(x), dtype=np.bool_)
    dists = x - savgol(x, width)
    q_hi = rolling_quantile(dists, width, 0.75)
    q_lo = rolling_quantile(dists, width, 0.25)
    iqr = q_hi - q_lo
    outliers = np.abs(dists) > iqr * c
    return outliers


def rolling_outlier_quantile(
    x: pd.Series, width: int, q: float, m: int
) -> pd.Series | ndarray:
    """Detect outliers by multiples of a quantile in a window.

    Outliers are the array elements outside `m` times the `q`'th
    quantile of deviations from the smoothed trend line, as calculated from
    the trend line residuals. (For example, take the magnitude of the 95th
    quantile times 5, and mark any elements greater than that value as
    outliers.)

    This is the smoothing method used in BIC-seq (doi:10.1073/pnas.1110574108)
    with the parameters width=200, q=.95, m=5 for WGS.

    Returns
    -------
    np.array
        A boolean array of the same size as `x`, where outlier indices are True.
    """
    if len(x) <= width:
        return np.zeros(len(x), dtype=np.bool_)
    dists = np.abs(x - savgol(x, width))
    quants = rolling_quantile(dists, width, q)
    outliers = dists > quants * m
    return outliers


def rolling_outlier_std(x, width, stdevs):
    """Detect outliers by stdev within a rolling window.

    Outliers are the array elements outside `stdevs` standard deviations from
    the smoothed trend line, as calculated from the trend line residuals.

    Returns
    -------
    np.array
        A boolean array of the same size as `x`, where outlier indices are True.
    """
    if len(x) <= width:
        return np.zeros(len(x), dtype=np.bool_)
    dists = x - savgol(x, width)
    x_std = rolling_std(dists, width)
    outliers = np.abs(dists) > x_std * stdevs
    return outliers
