"""Pure-numpy statistics helpers for FENEB -- no pDynamo3 import.

Operate on plain per-step sample series (lists/arrays) collected during a
restrained MD segment at one band image. Each element of `series` is
itself a length-`dimension` list (FENEBCoordinate.Value/ValueFromCoordinates'
own shape -- length 1 for every scalar coordinate, 3*nAtoms for a
MultipleTether one): Mean/Std/Drift always return a length-`dimension`
list too (per-component, not pooled across components), so a scalar
coordinate's own length-1 in, length-1 out round-trips unchanged."""

import numpy


def Mean(series):
    return numpy.mean(numpy.asarray(series, dtype=float), axis=0).tolist()


def Std(series):
    return numpy.std(numpy.asarray(series, dtype=float), axis=0).tolist()


def Drift(series):
    """Second-half mean minus first-half mean -- a simple equilibration/
    stationarity check (same idea as EasyHybrid's own umbrella-sampling
    USRun.stats()). A diagnostic only; never discards data on its own."""
    values = numpy.asarray(series, dtype=float)
    n = values.shape[0]
    if values.ndim == 1:
        if n < 4:
            return 0.0
        half = n // 2
        return float(numpy.mean(values[half:]) - numpy.mean(values[:half]))
    if n < 4:
        return [0.0] * values.shape[1]
    half = n // 2
    return (numpy.mean(values[half:], axis=0) - numpy.mean(values[:half], axis=0)).tolist()


def BlockStandardError(series, numberOfBlocks=20):
    """Per-component standard error of the mean from `numberOfBlocks`
    contiguous block averages -- accounts for the time correlation of an
    MD series (a plain std/sqrt(n) would underestimate it badly). Returns a
    length-`dimension` list (NaN when too few samples are available for the block estimate)."""
    values = numpy.asarray(series, dtype=float)
    if values.ndim == 1:
        values = values[:, None]
    n = values.shape[0]
    if n < 2 * numberOfBlocks:
        return [float("nan")] * values.shape[1]
    blockLength = n // numberOfBlocks
    blocks = values[:blockLength * numberOfBlocks].reshape(numberOfBlocks, blockLength, -1).mean(axis=1)
    return (blocks.std(axis=0, ddof=1) / numpy.sqrt(numberOfBlocks)).tolist()


def MannKendall(series, maximumPoints=500):
    """Mann-Kendall trend statistic (normalized z). |z| >> 2 indicates a
    significant monotonic trend, i.e. the trajectory has probably not yet
    reached a stationary mean and the resulting mean force should be treated
    with caution -- the closest analogue to the reference FENEB's `dostat`.
    A diagnostic only; never discards data on its own.

    `series` is subsampled to at most `maximumPoints` evenly spaced points
    first, since the test is O(n^2)."""
    x = numpy.asarray(series, dtype=float)
    if len(x) > maximumPoints:
        indices = numpy.linspace(0, len(x) - 1, maximumPoints).astype(int)
        x       = x[indices]
    n = len(x)
    if n < 10:
        return 0.0
    s = 0.0
    for k in range(n - 1):
        s += numpy.sum(numpy.sign(x[k + 1:] - x[k]))
    varS = n * (n - 1) * (2 * n + 5) / 18.0
    if varS <= 0.0:
        return 0.0
    if s > 0:
        z = (s - 1) / numpy.sqrt(varS)
    elif s < 0:
        z = (s + 1) / numpy.sqrt(varS)
    else:
        z = 0.0
    return float(z)
