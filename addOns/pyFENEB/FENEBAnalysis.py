"""Analysis of FENEB runs: convergence, free-energy profile with uncertainty, path and window overlap.

Pure Python/numpy (no GUI). FENEB_Optimize appends one JSON record per iteration
to <trajectoryDirectory>/feneb_history.jsonl (a "header" record first); this
module reads it, also while the run is going on. The history.json files written
by the tutorial scripts (examples/tutorials/13_feneb_validation) are read too.

Statistics. The free-energy profiles of successive iterations are correlated
(the band moves little and the sampling restarts from the previous geometry),
so the iteration-to-iteration scatter is NOT an independent sample. The
standard error of any averaged quantity uses the integrated autocorrelation time
(Sokal's self-consistent window), and the confidence intervals come from a
moving-block bootstrap with blocks of ~2 autocorrelation times.
"""
import json
import os

import numpy

HistoryFileName = "feneb_history.jsonl"
KCAL            = 4.184
_MolarGasConstant = 8.314462618e-3   # . kJ mol^-1 K^-1


# ---------------------------------------------------------------------------
# . Writing (called by FENEB_Optimize)
# ---------------------------------------------------------------------------
def HistoryPath(directory):
    return os.path.join(directory, HistoryFileName)


def AppendHistory(path, record):
    """Append one JSON line (a header or an iteration record)."""
    with open(path, "a") as stream:
        stream.write(json.dumps(record, default=_Plain) + "\n")
        stream.flush()


def _Plain(value):
    if isinstance(value, numpy.ndarray): return value.tolist()
    if isinstance(value, (numpy.floating,)): return float(value)
    if isinstance(value, (numpy.integer,)): return int(value)
    if isinstance(value, (numpy.bool_,)): return bool(value)
    raise TypeError(type(value))


# ---------------------------------------------------------------------------
# . Reading
# ---------------------------------------------------------------------------
class FENEBRun:
    """The per-iteration data of one FENEB run.

    Attributes: name, header (dict), iterations (array), rmsForce, averagedForce,
    displacement, noise, bandLength (arrays, NaN where absent), profiles
    (list of (s, A) per iteration or None), images (list of (nImages, dim)
    arrays or None), forceTolerance, converged.
    """

    def __init__(self, name, header, records):
        self.name, self.header = name, header
        byIteration = {}
        for record in records:
            byIteration[record["iteration"]] = record      # . a restart may repeat an iteration: keep the last
        records = [ byIteration[i] for i in sorted(byIteration) ]
        nan = float("nan")
        get = lambda key: numpy.array([ (r.get(key) if r.get(key) is not None else nan) for r in records ], dtype=float)
        self.records       = records
        self.iterations    = numpy.array([ r["iteration"] for r in records ], dtype=int)
        self.rmsForce      = get("rmsForce")
        self.averagedForce = get("averagedForce")
        self.displacement  = get("displacement")
        self.noise         = get("noise")
        self.bandLength    = get("bandLength")
        self.profiles      = [ ((numpy.array(r["arcLength"]), numpy.array(r["freeEnergies"]))
                                if r.get("freeEnergies") is not None and r.get("arcLength") is not None else None)
                               for r in records ]
        self.images        = [ (numpy.array(r["images"]) if r.get("images") is not None else None) for r in records ]
        self.forceTolerance = header.get("forceTolerance")
        self.converged      = header.get("converged")

    def __len__(self):
        return len(self.iterations)

    @property
    def hasProfiles(self):
        return any(p is not None for p in self.profiles)

    @property
    def numberOfImages(self):
        for p in self.profiles:
            if p is not None: return len(p[1])
        for im in self.images:
            if im is not None: return len(im)
        return 0

    def ProfileMatrix(self, first=None, last=None):
        """(iterations, s matrix, A matrix) for the iterations first..last (inclusive) that have a profile."""
        first = self.iterations[0]  if first is None else first
        last  = self.iterations[-1] if last  is None else last
        keep  = [ k for k, p in enumerate(self.profiles) if p is not None and first <= self.iterations[k] <= last ]
        if not keep: return numpy.array([], dtype=int), numpy.zeros((0, 0)), numpy.zeros((0, 0))
        return (self.iterations[keep], numpy.array([ self.profiles[k][0] for k in keep ]),
                numpy.array([ self.profiles[k][1] for k in keep ]))


def LoadRun(path):
    """Load a run from a folder (feneb_history.jsonl), a .jsonl file or a tutorial history.json."""
    if os.path.isdir(path):
        jsonl = HistoryPath(path)
        if os.path.exists(jsonl):
            path = jsonl
        elif os.path.exists(os.path.join(path, "history.json")):
            path = os.path.join(path, "history.json")
        elif os.path.exists(os.path.join(path, "feneb.restart")) or os.path.exists(os.path.join(path, "output.log")):
            return LoadLegacyRun(path)
        else:
            raise FileNotFoundError("No {}, history.json, feneb.restart or output.log in {}.".format(HistoryFileName, path))
    name = os.path.basename(os.path.dirname(os.path.abspath(path))) or path
    if path.endswith(".json"):
        name = os.path.splitext(os.path.basename(path))[0]
    if path.endswith(".jsonl"):
        header, records = {}, []
        with open(path) as stream:
            for line in stream:
                line = line.strip()
                if not line: continue
                try:
                    item = json.loads(line)
                except ValueError:
                    continue                                  # . a line being written
                if item.get("type") == "header": header.update(item)
                else: records.append(item)
        return FENEBRun(name, header, records)
    data = json.load(open(path))
    header = { k: v for k, v in data.items() if k not in ("history", "profile") }
    header["converged"] = data.get("converged")
    records = []
    for h in data["history"]:
        r = dict(h)
        means = h.get("means")
        if means and "images" not in r:
            try:
                n = len(means)
                r["images"] = [ [ v for label in means[str(i)] for v in numpy.atleast_1d(means[str(i)][label]) ] for i in range(n) ]
            except Exception:
                pass
        records.append(r)
    if records and "images" not in records[-1] and data.get("finalImages") is not None:
        records[-1]["images"] = data["finalImages"]
    return FENEBRun(name, header, records)


def LoadLegacyRun(folder):
    """Runs made before feneb_history.jsonl existed: output.log (every iteration: forces, noise, band
    length) plus feneb.restart (the last iterations in full: free-energy profiles, images)."""
    import re
    records, header = {}, {"legacy": True}
    log = os.path.join(folder, "output.log")
    number = r"([-+\d.eE]+)"
    if os.path.exists(log):
        for line in open(log, errors="replace"):
            m = re.match(r"FENEB iteration (\d+): max image force = " + number + r", noise = " + number + r", band length = " + number, line)
            if not m: 
                m2 = re.match(r"FENEB optimizer = (\w+), band scheme = (\w+), force metric = (\w+), tangent = (\w+), projection = (\w+)", line)
                if m2: header.update(zip(("optimizer", "bandScheme", "forceMetric", "tangent", "projection"), m2.groups()))
                m3 = re.search(r"force tolerance " + number + r"\.", line)
                if m3 and line.startswith("FENEB:"): header["forceTolerance"] = float(m3.group(1))
                continue
            r = { "iteration": int(m.group(1)), "rmsForce": float(m.group(2)), "noise": float(m.group(3)), "bandLength": float(m.group(4)) }
            for key, pattern in (("averagedForce", r"averaged force = " + number), ("displacement", r"displacement = " + number)):
                found = re.search(pattern, line)
                if found: r[key] = float(found.group(1))
            records[r["iteration"]] = r
    restart = os.path.join(folder, "feneb.restart")
    if os.path.exists(restart):
        try:
            from pCore import Unpickle
            checkpoint = Unpickle(restart)
            settings = checkpoint.get("settings")
            if settings:
                definitions = settings[6]
                header["forceConstants"] = [ d[5] for d in definitions for _ in range(
                    len(d[2]) * 3 if d[2] is not None and d[1] == "RestraintMultipleTether" else 1) ]
                header["temperature"] = settings[11]
                header.setdefault("optimizer", settings[1]); header.setdefault("tangent", settings[2])
            for h in checkpoint.get("history", []):
                r = records.setdefault(h["iteration"], { "iteration": h["iteration"] })
                for key in ("rmsForce", "averagedForce", "displacement", "noise", "bandLength", "arcLength", "freeEnergies"):
                    if h.get(key) is not None: r[key] = _Plain(h[key]) if isinstance(h[key], numpy.ndarray) else h[key]
                if h.get("bandImages") is not None: r["images"] = numpy.asarray(h["bandImages"]).tolist()
            if "images" not in records.get(checkpoint["iteration"], {}):
                records.setdefault(checkpoint["iteration"], { "iteration": checkpoint["iteration"] })["images"] = numpy.asarray(checkpoint["images"]).tolist()
        except Exception as error:
            header["restartError"] = str(error)
    if not records:
        raise FileNotFoundError("Nothing readable in {} (output.log without iteration lines and no usable feneb.restart).".format(folder))
    return FENEBRun(os.path.basename(os.path.normpath(folder)), header, [ records[i] for i in sorted(records) ])


# ---------------------------------------------------------------------------
# . Statistics
# ---------------------------------------------------------------------------
def AutocorrelationTime(series, c=5.0):
    """Integrated autocorrelation time (in samples) with Sokal's self-consistent window; >= 1."""
    x = numpy.asarray(series, dtype=float)
    x = x[numpy.isfinite(x)]
    n = len(x)
    if n < 4: return 1.0
    x = x - x.mean()
    var = numpy.dot(x, x) / n
    if var <= 0: return 1.0
    f = numpy.fft.rfft(x, 2 * n)
    acf = numpy.fft.irfft(f * numpy.conj(f))[:n] / (n * var)
    tau = 1.0
    for m in range(1, n):
        tau += 2.0 * acf[m]
        if m >= c * tau: break
    return float(max(tau, 1.0))


def StandardError(series):
    """Standard error of the mean of a correlated series: sqrt(var * tau / n)."""
    x = numpy.asarray(series, dtype=float)
    x = x[numpy.isfinite(x)]
    if len(x) < 2: return float("nan")
    return float(numpy.sqrt(x.var(ddof=1) * AutocorrelationTime(x) / len(x)))


def BlockBootstrap(values, statistic=numpy.mean, repeats=1000, seed=0, axis0=True, blockLength=None):
    """Moving-block bootstrap of `values` (iterations on axis 0). Returns the (repeats, ...) array of statistics."""
    x = numpy.asarray(values, dtype=float)
    n = len(x)
    rng = numpy.random.default_rng(seed)
    if blockLength is None:
        tau = max(AutocorrelationTime(column) for column in x.reshape(n, -1).T)
        blockLength = min(n, round(2 * tau))
    if not isinstance(blockLength, (int, numpy.integer)) or not 1 <= blockLength <= n:
        raise ValueError("blockLength must be an integer between 1 and the sample count.")
    block = blockLength
    starts_max = n - block + 1
    out = []
    for _ in range(repeats):
        picks = []
        while len(picks) < n:
            s = rng.integers(0, starts_max)
            picks.extend(range(s, s + block))
        out.append(statistic(x[picks[:n]], axis=0))
    return numpy.array(out)


def ProfileStatistics(run, first=None, last=None, repeats=1000, seed=0, blockLength=None):
    """Mean free-energy profile over iterations first..last with uncertainty.

    Returns a dict (energies in kJ/mol): iterations, s, A (mean profile, referenced
    to image 0), AStd (SD across iterations), ASE (autocorrelation-corrected
    standard error), ALow/AHigh (95% block-bootstrap interval), barrier,
    reaction (A[-1]-A[0]) each with mean, se, low, high, the image of the
    maximum, tau (autocorrelation time of the barrier series) and
    effectiveSamples and blockLength. By default the block length is twice
    the autocorrelation time of the iteration maxima, rounded and capped at
    half the window to retain at least two blocks. Windows below four
    iterations have no bootstrap estimate.
    """
    iterations, S, A = run.ProfileMatrix(first, last)
    if len(iterations) == 0: return None
    A = A - A[:, :1]                                  # . every iteration referenced to its own image 0
    barrierSeries  = A.max(axis=1)
    reactionSeries = A[:, -1]
    mean = A.mean(axis=0)
    tau  = AutocorrelationTime(barrierSeries)
    # The first column is identically zero after referencing. Use the barrier
    # series for the block length and resample complete profiles together.
    boot = None
    if len(iterations) >= 4:
        if blockLength is None:
            blockLength = min(len(iterations) // 2, round(2 * tau))
        if blockLength >= len(iterations):
            raise ValueError("A bootstrap block must be shorter than the profile window.")
        boot = BlockBootstrap(A, repeats=repeats, seed=seed, blockLength=blockLength)
    low, high = (numpy.percentile(boot, [2.5, 97.5], axis=0) if boot is not None else (mean, mean))

    def summarize(series, statistic):
        value = float(statistic(mean))
        if boot is None:
            return { "mean": value, "se": float("nan"), "low": float("nan"), "high": float("nan") }
        b = numpy.array([ statistic(row) for row in boot ])
        return { "mean": value, "se": float(b.std(ddof=1)), "low": float(numpy.percentile(b, 2.5)),
                 "high": float(numpy.percentile(b, 97.5)) }
    return { "iterations": iterations, "s": S.mean(axis=0), "A": mean, "AStd": A.std(axis=0, ddof=1) if len(A) > 1 else numpy.zeros_like(mean),
             "ASE": numpy.array([ StandardError(A[:, i]) for i in range(A.shape[1]) ]),
             "ALow": low, "AHigh": high,
             "barrier": summarize(barrierSeries, numpy.max), "reaction": summarize(reactionSeries, lambda m: m[-1] if m.ndim else m),
             "barrierImage": int(numpy.argmax(mean)), "barrierSeries": barrierSeries,
             "blockLength": blockLength if boot is not None else None, "tau": tau, "effectiveSamples": float(len(iterations) / tau) }


def _Slope(x, y):
    """Least-squares slope and its (autocorrelation-corrected) standard error."""
    x = numpy.asarray(x, dtype=float); y = numpy.asarray(y, dtype=float)
    ok = numpy.isfinite(y)
    x, y = x[ok], y[ok]
    if len(x) < 5: return float("nan"), float("nan")
    xm = x - x.mean()
    slope = float(numpy.dot(xm, y - y.mean()) / numpy.dot(xm, xm))
    residual = y - y.mean() - slope * xm
    tau = AutocorrelationTime(residual)
    se = float(numpy.sqrt(numpy.dot(residual, residual) / (len(x) - 2) * tau / numpy.dot(xm, xm)))
    return slope, se


def SuggestAveragingWindow(run, minimum=10):
    """First iteration of a stationary stretch of the barrier series.

    The latest start (scanning from the end backwards in steps of 10% of the run)
    is not wanted; instead: the earliest start from which the barrier series
    shows no trend larger than 2 standard errors. Returns (iteration, found).
    """
    iterations, S, A = run.ProfileMatrix()
    if len(iterations) < 2 * minimum: return (int(iterations[0]) if len(iterations) else 0), False
    series = (A - A[:, :1]).max(axis=1)
    step = max(1, len(iterations) // 20)
    for start in range(0, len(iterations) - minimum, step):
        slope, se = _Slope(iterations[start:], series[start:])
        if numpy.isfinite(slope) and abs(slope) <= 2.0 * se:
            return int(iterations[start]), True
    return int(iterations[-minimum]), False


def DriftTest(run, first=None, last=None):
    """Compare the barrier of the first and second halves of the averaging window.

    Returns { "difference", "se", "z", "slopePerIteration", "slopeSE" } (kJ/mol) or None.
    """
    iterations, S, A = run.ProfileMatrix(first, last)
    if len(iterations) < 12: return None
    series = (A - A[:, :1]).max(axis=1)
    half = len(series) // 2
    a, b = series[:half], series[half:]
    se = float(numpy.hypot(StandardError(a), StandardError(b)))
    slope, slopeSE = _Slope(iterations, series)
    return { "difference": float(b.mean() - a.mean()), "se": se,
             "z": float((b.mean() - a.mean()) / se) if se > 0 else float("nan"),
             "slopePerIteration": slope, "slopeSE": slopeSE }


# ---------------------------------------------------------------------------
# . Path geometry and window overlap
# ---------------------------------------------------------------------------
def PathGeometry(run, iteration=None, periods=None):
    """Step lengths between neighbouring images in the reaction-coordinate space (last iteration by default).

    Returns { "iteration", "images", "steps", "cumulative" } or None. Periodic
    coordinates (the header's "periods") take the minimum image.
    """
    k = None
    for j in range(len(run) - 1, -1, -1):
        if run.images[j] is not None and (iteration is None or run.iterations[j] == iteration):
            k = j; break
    if k is None: return None
    images = run.images[k]
    periods = periods if periods is not None else run.header.get("periods")
    diff = numpy.diff(images, axis=0)
    if periods is not None:
        p = numpy.array([ (x or 0.0) for x in periods ], dtype=float)
        if len(p) == diff.shape[1]:
            mask = p > 0
            diff[:, mask] -= p[mask] * numpy.round(diff[:, mask] / p[mask])
    steps = numpy.sqrt((diff ** 2).sum(axis=1))
    return { "iteration": int(run.iterations[k]), "images": images, "steps": steps,
             "cumulative": numpy.concatenate([[0.0], numpy.cumsum(steps)]) }


def WindowOverlap(run, forceConstants=None, temperature=None, iteration=None):
    """Distance between neighbouring windows in units of the restrained thermal width.

    With E = k (xi - z)^2 each component of xi fluctuates with sigma = sqrt(kT / 2k) around its
    target. For neighbouring windows i, i+1 the ratio d = |z_i+1 - z_i| / sigma (the
    Mahalanobis distance of the two Gaussians) tells whether the umbrella histograms
    overlap: d < 2 is comfortable, 2-4 marginal (the mean force is still fine, a WHAM-like
    reweighting would not be), > 4 the windows are practically disjoint.
    Needs the per-dimension force constants (kJ/mol/unit^2) and the temperature (K) of the
    header, or the arguments. Returns { "ratio", "sigma", "iteration" } or None.
    """
    forceConstants = forceConstants if forceConstants is not None else run.header.get("forceConstants")
    temperature    = temperature    if temperature    is not None else run.header.get("temperature")
    path = PathGeometry(run, iteration)
    if forceConstants is None or temperature is None or path is None: return None
    k = numpy.array(forceConstants, dtype=float)
    images = path["images"]
    if len(k) != images.shape[1]: return None
    sigma = numpy.sqrt(_MolarGasConstant * temperature / (2.0 * k))
    diff = numpy.diff(images, axis=0)
    periods = run.header.get("periods")
    if periods is not None:
        p = numpy.array([ (x or 0.0) for x in periods ], dtype=float)
        if len(p) == diff.shape[1]:
            mask = p > 0
            diff[:, mask] -= p[mask] * numpy.round(diff[:, mask] / p[mask])
    ratio = numpy.sqrt(((diff / sigma) ** 2).sum(axis=1))
    return { "ratio": ratio, "sigma": sigma, "iteration": path["iteration"] }


# ---------------------------------------------------------------------------
# . Convergence diagnosis and report
# ---------------------------------------------------------------------------
def ConvergenceDiagnostics(run, window=20):
    """Plain-language checks of the last `window` iterations. Returns a list of (level, text);
    level is "ok", "warning" or "problem"."""
    out = []
    n = len(run)
    if n == 0: return [("problem", "The run has no iterations yet.")]
    tail = slice(max(0, n - window), n)
    force = run.rmsForce[tail]
    tol = run.forceTolerance
    avg = run.averagedForce[-1] if numpy.isfinite(run.averagedForce[-1]) else None
    if avg is not None and tol is not None:
        out.append(("ok" if avg <= tol else "warning",
                    "Averaged perpendicular force {:.3f} (tolerance {:.3f}).".format(avg, tol)))
    noise = run.noise[tail]
    # . the noise is an RMS over components: comparable only with the component_rms force metric
    if numpy.isfinite(noise).any() and numpy.isfinite(force).any() and run.header.get("forceMetric") in (None, "component_rms"):
        f, s = numpy.nanmean(force), numpy.nanmean(noise)
        if s > 0 and f < 2.0 * s:
            out.append(("ok", "The instantaneous force ({:.3f}) is at the sampling-noise level ({:.3f}): the band is "
                              "stationary within the statistics.".format(f, s)))
        elif s > 0:
            out.append(("warning", "The instantaneous force ({:.3f}) is still {:.1f}x the sampling noise ({:.3f}): "
                                   "the band is still moving.".format(f, f / s, s)))
    slope, se = _Slope(run.iterations[tail], force)
    if numpy.isfinite(slope):
        trend = slope * window
        if abs(slope) > 2 * se and slope < 0:
            out.append(("warning", "The force is still decreasing ({:+.3f} per {} iterations).".format(trend, window)))
        elif abs(slope) > 2 * se and slope > 0:
            out.append(("problem", "The force is increasing in the last {} iterations: check the step size.".format(window)))
        else:
            out.append(("ok", "No force trend in the last {} iterations.".format(window)))
    displacement = run.displacement[-1]
    if numpy.isfinite(displacement):
        out.append(("ok", "Band displacement per averaging window: {:.4f}.".format(displacement)))
    if run.hasProfiles:
        drift = DriftTest(run, run.iterations[tail][0] if n >= window else None)
        if drift is not None:
            kcal = drift["difference"] / KCAL
            if abs(drift["z"]) < 2:
                out.append(("ok", "The barrier does not drift between the two halves of the last {} iterations "
                                  "({:+.2f} +- {:.2f} kcal/mol).".format(window, kcal, drift["se"] / KCAL)))
            else:
                out.append(("warning", "The barrier drifts between the two halves of the last {} iterations "
                                       "({:+.2f} +- {:.2f} kcal/mol): average later iterations or run longer.".format(
                                           window, kcal, drift["se"] / KCAL)))
    overlap = WindowOverlap(run)
    if overlap is not None:
        r = overlap["ratio"]
        if r.max() > 4:
            out.append(("warning", "Windows {}-{} are {:.1f} thermal widths apart (>4): no histogram overlap there. "
                                   "Mean forces are still valid, but a WHAM/MBAR cross-check would not be.".format(
                                       int(numpy.argmax(r)), int(numpy.argmax(r)) + 1, r.max())))
        else:
            out.append(("ok", "Neighbouring windows overlap (largest spacing {:.1f} thermal widths).".format(r.max())))
    for i, step in enumerate(run.header.get("endpointWarnings", [])): out.append(("warning", step))
    return out


def DefaultWindow(run, count=20):
    """(first, last) iterations of the default averaging window: the last `count` profiles."""
    iterations, S, A = run.ProfileMatrix()
    if len(iterations) == 0: return None, None
    return int(iterations[max(0, len(iterations) - count)]), int(iterations[-1])


def Report(run, first=None, last=None, repeats=500, unit="kcal/mol"):
    """A text report of the run (default window: the last 20 profiles)."""
    if first is None and last is None: first, last = DefaultWindow(run)
    scale = KCAL if unit == "kcal/mol" else 1.0
    lines = ["FENEB run: {}".format(run.name), "Iterations: {} ({}..{})".format(len(run), run.iterations[0], run.iterations[-1]) if len(run) else "No iterations"]
    h = run.header
    for key in ("optimizer", "tangent", "bandScheme", "forceMetric", "temperature", "seed", "numberOfImages"):
        if key in h and h[key] is not None: lines.append("{}: {}".format(key, h[key]))
    if run.converged is not None: lines.append("Converged: {}".format(run.converged))
    lines.append("")
    for level, text in ConvergenceDiagnostics(run):
        lines.append("[{}] {}".format({"ok": " ok ", "warning": "warn", "problem": "FAIL"}[level], text))
    stats = ProfileStatistics(run, first, last, repeats=repeats)
    if stats is not None:
        b, r = stats["barrier"], stats["reaction"]
        lines += ["", "Free-energy profile averaged over iterations {}..{} ({} profiles, autocorrelation time {:.1f}, "
                      "~{:.0f} independent)".format(stats["iterations"][0], stats["iterations"][-1],
                                                    len(stats["iterations"]), stats["tau"], stats["effectiveSamples"]),
                  "Barrier ({}): {:.2f}  SE {:.2f}  95% [{:.2f}, {:.2f}]  at image {}".format(
                      unit, b["mean"] / scale, b["se"] / scale, b["low"] / scale, b["high"] / scale, stats["barrierImage"]),
                  "End-point difference A(last)-A(first) ({}): {:.2f}  SE {:.2f}  95% [{:.2f}, {:.2f}]".format(
                      unit, r["mean"] / scale, r["se"] / scale, r["low"] / scale, r["high"] / scale), ""]
        lines.append("{:>5s} {:>10s} {:>10s} {:>10s}".format("image", "s", "A", "SE"))
        for i in range(len(stats["A"])):
            lines.append("{:5d} {:10.4f} {:10.3f} {:10.3f}".format(i, stats["s"][i], stats["A"][i] / scale, stats["ASE"][i] / scale))
    return "\n".join(lines)


def WriteProfileCSV(path, stats, unit="kcal/mol"):
    scale = KCAL if unit == "kcal/mol" else 1.0
    with open(path, "w") as stream:
        stream.write("image,s,A_{0},SE_{0},low95_{0},high95_{0},SD_{0}\n".format(unit.replace("/", "_per_")))
        for i in range(len(stats["A"])):
            stream.write("{},{:.6f},{:.5f},{:.5f},{:.5f},{:.5f},{:.5f}\n".format(
                i, stats["s"][i], stats["A"][i] / scale, stats["ASE"][i] / scale, stats["ALow"][i] / scale,
                stats["AHigh"][i] / scale, stats["AStd"][i] / scale))


def CompareRuns(runs, first=None, last=None):
    """Replica comparison: barrier of each run and their mean/SD (kJ/mol)."""
    rows = []
    for run in runs:
        stats = ProfileStatistics(run, first, last, repeats=200)
        if stats is not None:
            rows.append((run.name, stats["barrier"]["mean"], stats["barrier"]["se"], stats["reaction"]["mean"]))
    if not rows: return None
    barriers = numpy.array([ r[1] for r in rows ])
    return { "rows": rows, "mean": float(barriers.mean()), "sd": float(barriers.std(ddof=1)) if len(rows) > 1 else float("nan") }


# ---------------------------------------------------------------------------
# . Structures of the images (the .ptGeo trajectories written next to the history)
# ---------------------------------------------------------------------------
def _NaturalKey(name):
    import re
    return [ int(t) if t.isdigit() else t for t in re.split(r"(\d+)", name) ]


def TrajectoryFolders(runFolder):
    """What structures a run folder holds: {"band": path or None, "windows": {image: path}, "iterations": {image: [paths]}}.

    band.ptGeo has one frame per image (the geometry after the last sampling);
    data_collection_traj/window<N>.ptGeo is the last production trajectory of image N (every
    ptGeoFrequency steps); data_collection_traj/iterations/window<N>_iter_<K>.ptGeo exist only if
    "keep a numbered copy every iteration" was on.
    """
    import re
    result = { "band": None, "windows": {}, "iterations": {} }
    band = os.path.join(runFolder, "band.ptGeo")
    if os.path.isdir(band): result["band"] = band
    base = os.path.join(runFolder, "data_collection_traj")
    if os.path.isdir(base):
        for name in os.listdir(base):
            m = re.match(r"window(\d+)\.ptGeo$", name)
            if m and os.path.isdir(os.path.join(base, name)): result["windows"][int(m.group(1))] = os.path.join(base, name)
        iterations = os.path.join(base, "iterations")
        if os.path.isdir(iterations):
            for name in sorted(os.listdir(iterations), key=_NaturalKey):
                m = re.match(r"window(\d+)_iter_(\d+)\.ptGeo$", name)
                if m: result["iterations"].setdefault(int(m.group(1)), []).append(os.path.join(iterations, name))
    return result


def ReadFrames(folder, stride=1):
    """The frames of a pDynamo .ptGeo folder as a (n, atoms, 3) float32 array (Angstrom), in frame order."""
    frames = []
    names = sorted([ f for f in os.listdir(folder) if f.endswith(".pkl") ], key=_NaturalKey)
    from pCore import Unpickle
    for name in names[::max(1, int(stride))]:
        coordinates3 = Unpickle(os.path.join(folder, name))
        frames.append(numpy.array(list(coordinates3), dtype=numpy.float32).reshape(-1, 3))
    if not frames: raise ValueError("No frames in {}.".format(folder))
    if len({len(f) for f in frames}) != 1: raise ValueError("The frames of {} have different numbers of atoms.".format(folder))
    return numpy.stack(frames)


def ImageStructures(runFolder, images, source="band", stride=1):
    """Structures of the given images (sorted), as (frames, labels).

    source "band": one frame per image, from band.ptGeo (the path);
    source "window": the whole sampling trajectory of every image (every `stride`-th frame), concatenated in image order;
    source "windows_last": only the last frame of each image's sampling trajectory.
    """
    folders = TrajectoryFolders(runFolder)
    images = sorted(set(int(i) for i in images))
    if source == "band":
        if folders["band"] is None: raise FileNotFoundError("{} has no band.ptGeo.".format(runFolder))
        all_frames = ReadFrames(folders["band"])
        missing = [ i for i in images if i >= len(all_frames) ]
        if missing: raise ValueError("band.ptGeo has {} frames; no image {}.".format(len(all_frames), missing[0]))
        return all_frames[images], [ "image {}".format(i) for i in images ]
    chunks, labels = [], []
    for i in images:
        if i not in folders["windows"]:
            raise FileNotFoundError("No data_collection_traj/window{}.ptGeo in {} (was the geometry trajectory written?).".format(i, runFolder))
        frames = ReadFrames(folders["windows"][i], stride if source == "window" else 1)
        if source == "windows_last": frames = frames[-1:]
        chunks.append(frames); labels += [ "image {}".format(i) ] * len(frames)
    return numpy.concatenate(chunks), labels
