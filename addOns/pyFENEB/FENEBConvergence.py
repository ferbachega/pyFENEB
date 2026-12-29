"""Convergence criterion and quality checks for FENEB runs (text-mode core; no GUI, numpy only).

Two separate questions are answered:

  STOPPING RULE (is the result stable?), on the last W iterations (window), for x = barrier and x = dA
  (barrier B_t = max_i A_i - A_0, reaction free energy dA_t = A_{M-1} - A_0, A_i from the integrated mean forces):
    C1  no slow fluctuations   R = SD / s_d <= rMax           s_d = sqrt( sum (x_k - x_{k-1})^2 / (2 (W - 1)) )
    C2  no trend               |drift| = |10 b| <= driftMax    b = least-squares slope (per iteration)
    C3  precision              eps = SD / sqrt(W) * max(1, R) <= epsMax
  The run is converged at the first iteration t >= W where all conditions hold for both quantities.

  QUALITY (is the result right?), on the same window. Every limit is expressed in the natural units of the
  run, so it adapts to the system (temperature, force constant, number of restrained coordinates, sampling):
    kT                   thermal energy (kcal/mol) at the run temperature
    sigma                thermal width of a window, sqrt(kT / 2k) per coordinate (E = k (xi - z)^2)
    s_d                  the noise measured in the run itself
    Q1  end points       depth of the deepest point of the profile below an end point (kT, significance-corrected)
    Q2  noise source     s_d of the barrier / the standard error expected from one iteration's sampling (information)
    Q3  TS resolution    largest step between images (kT); interpolated peak above the top image (kT);
                         wandering of the top image (images)
    Q4  spacing          neighbour distance in thermal widths; longest / shortest segment; largest turn (fold)
    Q5  path stability   shift of the image centres between the two halves of the window (thermal widths);
                         relative change of the band length
    C1p profile noise    fraction of images with R > rMax and a slow fluctuation sqrt(SD^2 - s_d^2) > epsMax (information)
  Configuration items (not measured): P1 image alignment, P2 production per iteration.

Limits are read from FENEBConvergence_limits.json (next to this file, or the file named by the environment
variable FENEB_CONVERGENCE_LIMITS); its "calibration" label is written into every report. Built-in values
are used when the file is absent.

Command line:
    python3 -m addOns.pyFENEB.FENEBConvergence <run folder | feneb_history.jsonl> [--preset NAME]
            [--window W] [--rmax R] [--drift D] [--eps E] [--limits file.json] [--out folder]
writes, in <run folder>/convergence (or --out):
    convergence_report.txt    the verdict, every condition and quality check with value, limit and pass/fail
    convergence_series.dat    per iteration: B, dA, and (from iteration W on) R, drift, eps of both and the pass flags
    convergence_profile.dat   window-mean profile: s, A, SD of A, step to the next image, R of the image
    convergence_summary.json  everything above, machine-readable (read by the EasyHybrid analysis window)
"""
import copy
import json
import math
import os
import sys

import numpy

from . import FENEBAnalysis as FA

KCAL = FA.KCAL
_R_GAS = 8.314462618e-3          # . kJ mol^-1 K^-1

# ---------------------------------------------------------------------------
# . Limits (built-in defaults; FENEBConvergence_limits.json overrides them)
# ---------------------------------------------------------------------------
CALIBRATION = "built-in 2026-12-28 v2 (C1-C3: 160 runs, 9 systems; Q1-Q5: 230 stops, 320 runs)"
PRESETS = {
    "standard":    {"window": 30, "rMax": 1.5,  "driftMax": 0.5, "epsMax": 0.5},
    "exploratory": {"window": 30, "rMax": 1.5,  "driftMax": 0.5, "epsMax": 1.0},
    "reference":   {"window": 40, "rMax": 1.5,  "driftMax": 0.5, "epsMax": 0.25},
    "simplified":  {"window": 30, "rMax": None, "driftMax": 0.5, "epsMax": 0.5},
}
QUALITY_LIMITS = {
    "endDepth":     0.5,    # . Q1  kT
        "minProduction": 2.5,   # . P2  ps
    "step":         4.0,    # . Q3a kT
    "peakGain":     0.5,    # . Q3b kT
    "tsSpread":     2.0,    # . Q3c images
    "overlap":      6.0,    # . Q4a thermal widths
    "segmentRatio": 5.0,    # . Q4b dimensionless
    "turn":         90.0,   # . Q4c degrees
    "pathShift":    3.0,    # . Q5a thermal widths
    "lengthChange": 0.05,   # . Q5b relative
}
DEFAULT_PRESET = "standard"
LIMITS_FILE = "FENEBConvergence_limits.json"
LIMITS_SOURCE = None


def LoadLimits(path=None):
    """Read presets, quality limits and the calibration label from a JSON file (see LIMITS_FILE). Missing keys
    keep their built-in values. Returns the path read, or None."""
    global CALIBRATION, LIMITS_SOURCE
    path = path or os.environ.get("FENEB_CONVERGENCE_LIMITS") or os.path.join(os.path.dirname(os.path.abspath(__file__)), LIMITS_FILE)
    if not os.path.isfile(path): return None
    data = json.load(open(path))
    for name, values in data.get("presets", {}).items():
        PRESETS.setdefault(name, dict(PRESETS[DEFAULT_PRESET])).update(values)
        if "description" in values or "short" in values:
            PRESET_DESCRIPTIONS[name] = (values.get("short", name), values.get("description", values.get("short", name)))
    QUALITY_LIMITS.update(data.get("quality", {}))
    CALIBRATION = data.get("calibration", CALIBRATION)
    LIMITS_SOURCE = path
    return path


# . one-line and long descriptions of the presets (used by the text report and by the EasyHybrid window)
PRESET_DESCRIPTIONS = {
    "standard": ("Default: 6 conditions (R, drift, eps for the barrier and dA), W = 30, eps <= 0.5 kcal/mol.",
                 "Recommended for production results. Window of 30 iterations; for the barrier and for dA: R <= 1.5 "
                 "(no slow waves), |drift| <= 0.5 kcal/mol per 10 iterations (no trend) and eps <= 0.5 kcal/mol "
                 "(precision of the mean). In the calibration (160 runs) 7 of 117 stops (1 of 74 with aligned images) were off by more than 1 kcal/mol."),
    "simplified": ("4 conditions: drift and eps only (no R test), W = 30. Stops a few iterations earlier.",
                   "As standard, without the R test (R and drift both detect a band that still moves, so they overlap). "
                   "Stops a few iterations earlier, with slightly more bad stops in the calibration."),
    "exploratory": ("Looser precision (eps <= 1.0 kcal/mol), W = 30: quick screening, not final numbers.",
                    "As standard with eps <= 1.0 kcal/mol: accepts a less precise mean. Use it to screen settings or "
                    "compare paths, not for the numbers you publish."),
    "reference": ("Strict: W = 40 and eps <= 0.25 kcal/mol, for benchmark-quality values.",
                  "Longer window (40 iterations) and eps <= 0.25 kcal/mol: for reference values and method comparisons. "
                  "Needs longer runs (at least ~50 iterations)."),
    "custom": ("Your own window and limits (starts from standard).",
               "The window and the limits given explicitly (command-line options or the fields of the analysis window); "
               "the values not given are those of the standard preset. Not calibrated: report the values used."),
}

# . what each test means (tooltips and report); the limit names are replaced by their values by the callers
TEST_DESCRIPTIONS = {
    "C1": ("C1: no slow waves. R = SD / s_d, the total scatter of the window divided by the scatter between consecutive "
           "iterations. R ~ 1: the values only fluctuate; R > 1: they drift or oscillate slowly (the band still moves). "
           "Passes when R <= rMax."),
    "C2": ("C2: no trend. |drift| = |10 x slope| of a straight line fitted to the window, in kcal/mol per 10 iterations. "
           "Passes when |drift| <= driftMax."),
    "C3": ("C3: precision. eps = SD / sqrt(W) x max(1, R), the uncertainty of the window mean (correlated values count "
           "as fewer samples). Passes when eps <= epsMax. The reported value is mean +- eps."),
    "P1": ("P1: image alignment (alignImages). Must be on when no atom is fixed (vacuum, free solutes): without it the "
           "profiles are biased (ALAD in vacuum: 5.0 instead of 8.1 kcal/mol). n/a: not recorded in the run header."),
    "P2": ("P2: production per image and iteration (production steps x time step). The criterion was calibrated with "
           ">= {minProduction} ps; Q2 tells whether it is enough for this system."),
    "Q1": ("Q1: end points at free-energy minima. Depth of the lowest point of the profile below each end point "
           "(between the end point and the top), minus twice its uncertainty, in kT. 0: the end point is the minimum. "
           "A positive value means the reactant or product well is elsewhere: dA and the barrier are measured from a "
           "wrong reference (re-optimise the end points or free them). Passes when <= {endDepth} kT."),
    "Q2": ("Q2: source of the noise (information, not a test). The iteration-to-iteration noise of the barrier (s_d) "
           "divided by the standard error expected from the sampling of one iteration (block standard errors of the mean "
           "forces, integrated along the band). ~1: the noise is sampling noise, and longer MD per iteration would reduce "
           "it. >> 1: the noise comes from the band moving between iterations; longer MD does not help, more iterations "
           "do (very large values, > 10: rotation or translation not removed, check the alignment). In the calibration "
           "campaign 4x longer production did not lower s_d. Whether each iteration is long enough to relax is not "
           "measured yet (it needs the mean forces of the two halves of the production, not recorded)."),
    "Q3a": ("Q3a: transition-state resolution. Largest |A(i+1) - A(i)| of the window-mean profile, in kT. A large step "
            "(square plateau or spike) means too few images near the top. Passes when <= {step} kT."),
    "Q3b": ("Q3b: unresolved peak. Height of the parabola through the top image and its neighbours above the top image, "
            "in kT: the part of the barrier between images. Passes when <= {peakGain} kT."),
    "Q3c": ("Q3c: stability of the top. Standard deviation (in images) of the index of the highest image over the window. "
            "Large: the maximum jumps between images (flat or poorly resolved top). Passes when <= {tsSpread}."),
    "Q4a": ("Q4a: window overlap. Largest distance between neighbouring images in thermal widths sigma = sqrt(kT/2k) "
            "(depends on the force constant and the temperature). > 4: the sampled distributions do not overlap and "
            "the integration of the mean force between them is coarse. Passes when <= {overlap}."),
    "Q4b": ("Q4b: uniformity. Longest / shortest segment of the band. 1 for even spacing; adaptive spacing allows up "
            "to ~4. Larger: images piled up or a collapsed segment. Passes when <= {segmentRatio}."),
    "Q4c": ("Q4c: folds. Largest angle between consecutive segments (in the coordinates scaled by the thermal widths), "
            "degrees. > 90: the band goes back on itself (zig-zag or fold). Passes when <= {turn} degrees."),
    "Q5a": ("Q5a: path stability. RMS shift of the image centres between the first and the second half of the window, "
            "in thermal widths. Large: the band still slides through the coordinate space even if the profile looks "
            "stable. Passes when <= {pathShift}."),
    "Q5b": ("Q5b: band length. Relative change of the band length between the halves of the window. Passes when "
            "<= {lengthChange}."),
    "C1p": ("C1p: profile noise. Fraction of images whose free energy A(i) still has a slow component larger than the "
            "precision target: R > rMax (as in C1) and sqrt(SD^2 - s_d^2) > epsMax (the part of the scatter that is not "
            "iteration-to-iteration noise). A part of the profile that still moves while the barrier and dA "
            "look stable. Information, not a test: in the calibration it did not separate good from bad results "
            "(the images move a little after the stop without changing the barrier)."),
    "N": ("Iterations needed: the window length that would give eps = epsMax with the noise measured here, "
          "(s_d max(1,R) / epsMax)^2. Information, not a test: it shows how much this system costs to converge."),
}
QUANTITIES = (("barrier", "Barrier"), ("dA", "Reaction free energy (dA)"))
QUALITY_GROUPS = (("Q1", "End points"), ("Q3", "TS resolution"), ("Q4", "Spacing"), ("Q5", "Path"))

DEFINITIONS = """Definitions
  t          iteration index
  x_t        monitored quantity at iteration t: the barrier (max_i A_i - A_0) or dA (A_{M-1} - A_0), kcal/mol
  A_i, M     free energy of image i (integrated mean force along the band); M = number of images
  W          window: the last W iterations x_{t-W+1} .. x_t
  mean       window mean of x (the reported value)
  SD         sample standard deviation of x in the window
  s_d        iteration-to-iteration noise (von Neumann): sqrt( sum (x_k - x_{k-1})^2 / (2 (W - 1)) );
             s_d ~ SD when x only fluctuates around a constant; a trend or a slow wave raises SD, not s_d
  R          SD / s_d (dimensionless). ~1: noise only; > 1: drift or slow, correlated fluctuations
  drift      10 x least-squares slope of x in the window (kcal/mol per 10 iterations)
  eps        uncertainty of the window mean: SD / sqrt(W) x max(1, R) (correlated values count as fewer samples)
  C1..C3     R <= rMax; |drift| <= driftMax; eps <= epsMax (each for the barrier and for dA): the stopping rule
  kT         thermal energy at the run temperature (0.596 kcal/mol at 300 K): the unit of the energy limits Q1, Q3
  sigma      thermal width of a window, sqrt(kT / 2k) per coordinate (k: restraint force constant, E = k (xi - z)^2);
             the unit of the geometric limits Q4a, Q5a (0.035 A for k = 1046 kJ/mol/A^2 at 300 K)
  Q1..Q5     quality checks (end points, sampling, TS resolution, spacing, path stability); C1p: R of every image
  P1, P2     configuration (alignment, production per iteration)
  N          iterations needed for eps = epsMax with the measured noise (information)

In plain words: the band is like a rope settling into a valley; every iteration gives a noisy reading of the
barrier and of dA. The run is converged when, in the last W readings, (C2) there is no trend, (C1) there are no
slow waves (the total scatter is not larger than the scatter between consecutive readings), and (C3) the
average is precise enough. That certifies that the run is stable, not that it is right: the quality checks ask
whether the rope ends in the valleys (Q1), whether each reading is long enough (Q2), whether there are enough
images over the pass (Q3), whether they are well spread (Q4) and whether the rope itself has stopped moving (Q5).
Their limits are in kT and in thermal widths, so a large system, a stiff restraint or a long band get limits
that fit them. The force (atom_rms) has a floor that depends on the number of restrained atoms and on the force
constant; it is reported as a diagnostic only."""


# ---------------------------------------------------------------------------
# . Series, scale and window statistics
# ---------------------------------------------------------------------------
def _ProfileRecords(run):
    """Indices of the records that have a free-energy profile (the rows of ProfileMatrix)."""
    return [k for k, p in enumerate(run.profiles) if p is not None]


def Series(run):
    """(iterations, barrier, dA, S, A): A in kcal/mol relative to image 0, for the iterations that have a profile."""
    iterations, S, A = run.ProfileMatrix()
    if len(iterations) == 0:
        return iterations, numpy.zeros(0), numpy.zeros(0), S, A
    A = A / KCAL
    A = A - A[:, :1]
    return iterations, A.max(axis=1), A[:, -1], S, A


def Scale(run):
    """Natural units of the run: kT (kcal/mol), thermal widths sigma (per coordinate), and the sizes."""
    h = run.header
    T = float(h.get("temperature") or 300.0)
    kT = _R_GAS * T / KCAL
    k = h.get("forceConstants")
    sigma = None
    if k is not None:
        k = numpy.array(k, dtype=float)
        if (k > 0).all(): sigma = numpy.sqrt(_R_GAS * T / (2.0 * k))
    return {"temperature": T, "kT": kT, "sigma": sigma, "sigmaMean": None if sigma is None else float(sigma.mean()),
            "forceConstant": None if k is None else float(numpy.mean(k)), "dimension": h.get("dimension"),
            "images": h.get("numberOfImages"), "periods": h.get("periods")}


def WindowStatistics(x):
    """Statistics of one window (array of W values)."""
    x = numpy.asarray(x, dtype=float); W = len(x)
    mean = float(x.mean()); sd = float(x.std(ddof=1)) if W > 1 else 0.0
    s_d = float(math.sqrt(numpy.mean(numpy.diff(x) ** 2) / 2.0)) if W > 1 else 0.0
    R = sd / s_d if s_d > 0 else (1.0 if sd == 0 else float("inf"))
    slope = float(numpy.polyfit(numpy.arange(W), x, 1)[0]) if W > 2 else 0.0
    eps = sd / math.sqrt(W) * max(1.0, R)
    return {"mean": mean, "sd": sd, "s_d": s_d, "R": R, "drift": 10.0 * slope, "eps": eps}


def _Checks(stats, settings):
    """(name, value, threshold, passed) for C1-C3 of one quantity; C1 is skipped when rMax is None."""
    out = []
    if settings.get("rMax") is not None:
        out.append(("C1", stats["R"], settings["rMax"], stats["R"] <= settings["rMax"]))
    out.append(("C2", abs(stats["drift"]), settings["driftMax"], abs(stats["drift"]) <= settings["driftMax"]))
    out.append(("C3", stats["eps"], settings["epsMax"], stats["eps"] <= settings["epsMax"]))
    return out


_RULE_KEYS = ("window", "rMax", "driftMax", "epsMax", "minimumIteration")


def Settings(preset=DEFAULT_PRESET, **overrides):
    base = PRESETS.get(preset, PRESETS[DEFAULT_PRESET])
    settings = dict(base); settings["preset"] = preset
    for key, value in overrides.items():
        if key in QUALITY_LIMITS: continue
        if value is not None or key == "rMax": settings[key] = value
    settings.setdefault("minimumIteration", settings["window"])
    settings["quality"] = dict(QUALITY_LIMITS)
    settings["quality"].update({k: v for k, v in overrides.items() if k in QUALITY_LIMITS and v is not None})
    return settings


# ---------------------------------------------------------------------------
# . Evaluation
# ---------------------------------------------------------------------------
def Evaluate(run, preset=DEFAULT_PRESET, at=None, **overrides):
    """Evaluate the criterion along the run. `at` = index in the profile series whose window is shown as "current"
    (default: the last one). Returns a dict (see WriteFiles for its use)."""
    settings = Settings(preset, **{k: v for k, v in overrides.items() if k in _RULE_KEYS or k in QUALITY_LIMITS})
    W = settings["window"]
    iterations, B, dA, S, A = Series(run)
    scale = Scale(run)
    n = len(iterations)
    result = {"run": run.name, "settings": settings, "calibration": CALIBRATION, "limitsFile": LIMITS_SOURCE,
              "scale": scale, "numberOfProfiles": n,
              "iterations": iterations.tolist(), "barrier": B.tolist(), "dA": dA.tolist(), "rows": []}
    result["prerequisites"] = Prerequisites(run, settings)
    if n < W:
        result.update(status="insufficient", message="Only {} profiles; the criterion needs a window of {} iterations "
                      "(plus the initial relaxation, about 10 iterations).".format(n, W), stop=None, current=None,
                      quality=[], stopQuality=[])
        return result
    stop = None
    for k in range(W, n + 1):
        if k < settings["minimumIteration"]: continue
        row = {"iteration": int(iterations[k - 1]), "index": k - 1}
        ok = True
        for key, _ in QUANTITIES:
            x = B if key == "barrier" else dA
            st = WindowStatistics(x[k - W:k]); checks = _Checks(st, settings)
            row[key] = st; row[key + "Checks"] = checks
            ok = ok and all(c[3] for c in checks)
        row["passed"] = ok
        result["rows"].append(row)
        if ok and stop is None: stop = row
    current = result["rows"][-1] if at is None else next((r for r in result["rows"] if r["index"] == at), result["rows"][-1])
    result["stop"], result["current"] = stop, current
    last = current["index"] + 1
    window = Window(run, last - W, last)
    meanProfile = window["A"].mean(axis=0); sdProfile = window["A"].std(axis=0, ddof=1)
    imageR = [WindowStatistics(window["A"][:, i])["R"] for i in range(window["A"].shape[1])]
    result["profile"] = {"s": window["S"].mean(axis=0).tolist(), "A": meanProfile.tolist(), "sd": sdProfile.tolist(),
                         "step": numpy.abs(numpy.diff(meanProfile)).tolist(), "R": imageR}
    result["quality"] = Quality(window, settings, scale, current)
    result["stopQuality"] = Quality(Window(run, stop["index"] + 1 - W, stop["index"] + 1), settings, scale, stop) \
        if stop is not None and stop is not current else (result["quality"] if stop is not None else [])
    result["diagnostics"] = Diagnostics(run, int(iterations[last - W]), int(iterations[last - 1]))
    if stop is None:
        result["status"] = "not converged"
        result["message"] = "No window of {} iterations satisfies all conditions yet.".format(W)
    elif current["passed"]:
        result["status"] = "converged"
        result["message"] = "Converged at iteration {} (first passing window); the current window also passes.".format(stop["iteration"])
    else:
        result["status"] = "converged earlier"
        result["message"] = ("The criterion was first met at iteration {}, but the current window fails: "
                             "the profile moved again (check the quality checks).").format(stop["iteration"])
    failed = [q["name"] for q in result["quality"] if q["passed"] is False]
    result["qualityVerdict"] = "all quality checks pass" if not failed else "quality warnings: " + ", ".join(failed)
    result["radar"] = RadarAxes(result)
    return result


def Window(run, first, last):
    """Data of the profile rows first..last-1: A (kcal/mol, A_0 = 0), S, image centres Z (or None), the recorded
    sampling noise and the band length."""
    _it, S, A = run.ProfileMatrix()
    records = _ProfileRecords(run)[first:last]
    A = A[first:last] / KCAL; A = A - A[:, :1]
    Z = [run.images[k] for k in records]
    Z = numpy.array(Z) if all(z is not None for z in Z) and len({numpy.shape(z) for z in Z}) == 1 else None
    return {"A": A, "S": S[first:last], "Z": Z, "noise": run.noise[records], "length": run.bandLength[records],
            "iterations": run.iterations[records]}


def _Diff(a, b, periods):
    d = a - b
    if periods is not None:
        p = numpy.array([(x or 0.0) for x in periods], dtype=float)
        if len(p) == d.shape[-1]:
            mask = p > 0
            d[..., mask] -= p[mask] * numpy.round(d[..., mask] / p[mask])
    return d


def _Item(name, label, value, limit, unit, text, info=False):
    passed = None if (value is None or info or limit is None) else bool(value <= limit + 1e-12)
    return {"name": name, "label": label, "value": None if value is None else float(value),
            "threshold": None if limit is None else float(limit), "unit": unit, "passed": passed, "text": text,
            "info": bool(info)}


def Quality(window, settings, scale, row=None):
    """Q1-Q5 and C1p on one window (see the module documentation). Returns a list of items
    {name, label, value, threshold, unit, passed (None = not available), text}."""
    q = settings["quality"]; kT = scale["kT"]; sigma = scale["sigma"]
    A, S, Z = window["A"], window["S"], window["Z"]
    W, M = A.shape
    out = []
    mean = A.mean(axis=0); s = S.mean(axis=0)
    top = int(numpy.argmax(mean[1:-1])) + 1 if M > 2 else 0

    # . Q1: deepest point below each end point, on the reactant and product sides of the top
    def depth(end, segment):
        j = int(segment[numpy.argmin(mean[segment])])
        if j == end: return 0.0, 0.0, j
        st = WindowStatistics(A[:, end] - A[:, j])
        return max(0.0, st["mean"] - 2.0 * st["eps"]) / kT, st["mean"], j
    left, lraw, lj = depth(0, numpy.arange(0, top + 1))
    right, rraw, rj = depth(M - 1, numpy.arange(top, M))
    out.append(_Item("Q1", "End points at minima", max(left, right), q["endDepth"], "kT",
                     "reactant end {:.2f} kcal/mol above image {} ({:.2f} kT significant); product end {:.2f} kcal/mol above "
                     "image {} ({:.2f} kT)".format(lraw, lj, left, rraw, rj, right)))

    # . Q2: observed iteration noise of the barrier / expected single-iteration standard error
    noise = window["noise"]; noise = noise[numpy.isfinite(noise)]
    if len(noise) and top > 0:
        ds = numpy.diff(s)[:top]                                  # . segments up to the top
        c = numpy.zeros(top + 1); c[:-1] += 0.5 * ds; c[1:] += 0.5 * ds
        expected = float(numpy.mean(noise)) * math.sqrt(float((c ** 2).sum())) / KCAL
        sd = WindowStatistics(A[:, top])["s_d"]
        ratio = sd / expected if expected > 0 else None
        source = ("sampling noise (longer MD per iteration would lower it)" if ratio is not None and ratio < 1.5 else
                  "band motion between iterations (more iterations, not longer MD)" if ratio is not None and ratio <= 10 else
                  "very large: rotation/translation not removed? check the alignment")
        out.append(_Item("Q2", "Noise source (s_d / sampling SE)", ratio, None, "",
                         "s_d(barrier) = {:.3f} kcal/mol, expected from one iteration's sampling {:.3f} kcal/mol: {}".format(sd, expected, source), info=True))
    else:
        out.append(_Item("Q2", "Noise source (s_d / sampling SE)", None, None, "", "sampling noise not recorded", info=True))

    # . Q3: TS resolution
    steps = numpy.abs(numpy.diff(mean))
    j = int(numpy.argmax(steps)) if len(steps) else 0
    out.append(_Item("Q3a", "Largest step between images", float(steps.max()) / kT if len(steps) else 0.0, q["step"], "kT",
                     "{:.2f} kcal/mol between images {} and {}".format(float(steps.max()) if len(steps) else 0.0, j, j + 1)))
    gain = 0.0
    if 0 < top < M - 1:
        x = s[top - 1:top + 2]; y = mean[top - 1:top + 2]
        if numpy.all(numpy.diff(x) > 0):
            a, b, c0 = numpy.polyfit(x, y, 2)
            if a < 0:
                xv = -b / (2 * a)
                if x[0] <= xv <= x[2]: gain = float(c0 - b * b / (4 * a) - mean[top])
    out.append(_Item("Q3b", "Peak between images", gain / kT, q["peakGain"], "kT",
                     "interpolated top {:.2f} kcal/mol above image {}".format(gain, top)))
    tops = numpy.argmax(A[:, 1:-1], axis=1) + 1 if M > 2 else numpy.zeros(W)
    spread = float(numpy.std(tops))
    out.append(_Item("Q3c", "Top image stability", spread, q["tsSpread"], "images",
                     "highest image {} (range {}-{} over the window)".format(top, int(tops.min()), int(tops.max()))))

    # . Q4 and Q5: geometry (needs the image centres)
    if Z is not None and Z.ndim == 3 and Z.shape[1] == M:
        periods = scale["periods"]
        zbar = Z[0] + _Diff(Z, Z[0][None], periods).mean(axis=0)
        seg = _Diff(zbar[1:], zbar[:-1], periods)
        lengths = numpy.sqrt((seg ** 2).sum(axis=1))
        if sigma is not None and len(sigma) == seg.shape[1]:
            scaled = seg / sigma
            d = numpy.sqrt((scaled ** 2).sum(axis=1)); jd = int(numpy.argmax(d))
            out.append(_Item("Q4a", "Window overlap", float(d.max()), q["overlap"], "sigma",
                             "neighbours {}-{} are {:.1f} thermal widths apart (sigma = {:.4f})".format(jd, jd + 1, d.max(), scale["sigmaMean"])))
        else:
            scaled = seg
            out.append(_Item("Q4a", "Window overlap", None, q["overlap"], "sigma", "force constants not recorded"))
        ratio = float(lengths.max() / lengths.min()) if lengths.min() > 0 else float("inf")
        out.append(_Item("Q4b", "Segment ratio", ratio, q["segmentRatio"], "",
                         "segments {:.4f}-{:.4f} (longest {} , shortest {})".format(lengths.min(), lengths.max(),
                                                                                  int(numpy.argmax(lengths)), int(numpy.argmin(lengths)))))
        norms = numpy.linalg.norm(scaled, axis=1)
        cosines = (scaled[1:] * scaled[:-1]).sum(axis=1) / numpy.maximum(norms[1:] * norms[:-1], 1e-300)
        angles = numpy.degrees(numpy.arccos(numpy.clip(cosines, -1.0, 1.0)))
        ja = int(numpy.argmax(angles)) + 1 if len(angles) else 0
        out.append(_Item("Q4c", "Largest turn (folds)", float(angles.max()) if len(angles) else 0.0, q["turn"], "deg",
                         "{:.0f} degrees at image {}".format(float(angles.max()) if len(angles) else 0.0, ja)))
        h = W // 2
        if h >= 2:
            shift = _Diff(Z[h:].mean(axis=0), Z[:h].mean(axis=0), periods)[1:-1]
            if sigma is not None and len(sigma) == shift.shape[1]:
                rms = float(numpy.sqrt(((shift / sigma) ** 2).sum(axis=1).mean()))
                out.append(_Item("Q5a", "Path shift (window halves)", rms, q["pathShift"], "sigma",
                                 "RMS shift of the image centres {:.2f} thermal widths".format(rms)))
            else:
                out.append(_Item("Q5a", "Path shift (window halves)", None, q["pathShift"], "sigma", "force constants not recorded"))
    else:
        for name, label, unit in (("Q4a", "Window overlap", "sigma"), ("Q4b", "Segment ratio", ""),
                                  ("Q4c", "Largest turn (folds)", "deg"), ("Q5a", "Path shift (window halves)", "sigma")):
            out.append(_Item(name, label, None, q.get({"Q4a": "overlap", "Q4b": "segmentRatio", "Q4c": "turn", "Q5a": "pathShift"}[name]),
                             unit, "image centres not recorded"))
    L = window["length"]; L = L[numpy.isfinite(L)]
    if len(L) >= 4:
        h = len(L) // 2
        change = abs(float(L[h:].mean() - L[:h].mean())) / float(L.mean())
        out.append(_Item("Q5b", "Band length change", change, q["lengthChange"], "",
                         "band length {:.3f} -> {:.3f} ({:+.1%})".format(L[:h].mean(), L[h:].mean(), (L[h:].mean() - L[:h].mean()) / L.mean())))
    else:
        out.append(_Item("Q5b", "Band length change", None, q["lengthChange"], "", "band length not recorded"))

    # . C1p: slow component of every image (image 0 is the reference, A = 0)
    stats = [WindowStatistics(A[:, i]) for i in range(1, M)]
    slow = numpy.array([math.sqrt(max(0.0, st["sd"] ** 2 - st["s_d"] ** 2)) for st in stats])
    rMax = settings.get("rMax") or PRESETS[DEFAULT_PRESET]["rMax"]
    moving = (slow > settings["epsMax"]) & (numpy.array([st["R"] for st in stats]) > rMax)
    frac = float(numpy.mean(moving)) if len(slow) else 0.0
    out.append(_Item("C1p", "Images still moving", frac, None, "",
                     "{} of {} images with R > {:g} and a slow component > {:g} kcal/mol (largest slow component {:.2f} at image {})".format(
                         int(moving.sum()), len(slow), rMax, settings["epsMax"],
                         float(slow.max()) if len(slow) else 0.0, int(numpy.argmax(slow)) + 1 if len(slow) else 0), info=True))
    # . information: iterations needed for eps = epsMax
    if row is not None:
        need = max(math.ceil((row[k]["s_d"] * max(1.0, row[k]["R"]) / settings["epsMax"]) ** 2) for k in ("barrier", "dA"))
        out.append(_Item("N", "Iterations needed for eps", need, None, "iterations",
                         "about {} iterations for eps = {:g} kcal/mol with the noise of this window".format(need, settings["epsMax"]), info=True))
    return out


def Prerequisites(run, settings):
    """Configuration items: P1 alignment, P2 production per iteration."""
    out = []
    h = run.header
    align = h.get("alignImages")
    out.append({"name": "P1", "label": "Image alignment", "value": None if align is None else bool(align),
                "passed": None if align is None else bool(align),
                "text": "not recorded in the history header (must be on when no atom is fixed)" if align is None else
                        ("on" if align else "off: correct only if atoms are fixed (the frame is then defined)")})
    prod, dt = h.get("productionSteps"), h.get("timeStep")
    limit = settings["quality"]["minProduction"]
    if prod is not None and dt is not None:
        ps = float(prod) * float(dt)
        out.append({"name": "P2", "label": "Production per image and iteration", "value": ps, "threshold": limit,
                    "passed": ps >= limit - 1e-9, "text": "{:.2f} ps (calibrated with >= {:g} ps)".format(ps, limit)})
    else:
        out.append({"name": "P2", "label": "Production per image and iteration", "value": None, "passed": None, "text": "not recorded"})
    return out


def Diagnostics(run, first, last):
    keep = (run.iterations >= first) & (run.iterations <= last)
    f = run.rmsForce[keep]
    metric = run.header.get("forceMetric") or "component_rms"
    factor = math.sqrt(3.0) if metric == "component_rms" else 1.0
    value = float(numpy.nanmean(f)) * factor / KCAL if numpy.isfinite(f).any() else None
    tol = run.forceTolerance
    tol = tol * factor / KCAL if tol is not None and tol > 0 else None
    return {"atom_rms": value, "forceTolerance": tol,
            "text": "atom_rms (mean over the window) = {} kcal/mol/A; diagnostic only (run tolerance {})".format(
                "n/a" if value is None else "{:.2f}".format(value), "off" if tol is None else "{:.2f}".format(tol))}


def RadarAxes(result):
    """One axis per test group: value / limit (1 = on the limit, <= 1 passes); the worst member of the group."""
    cur = result["current"]; axes = []
    labels = {"C1": "C1 R", "C2": "C2 drift", "C3": "C3 eps"}
    for name in ("C1", "C2", "C3"):
        members = [(v, l, ok, key) for key in ("barrier", "dA") for n, v, l, ok in cur[key + "Checks"] if n == name]
        if not members: continue
        v, l, ok, key = max(members, key=lambda m: m[0] / m[1] if m[1] else 0.0)
        axes.append({"name": "{} ({})".format(labels[name], "B" if key == "barrier" else "dA"), "value": float(v),
                     "threshold": float(l), "ratio": float(v) / float(l) if l else 0.0,
                     "passed": all(m[2] for m in members), "kind": "rule"})
    for group, label in QUALITY_GROUPS:
        members = [q for q in result["quality"] if q["name"].startswith(group) and q["passed"] is not None and q["threshold"]
                   and not (group == "C1" and q["name"] != "C1p")]
        if not members: continue
        worst = max(members, key=lambda q: q["value"] / q["threshold"])
        axes.append({"name": "{} {}".format(group, label), "value": worst["value"], "threshold": worst["threshold"],
                     "ratio": worst["value"] / worst["threshold"], "passed": all(q["passed"] for q in members),
                     "kind": "quality", "member": worst["name"]})
    return axes


# ---------------------------------------------------------------------------
# . Text output
# ---------------------------------------------------------------------------
def _yn(v):
    return "PASS" if v is True else ("FAIL" if v is False else " n/a")


def _fmt(v):
    return "n/a" if v is None else ("{:.3g}".format(v) if abs(v) < 1000 else "{:.0f}".format(v))


def ReportText(result):
    s = result["settings"]; sc = result["scale"]
    L = ["FENEB convergence report: {}".format(result["run"]),
         "Limits: {}{}".format(result["calibration"], "" if not result.get("limitsFile") else " (" + result["limitsFile"] + ")"),
         "Preset '{}': {}".format(s["preset"], PRESET_DESCRIPTIONS.get(s["preset"], ("", ""))[1]),
         "Preset: {}   window W = {}   R <= {}   |drift| <= {} kcal/mol per 10 it   eps <= {} kcal/mol".format(
             s["preset"], s["window"], "-" if s["rMax"] is None else s["rMax"], s["driftMax"], s["epsMax"]),
         "Natural units of this run: T = {:.1f} K, kT = {:.3f} kcal/mol, sigma = {} (k = {}), {} coordinates, {} images".format(
             sc["temperature"], sc["kT"], "n/a" if sc["sigmaMean"] is None else "{:.4f}".format(sc["sigmaMean"]),
             "n/a" if sc["forceConstant"] is None else "{:g}".format(sc["forceConstant"]), sc["dimension"], sc["images"]),
         "Profiles read: {}".format(result["numberOfProfiles"]), "",
         "STATUS: {}".format(result["status"].upper()), result["message"]]
    if result.get("qualityVerdict"): L.append("QUALITY (current window): " + result["qualityVerdict"])
    L.append("")
    if result.get("current") is None:
        L.append(DEFINITIONS); return "\n".join(L)
    for title, row in (("First passing window (stop)", result["stop"]), ("Current window", result["current"])):
        if row is None:
            L += [title + ": none", ""]; continue
        L.append("{}: iterations {}..{}".format(title, result["iterations"][row["index"] - s["window"] + 1], row["iteration"]))
        L.append("  {:<26s} {:>9s} {:>8s} {:>8s} {:>8s} {:>8s} {:>8s}".format("quantity", "mean", "eps", "SD", "s_d", "R", "drift"))
        for key, label in QUANTITIES:
            st = row[key]
            L.append("  {:<26s} {:9.2f} {:8.2f} {:8.2f} {:8.2f} {:8.2f} {:+8.2f}".format(label, st["mean"], st["eps"], st["sd"], st["s_d"], st["R"], st["drift"]))
        L.append("  {:<4s} {:<10s} {:>9s} {:>10s}  {}".format("test", "quantity", "value", "threshold", "result"))
        for key, label in QUANTITIES:
            for name, value, threshold, ok in row[key + "Checks"]:
                L.append("  {:<4s} {:<10s} {:9.3f} {:>10s}  {}".format(name, key, value, "<= {:g}".format(threshold), _yn(ok)))
        L.append("")
    if result["stop"] is not None:
        b, a = result["stop"]["barrier"], result["stop"]["dA"]
        L += ["RESULT (stop window): barrier = {:.2f} +- {:.2f} kcal/mol, dA = {:.2f} +- {:.2f} kcal/mol".format(b["mean"], b["eps"], a["mean"], a["eps"]), ""]
    for title, items in (("Quality checks (current window)", result["quality"]),
                         ("Quality checks (stop window)", result["stopQuality"] if result["stopQuality"] is not result["quality"] else None)):
        if not items: continue
        L.append(title)
        L.append("  {:<5s} {:<30s} {:>9s} {:>9s} {:<10s} {}".format("", "check", "value", "limit", "unit", ""))
        for q in items:
            L.append("  {} {:<4s} {:<30s} {:>9s} {:>9s} {:<10s} {}".format(_yn(q["passed"]) if not q.get("info") else "info",
                     q["name"], q["label"], _fmt(q["value"]), "" if q["threshold"] is None else "<= " + _fmt(q["threshold"]),
                     q["unit"], q["text"]))
        L.append("")
    L.append("Configuration")
    for p in result["prerequisites"]:
        L.append("  {} {:<4s} {:<42s} {}".format(_yn(p["passed"]), p["name"], p["label"], p["text"]))
    if any(q["passed"] is False for q in result["quality"]) or any(p["passed"] is False for p in result["prerequisites"]):
        L.append("  WARNING: a quality or configuration check fails; the values may be stable but biased.")
    L += ["", "Diagnostics", "  " + result["diagnostics"]["text"], "", DEFINITIONS]
    return "\n".join(L)


def WriteFiles(result, folder):
    os.makedirs(folder, exist_ok=True)
    paths = {}
    paths["report"] = os.path.join(folder, "convergence_report.txt")
    open(paths["report"], "w").write(ReportText(result) + "\n")
    paths["series"] = os.path.join(folder, "convergence_series.dat")
    W = result["settings"]["window"]
    with open(paths["series"], "w") as f:
        f.write("# FENEB convergence series ({}); energies in kcal/mol; window W = {}; limits: {}\n".format(result["run"], W, result["calibration"]))
        f.write("# iteration barrier dA | R_B drift_B eps_B | R_dA drift_dA eps_dA | pass (1/0; window ending here)\n")
        rows = {r["index"]: r for r in result["rows"]}
        for k, it in enumerate(result["iterations"]):
            line = "{:6d} {:9.3f} {:9.3f}".format(it, result["barrier"][k], result["dA"][k])
            r = rows.get(k)
            if r is not None:
                line += " {:7.3f} {:+8.3f} {:7.3f} {:7.3f} {:+8.3f} {:7.3f} {:2d}".format(
                    r["barrier"]["R"], r["barrier"]["drift"], r["barrier"]["eps"], r["dA"]["R"], r["dA"]["drift"], r["dA"]["eps"], int(r["passed"]))
            f.write(line + "\n")
    if result.get("profile"):
        paths["profile"] = os.path.join(folder, "convergence_profile.dat")
        p = result["profile"]
        with open(paths["profile"], "w") as f:
            f.write("# window-mean profile (current window); kcal/mol\n# image s A SD step_to_next R_image\n")
            for i in range(len(p["A"])):
                f.write("{:5d} {:10.4f} {:9.3f} {:8.3f} {} {:7.2f}\n".format(i, p["s"][i], p["A"][i], p["sd"][i],
                        "{:8.3f}".format(p["step"][i]) if i < len(p["step"]) else "       -", p["R"][i]))
    paths["summary"] = os.path.join(folder, "convergence_summary.json")
    slim = {k: v for k, v in result.items() if k != "rows"}
    json.dump(slim, open(paths["summary"], "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    return paths


def Analyse(path, out=None, preset=DEFAULT_PRESET, **overrides):
    run = FA.LoadRun(path)
    if os.path.isdir(path): run.name = os.path.basename(os.path.normpath(path)) or path
    result = Evaluate(run, preset, **overrides)
    folder = out or os.path.join(path if os.path.isdir(path) else os.path.dirname(os.path.abspath(path)), "convergence")
    return result, WriteFiles(result, folder)


def main(argv=None):
    import argparse
    p = argparse.ArgumentParser(description="FENEB convergence criterion and quality checks (text report).")
    p.add_argument("path", help="run folder (feneb_history.jsonl) or the .jsonl file")
    p.add_argument("--preset", default=DEFAULT_PRESET)
    p.add_argument("--window", type=int); p.add_argument("--rmax", type=float); p.add_argument("--drift", type=float)
    p.add_argument("--eps", type=float); p.add_argument("--limits"); p.add_argument("--out")
    a = p.parse_args(argv)
    if a.limits: LoadLimits(a.limits)
    if a.preset not in PRESETS and a.preset != "custom": p.error("unknown preset " + a.preset)
    over = {"window": a.window, "driftMax": a.drift, "epsMax": a.eps}
    if a.rmax is not None: over["rMax"] = a.rmax
    result, paths = Analyse(a.path, a.out, a.preset, **{k: v for k, v in over.items() if v is not None})
    print(ReportText(result).split("\nDefinitions")[0])
    print("Files: " + ", ".join(paths.values()))
    return 0 if result["status"] == "converged" else 1


PRESETS["custom"] = dict(PRESETS[DEFAULT_PRESET])
_BUILTIN = (copy.deepcopy(PRESETS), dict(QUALITY_LIMITS), CALIBRATION)
try:
    LoadLimits()
except Exception as error:                    # . a broken limits file must not break the analysis
    sys.stderr.write("FENEBConvergence: limits file ignored ({})\n".format(error))

if __name__ == "__main__":
    sys.exit(main())
