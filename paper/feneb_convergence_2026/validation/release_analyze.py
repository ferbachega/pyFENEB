"""Analyse release_window.py runs.  Usage: python3 release_analyze.py <release dir> <bar_results.json key file> <pmf_all.dat> [--skip PS]
For each band point z: dG_rel = G(US-window state centred at x(z), anchor only) - A(z) by BAR over the states chain.
Predicted window free energy  G_pred(z) = A_FENEB(z) + dG_rel(z)  is compared with the window free energy from the US PMF,
G_US(c) = -kT ln int exp(-b [W(x) + kB (x - c)^2]) dx.  Everything relative to the first point.  Energies in kcal/mol."""
import json, os, sys
import numpy

KT = 0.0083144626 * 300.0   # kJ/mol
def bar(wf, wr):
    """BAR free energy (units of kT) from forward work wf (0->1) and reverse work wr (1->0), both in kT."""
    nf, nr = len(wf), len(wr); M = numpy.log(nf / nr)
    def g(df): return (numpy.sum(1.0 / (1.0 + numpy.exp(M + wf - df))) - numpy.sum(1.0 / (1.0 + numpy.exp(-M + wr + df))))
    lo, hi = -50.0 + min(numpy.median(wf), -numpy.median(wr)), 50.0 + max(numpy.median(wf), -numpy.median(wr))
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0: hi = mid
        else: lo = mid
    return 0.5 * (lo + hi)

def main():
    d, barFile, pmfFile = sys.argv[1], sys.argv[2], sys.argv[3]
    skip = float(sys.argv[sys.argv.index("--skip") + 1]) if "--skip" in sys.argv else 0.0
    cfg = json.load(open(os.path.join(d, "config.json"))); names = sorted(cfg["points"]); S = cfg["states"]; ns = len(S)
    A, anchor = cfg["atoms"], cfg["anchor"]; others = [a for a in A if a != anchor]
    k, kB = cfg["k"], cfg["kB"]; nskip = int(skip * 1000 / cfg["save_every"])
    barRes = json.load(open(barFile)); Afen = barRes["s08v_al1"]["A_feneb"]
    res = {}
    for pi, name in enumerate(names):
        img = int(name[1:]); z = numpy.array(cfg["points"][name]).reshape(-1, 3)
        zo = numpy.array([z[A.index(a)] for a in others])
        xz = sum(w * numpy.linalg.norm(z[A.index(i)] - z[A.index(j)]) for i, j, w in cfg["md"])
        T, B, ang, ssum = [], [], [], []
        for s in range(ns):
            X = numpy.load(os.path.join(d, "runs", "r%04d.npy" % (pi * ns + s)))[nskip:]
            T.append(numpy.sum((X[:, others, :] - zo) ** 2, axis=(1, 2)))
            x = sum(w * numpy.linalg.norm(X[:, i] - X[:, j], axis=1) for i, j, w in cfg["md"])
            B.append((x - xz) ** 2)
            v1, v2 = X[:, A[0]] - X[:, anchor], X[:, A[-1]] - X[:, anchor]
            ang.append(numpy.degrees(numpy.arccos(numpy.sum(v1 * v2, 1) / numpy.linalg.norm(v1, axis=1) / numpy.linalg.norm(v2, axis=1))))
            ssum.append(numpy.linalg.norm(v1, axis=1) + numpy.linalg.norm(v2, axis=1))
        def E(s, t, b): return (S[s][0] * k * t + S[s][1] * kB * b) / KT
        steps, blocks = [], []
        for s in range(ns - 1):
            wf = E(s + 1, T[s], B[s]) - E(s, T[s], B[s]); wr = E(s, T[s + 1], B[s + 1]) - E(s + 1, T[s + 1], B[s + 1])
            steps.append(bar(wf, wr))
            nb = 4; bf, br = numpy.array_split(wf, nb), numpy.array_split(wr, nb)
            blocks.append([bar(bf[i], br[i]) for i in range(nb)])
        steps = numpy.array(steps) * KT / 4.184; blocks = numpy.array(blocks).sum(0) * KT / 4.184
        nA = sum(1 for s in S if s[0] == 1.0) - 1      # . steps of stage A (umbrella switched on)
        res[name] = dict(image=img, xz=xz, A_feneb=Afen[img], dG_rel=float(steps.sum()), err=float(blocks.std(ddof=1) / 2.0),
                         dG_umbrella_on=float(steps[:nA].sum()), dG_release=float(steps[nA:].sum()),
                         max_step=float(numpy.abs(steps).max()),
                         angle_mean=float(ang[-1].mean()), angle_sd=float(ang[-1].std()), angle_min=float(ang[-1].min()),
                         sum_mean=float(ssum[-1].mean()), sum_sd=float(ssum[-1].std()), sum_sd_tethered=float(ssum[0].std()))
    p = numpy.loadtxt(pmfFile); xg, W = p[:, 0], p[:, 1]; ok = p[:, 2] > 0; xg, W = xg[ok], W[ok]
    kBk = kB / 4.184; kTk = KT / 4.184; dx = xg[1] - xg[0]
    def Gus(c): return -kTk * numpy.log(numpy.sum(numpy.exp(-(W + kBk * (xg - c) ** 2) / kTk)) * dx)
    r0 = res[names[0]]
    print("%5s %7s %8s %8s %8s %8s %8s %8s %8s %8s %7s %7s" % ("img", "x(z)", "A_FENEB", "dGrel", "+-", "umbON", "release", "G_pred", "G_US", "pred-US", "angle", "sd"))
    for name in names:
        r = res[name]; r["G_pred"] = r["A_feneb"] + r["dG_rel"] - r0["A_feneb"] - r0["dG_rel"]; r["G_US"] = Gus(r["xz"]) - Gus(r0["xz"])
        print("%5d %7.3f %8.2f %8.2f %8.2f %8.2f %8.2f %8.2f %8.2f %8.2f %7.1f %7.1f" % (r["image"], r["xz"], r["A_feneb"] - r0["A_feneb"], r["dG_rel"] - r0["dG_rel"],
              r["err"], r["dG_umbrella_on"], r["dG_release"], r["G_pred"], r["G_US"], r["G_pred"] - r["G_US"], r["angle_mean"], r["angle_sd"]))
    json.dump(res, open(os.path.join(d, "release_results.json"), "w"), indent=1)

main()
