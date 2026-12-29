"""BAR along the tether windows of bar_setup.py and comparison with the FENEB profile at the band images.
Usage: python3 bar_analyze.py <dir with <name>/config.json ...> [--skip PS]  -> bar_results.json
For neighbours i, i+1: dU_f = U_{i+1}(x) - U_i(x), x from window i; dU_r = U_i(x) - U_{i+1}(x), x from i+1;
U_w(x) = k sum_a |r_a - z_w,a|^2 (kJ/mol). BAR solved by bisection; error from 4 blocks."""
import glob, json, os, sys
import numpy as np
D = sys.argv[1]; skip_ps = float(sys.argv[sys.argv.index("--skip") + 1]) if "--skip" in sys.argv else 0.0
kT = 8.314462618e-3 * 300.0; KCAL = 4.184
def bar(wf, wr):
    """wf, wr: reduced work (beta dU) forward and reverse. Returns beta dF."""
    nf, nr = len(wf), len(wr); M = np.log(nf / nr)
    def g(df):
        return np.sum(1 / (1 + np.exp(np.clip(M + wf - df, -500, 500)))) - np.sum(1 / (1 + np.exp(np.clip(-M + wr + df, -500, 500))))
    lo, hi = min(wf.min(), -wr.max()) - 50, max(wf.max(), -wr.min()) + 50
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0: hi = mid
        else: lo = mid
    return 0.5 * (lo + hi)
out = {}
for cfgp in sorted(glob.glob(os.path.join(D, "*", "config.json"))):
    C = json.load(open(cfgp)); here = os.path.dirname(cfgp); name = os.path.basename(here)
    if C.get("mode") != "tether": continue
    n = len(C["windows"]); Z = np.array(C["windows"]); k = C["k"]
    files = [os.path.join(here, "windows", "w%04d.dat" % i) for i in range(n)]
    done = sum(os.path.exists(f[:-4] + ".done") for f in files)
    if done < n: out[name] = {"done": done, "windows": n}; print(name, "incomplete", done, n); continue
    skip = int(skip_ps / (C["save_every"] / 1000.0))
    X = [np.loadtxt(f, ndmin=2)[skip:] for f in files]
    U = lambda x, w: k * np.sum((x - Z[w]) ** 2, axis=1) / kT
    steps, errs, overlap = [], [], []
    for i in range(n - 1):
        wf = U(X[i], i + 1) - U(X[i], i); wr = U(X[i + 1], i) - U(X[i + 1], i + 1)
        df = bar(wf, wr)
        blocks = [bar(a, b) for a, b in zip(np.array_split(wf, 4), np.array_split(wr, 4))]
        steps.append(df); errs.append(np.std(blocks, ddof=1) / 2.0); overlap.append(float(np.std(wf)))
    A = np.concatenate([[0.0], np.cumsum(steps)]) * kT / KCAL; err = np.sqrt(np.concatenate([[0.0], np.cumsum(np.square(errs))])) * kT / KCAL
    img = C["image"]; Ab, eb = A[img], err[img]; Af = np.array(C["feneb_A"]); Af = Af - Af[0]
    r = {"run": C["run"], "A_bar": Ab.tolist(), "err_bar": eb.tolist(), "A_feneb": Af.tolist(), "sd_feneb": C["feneb_sd"],
         "barrier_bar": float(Ab.max()), "barrier_feneb": float(Af.max()), "dA_bar": float(Ab[-1]), "dA_feneb": float(Af[-1]),
         "max_dev": float(np.max(np.abs(Ab - Af))), "rms_dev": float(np.sqrt(np.mean((Ab - Af) ** 2))),
         "max_work_sd": float(max(overlap)), "windows": n}
    i0 = int(np.argmax(Af)); r["dev_at_top"] = float(Ab[i0] - Af[i0])
    out[name] = r
    print("%-12s barrier BAR %6.2f +- %.2f FENEB %6.2f | dA BAR %6.2f FENEB %6.2f | max|dev| %.2f rms %.2f | max sd(bW) %.1f"
          % (name, r["barrier_bar"], eb[int(np.argmax(Ab))], r["barrier_feneb"], r["dA_bar"], r["dA_feneb"], r["max_dev"], r["rms_dev"], r["max_work_sd"]))
json.dump(out, open(os.path.join(D, "bar_results.json"), "w"))
