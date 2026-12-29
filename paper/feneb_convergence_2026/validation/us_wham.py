"""WHAM (numpy, 1-D or 2-D, periodic coordinates in degrees handled) for us_window.py output.
Usage: python3 us_wham.py <config.json> [--skip PS] [--half first|second] [--out name]
Bias of window w: sum_c k_c (x_c - center_c)^2 (kJ/mol, pDynamo harmonic restraint). Writes pmf.dat:
coordinate value(s), PMF (kcal/mol, minimum = 0), counts. Bins: config "bins" (default 100 per coordinate)."""
import glob, json, os, sys
import numpy as np
cfgPath = sys.argv[1]; here = os.path.dirname(os.path.abspath(cfgPath)); C = json.load(open(cfgPath))
opt = dict(zip(sys.argv[2::2], sys.argv[3::2]))
kT = 8.314462618e-3 * float(C.get("temperature", 300.0))
coords = C["coords"]; D = len(coords); save_ps = int(C.get("save_every", 10)) / 1000.0
skip = int(float(opt.get("--skip", 0)) / save_ps)
data, centers = [], []
for f in sorted(glob.glob(os.path.join(here, "windows", "w*.dat"))):
    i = int(os.path.basename(f)[1:5])
    if not os.path.exists(f[:-4] + ".done"): continue
    x = np.loadtxt(f, ndmin=2)[skip:]
    if "--half" in opt:
        h = len(x) // 2; x = x[:h] if opt["--half"] == "first" else x[h:]
    data.append(x); centers.append(C["windows"][i])
centers = np.array(centers, float)
per = [c.get("period") for c in coords]
def wrap(d, c):
    return d - per[c] * np.round(d / per[c]) if per[c] else d
# . grid
nb = C.get("bins", [100] * D)
edges = []
for c in range(D):
    if per[c]:
        lo, hi = C.get("range", [[-180, 180]] * D)[c]
    else:
        allx = np.concatenate([x[:, c] for x in data]); lo, hi = allx.min(), allx.max()
    edges.append(np.linspace(lo, hi, nb[c] + 1))
mids = [0.5 * (e[1:] + e[:-1]) for e in edges]
def binidx(x):
    idx = []
    for c in range(D):
        v = x[:, c]
        if per[c]: lo = edges[c][0]; v = lo + np.mod(v - lo, per[c])
        idx.append(np.clip(np.searchsorted(edges[c], v, side="right") - 1, 0, nb[c] - 1))
    return np.ravel_multi_index(idx, nb)
M = int(np.prod(nb)); W = len(data)
counts = np.zeros(M); N = np.zeros(W)
for w, x in enumerate(data):
    counts += np.bincount(binidx(x), minlength=M); N[w] = len(x)
grid = np.stack(np.meshgrid(*mids, indexing="ij"), -1).reshape(M, D)
bias = np.zeros((W, M))
for w in range(W):
    for c in range(D):
        bias[w] += coords[c]["k"] * wrap(grid[:, c] - centers[w, c], c) ** 2
eb = np.exp(-(bias - bias.min(axis=1, keepdims=True)) / kT); shift = bias.min(axis=1)
f = np.zeros(W)
for it in range(int(C.get("wham_iterations", 30000))):
    denom = (N[:, None] * np.exp(f[:, None] + shift[:, None] * 0) * eb).sum(0)
    p = np.where(counts > 0, counts / np.maximum(denom, 1e-300), 0.0)
    fn = -np.log((eb * p[None, :]).sum(1)); fn -= fn[0]
    if np.max(np.abs(fn - f)) < 1e-6: f = fn; break
    f = fn
with np.errstate(divide="ignore"): A = -kT * np.log(p) / 4.184
A -= np.nanmin(A[np.isfinite(A)])
name = opt.get("--out", "pmf" + ("_" + opt["--half"] if "--half" in opt else "") + ".dat")
with open(os.path.join(here, name), "w") as fh:
    fh.write("# WHAM %d windows, %d iterations, skip %s ps; columns: %s PMF(kcal/mol) counts\n" % (W, it, opt.get("--skip", 0), " ".join("x%d" % c for c in range(D))))
    for m in range(M):
        fh.write(" ".join("%.5f" % g for g in grid[m]) + " %.4f %d\n" % (A[m] if np.isfinite(A[m]) else 99.0, counts[m]))
print("WHAM: %d windows, %d samples, converged in %d iterations -> %s" % (W, int(N.sum()), it, name))
