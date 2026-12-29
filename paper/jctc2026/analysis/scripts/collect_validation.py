"""Collect FENEB, BAR and umbrella-sampling numbers for the validation figure (v2 Fig. 5) into data/validation.json.
FENEB: small free molecules = run used for BAR (campaign, aligned; window mean in bar_results_rt0.json);
glycine, TIM = systems runs (final window of the stopping rule, data/systems/<s>/convergence);
LinB = 60-image unaligned run, final window (paper/data/linb_60img_noalign_150it).
US: 1D/2D; barrier and dA from the reactant minimum (lot 1: butane, ALAD, NH3, malonaldehyde, formic dimer) or from
the reactant end of the FENEB band (lot 2: S_N2 vacuum, glycine, LinB, TIM; ends in us_targets2.json)."""
import json, os
import numpy as np
from v2style import DATA, PAPER
J = lambda *p: json.load(open(os.path.join(*p)))
BAR = J(DATA, "us/bar_results_rt0.json"); USB = J(DATA, "us/us_results_b.json")
T1 = J(DATA, "us/us_targets.json"); T2 = J(DATA, "us/us_targets2.json")

def pmf(s):
    d = np.loadtxt(os.path.join(DATA, "us", s, "pmf_all.dat")); d = d[d[:, 2] > 0]; return d[:, 0], d[:, 1]
def us_min(s):
    x, w = pmf(s); r, p, sr = T1[s]["reactant"][0], T1[s]["product"][0], T1[s]["search"]
    def mn(c):
        i = np.argmin(np.where(np.abs(x - c) <= sr, w, np.inf)); return x[i], w[i]
    (xr, wr), (xp, wp) = mn(r), mn(p); m = (x >= min(xr, xp)) & (x <= max(xr, xp))
    return float(w[m].max() - wr), float(wp - wr), "reactant minimum"
def us_end(s):
    x, w = pmf(s); r, p = T2[s]["reactant"][0], T2[s]["product"][0]; W = lambda q: float(np.interp(q, x, w))
    m = (x >= min(r, p)) & (x <= max(r, p)); return float(w[m].max() - W(r)), W(p) - W(r), "reactant end of band"
def rule(path):
    s = J(path); c = s["current"]
    profile = np.loadtxt(os.path.join(os.path.dirname(path),"convergence_profile.dat"), usecols=2)
    return dict(barrier=float(profile.max()),mean_peak=c["barrier"]["mean"], mean_peak_eps=c["barrier"]["eps"], dA=c["dA"]["mean"], dA_eps=c["dA"]["eps"],
                status=s["status"], quality=s["qualityVerdict"], source=os.path.relpath(path, DATA))

out = {}
small = [("s01", "Butane", "s01_al1", "s01_butane", "json"), ("s03", "ALAD (vacuum)", "rt0", "s03_alad_vacuum", "json"),
         ("s04", "Ammonia", "s04_al1", "s04_ammonia", "json"), ("s05", "Malonaldehyde", "s05_al1", "s05_malonaldehyde", "pmf"),
         ("s06", "Formic acid dimer", "s06_al1", "s06_formic_dimer", "pmf"), ("s08v", "S$_\\mathrm{N}$2 (vacuum)", "s08v_al1", "s08v_sn2_vacuum", "end")]
for key, label, bk, us, mode in small:
    b = BAR[bk]
    if mode == "json": ub, ud, ref = USB[us]["barrier"], USB[us]["dA"], "reactant minimum" + (" (2D)" if key == "s03" else "")
    elif mode == "pmf": ub, ud, ref = us_min(us)
    else: ub, ud, ref = us_end(us)
    out[key] = dict(label=label, feneb=dict(barrier=b["barrier_feneb"], dA=b["dA_feneb"], source="BAR run " + b["run"]),
                    bar=dict(barrier=b["barrier_bar"], dA=b["dA_bar"], max_dev=b["max_dev"], rms_dev=b["rms_dev"],
                             A_bar=b["A_bar"], err_bar=b["err_bar"], A_feneb=b["A_feneb"], sd_feneb=b["sd_feneb"]),
                    us=dict(barrier=ub, dA=ud, reference=ref))
R = J(DATA, "release_s08v.json"); ts = max(R.values(), key=lambda v: v["A_feneb"])
transfer = ts["dG_rel"] - R["i00"]["dG_rel"]
out["s08v"]["release"] = dict(barrier=out["s08v"]["bar"]["A_feneb"][ts["image"]] + transfer,
                              note="Integrated profile plus relative transfer at the central image")
for key, label, path, us in (("s10", "Glycine (water)", os.path.join(DATA, "systems/s10/convergence/convergence_summary.json"), "s10_glycine"),
                             ("s20", "TIM", os.path.join(DATA, "systems/s20/convergence/convergence_summary.json"), "s20_tim"),
                             ("s18", "LinB", os.path.join(DATA, "linb/convergence_summary.json"), "s18_linb")):
    ub, ud, ref = us_end(us)
    out[key] = dict(label=label, feneb=rule(path), us=dict(barrier=ub, dA=ud, reference=ref))
json.dump(out, open(os.path.join(DATA, "validation.json"), "w"), indent=1)
for k, v in out.items():
    print("%-5s %-20s FENEB %6.2f %7.2f  BAR %s  US %6.2f %7.2f (%s) %s" % (k, v["label"][:20], v["feneb"]["barrier"], v["feneb"]["dA"],
          "%5.2f/%5.2f dev %.2f" % (v["bar"]["barrier"], v["bar"]["dA"], v["bar"]["max_dev"]) if "bar" in v else "      -          ",
          v["us"]["barrier"], v["us"]["dA"], v["us"]["reference"], v["feneb"].get("quality", "")))
