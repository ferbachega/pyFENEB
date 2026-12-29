"""Second umbrella-sampling batch (2026-12-27): SN2 in vacuo and the solution/enzyme systems with a 1-D coordinate.
md coordinate: sum_i w_i d(a_i - b_i) (A), k = 750 kJ/mol/A^2, windows every 0.075 A over the scan range +- 0.25 A,
10 ps equilibration + 100 ps production, Langevin 300 K, gamma 25 ps-1. Usage: python3 us_setup2.py <systems dir> <out dir>"""
import json, os, shutil, sys
import numpy as np
S, OUT = sys.argv[1], sys.argv[2]
def md(*terms): return {"kind": "md", "atoms": [list(t) for t in terms], "k": 750.0}
# name: folder, pkl, start path, coordinate, (reactant, product) of the scan, cost estimate (s per window)
SYS = {
 "s08v_sn2_vacuum":  ("08v_sn2_vacuum", "sn2_vac_am1.pkl", "sn2_vac_am1_scan.ptGeo", md((1, 0, 1), (0, 5, -1)), (-1.09, 1.09), 250),
 "s09_menshutkin":   ("09_menshutkin_water", "men_am1_fixed_eq.pkl", "men_am1_fixed_scan.ptGeo", md((1, 0, 1), (0, 5, -1)), (-1.10, 1.60), 3000),
 "s10_glycine":      ("10_glycine_water", "gly_pm6_eq.pkl", "gly_pm6_scan.ptGeo", md((4, 9, 1), (9, 0, -1)), (-0.91, 0.90), 3000),
 "s11_hydroxypyridine": ("11_hydroxypyridine_water", "hpy_pm6_eq.pkl", "hpy_pm6_scan.ptGeo",
                      md((0, 7, 1), (7, 12, -1), (12, 13, 1), (13, 6, -1)), (-1.70, 1.80), 2900),
 "s12_allylvinylether": ("12_allylvinylether_water", "ave_pm6_eq.pkl", "ave_pm6_scan.ptGeo", md((2, 3, 1), (0, 5, -1)), (-1.70, 1.45), 3000),
 "s13_chorismate":   ("13_chorismate_water", "claisen_pm6_eq.pkl", "claisen_pm6_scan.ptGeo", md((8, 11, 1), (13, 0, -1)), (-1.77, 1.53), 3000),
 "s14_dielsalder":   ("14_dielsalder_water", "da_pm6_eq.pkl", "da_pm6_scan.ptGeo", md((0, 11, 1), (3, 12, 1)), (6.60, 3.13), 4100),
 "s15_dmp_hydroxide": ("15_dmp_hydroxide_water", "dmp_oh_pm6_eq.pkl", "dmp_oh_pm6_scan.ptGeo", md((2, 1, 1), (2, 13, -1)), (-1.42, 1.40), 3000),
 "s18_linb":         ("18_enzyme_linb", "system.pkl", "initial_band.ptGeo", md((4609, 4610, 1), (4610, 1670, -1)), (-0.92, 1.93), 3000),
 "s19_cm":           ("19_enzyme_cm", "system.pkl", "initial_band.ptGeo", md((2034, 2037, 1), (2026, 2039, -1)), (-1.77, 1.52), 5000),
 "s20_tim":          ("20_enzyme_tim", "tim_am1_eq.pkl", "tim_am1_scan.ptGeo", md((7550, 7555, 1), (7555, 2548, -1)), (-1.82, 1.00), 12800),
}
targets = {}
for n, (name, (src, pkl, start, coord, (xr, xp), cost)) in enumerate(SYS.items()):
    lo, hi = min(xr, xp) - 0.25, max(xr, xp) + 0.25
    o = os.path.join(OUT, name); os.makedirs(o, exist_ok=True)
    if not os.path.exists(os.path.join(o, "system.pkl")): shutil.copy(os.path.join(S, src, pkl), os.path.join(o, "system.pkl"))
    if not os.path.exists(os.path.join(o, "start.ptGeo")): shutil.copytree(os.path.join(S, src, start), os.path.join(o, "start.ptGeo"))
    cfg = dict(coords=[coord], windows=[[round(float(x), 4)] for x in np.arange(lo, hi + 0.0375, 0.075)], equilibration_ps=10,
               production_ps=100, bins=[200], system="system.pkl", start="start.ptGeo", temperature=300.0, collision=25.0,
               save_every=10, seed=5150 + 100000 * n, cost=cost)
    json.dump(cfg, open(os.path.join(o, "config.json"), "w"), indent=1)
    targets[name] = {"reactant": [xr], "product": [xp], "search": 0.30}
    print("%-22s %3d windows  %.2f -> %.2f" % (name, len(cfg["windows"]), lo, hi))
json.dump(targets, open(os.path.join(OUT, "us_targets2.json"), "w"), indent=1)
