"""Umbrella-sampling configurations of the simple test systems (same system.pkl as the FENEB runs).
Usage: python3 us_setup.py <systems dir> <out dir>   -> <out>/<name>/{config.json, system.pkl, start.ptGeo}"""
import json, os, shutil, sys
import numpy as np
S, OUT = sys.argv[1], sys.argv[2]
def grid1(a, b, h): return [[round(float(x), 4)] for x in np.arange(a, b + 0.5 * h, h)]
def grid2(a, b, h): return [[float(x), float(y)] for x in np.arange(a, b + 0.5 * h, h) for y in np.arange(a, b + 0.5 * h, h)]
PHI = {"kind": "dihedral", "atoms": [4, 6, 8, 14], "k": 0.05, "period": 360.0}
PSI = {"kind": "dihedral", "atoms": [6, 8, 14, 16], "k": 0.05, "period": 360.0}
SYS = {
 "s01_butane": dict(src="01_butane", pkl="butane_opls.pkl", start="butane_scan.ptGeo",
     coords=[{"kind": "dihedral", "atoms": [1, 4, 7, 10], "k": 0.1, "period": 360.0}], windows=grid1(-180, 175, 5),
     equilibration_ps=10, production_ps=100, bins=[360], range=[[-180, 180]]),
 "s03_alad_vacuum": dict(src="03_alad_vacuum", pkl="alad_vac.pkl", start="alad_vac_band15_paper.ptGeo",
     coords=[PHI, PSI], windows=grid2(-180, 170, 10), equilibration_ps=5, production_ps=40, bins=[72, 72], range=[[-180, 180], [-180, 180]]),
 "s04_ammonia": dict(src="04_ammonia", pkl="nh3_pm6.pkl", start="nh3_pm6_scan.ptGeo",
     coords=[{"kind": "dihedral", "atoms": [1, 2, 3, 0], "k": 0.3, "period": 360.0}], windows=grid1(-55, 55, 2.5),
     equilibration_ps=10, production_ps=100, bins=[220], range=[[-180, 180]]),
 "s05_malonaldehyde": dict(src="05_malonaldehyde", pkl="malonaldehyde_rm1.pkl", start="malonaldehyde_rm1_scan.ptGeo",
     coords=[{"kind": "md", "atoms": [[4, 8, 1.0], [8, 0, -1.0]], "k": 1000.0}], windows=grid1(-0.95, 0.95, 0.05),
     equilibration_ps=10, production_ps=100, bins=[200]),
 "s06_formic_dimer": dict(src="06_formic_dimer", pkl="formic_dimer_pm6.pkl", start="formic_dimer_pm6_scan.ptGeo",
     coords=[{"kind": "md", "atoms": [[2, 4, 1.0], [4, 6, -1.0], [7, 9, 1.0], [9, 1, -1.0]], "k": 1000.0}], windows=grid1(-1.6, 1.6, 0.05),
     equilibration_ps=10, production_ps=100, bins=[250]),
 "s08_sn2": dict(src="08_sn2_clch3cl_water", pkl="sn2_am1_eq.pkl", start="sn2_am1_scan.ptGeo",
     coords=[{"kind": "md", "atoms": [[1, 0, 1.0], [0, 5, -1.0]], "k": 750.0}], windows=grid1(-1.8, 1.8, 0.075),
     equilibration_ps=10, production_ps=100, bins=[200]),
 "s07_alad_water": dict(src="07_alad_water", pkl="alad_ff14SB_eq.pkl", start="alad_band25.ptGeo",
     coords=[PHI, PSI], windows=grid2(-180, 170, 10), equilibration_ps=5, production_ps=40, bins=[72, 72], range=[[-180, 180], [-180, 180]]),
}
COST = {'s01_butane': 8, 's03_alad_vacuum': 6, 's04_ammonia': 130, 's05_malonaldehyde': 700, 's06_formic_dimer': 800, 's08_sn2': 1500, 's07_alad_water': 500}  # . seconds per window (local timing test)
for name, d in SYS.items():
    o = os.path.join(OUT, name); os.makedirs(o, exist_ok=True)
    shutil.copy(os.path.join(S, d["src"], d["pkl"]), os.path.join(o, "system.pkl"))
    if not os.path.exists(os.path.join(o, "start.ptGeo")): shutil.copytree(os.path.join(S, d["src"], d["start"]), os.path.join(o, "start.ptGeo"))
    cfg = {k: v for k, v in d.items() if k not in ("src", "pkl", "start")}
    cfg.update(cost=COST[name], system="system.pkl", start="start.ptGeo", temperature=300.0, collision=25.0, save_every=10, seed=271226 + 100000 * list(SYS).index(name))
    json.dump(cfg, open(os.path.join(o, "config.json"), "w"), indent=1)
    print(name, len(cfg["windows"]), "windows")
