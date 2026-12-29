"""Stratified FEP/BAR along converged FENEB bands, with the FENEB tether itself (E = k sum_a |r_a - z_a|^2, k in kJ/mol/A^2).
This is the exact equivalent of a FENEB profile: both estimate A_k(z) of the same tethered ensemble, so the BAR profile
must reproduce FENEB's integrated profile along the same centres z (window means of the last 30 FENEB iterations).
Usage: python3 bar_setup.py <rc.json> <systems dir> <out dir> <maxStep (sigma)>"""
import json, os, shutil, sys
import numpy as np
rc, S, OUT, h = json.load(open(sys.argv[1])), sys.argv[2], sys.argv[3], float(sys.argv[4])
K = 1046.0; sig = np.sqrt(8.314462618e-3 * 300.0 / (2 * K))
SRC = {"s01": ("01_butane", "butane_opls.pkl", "butane_scan.ptGeo", [1, 4, 7, 10]),
       "s03": ("03_alad_vacuum", "alad_vac.pkl", "alad_vac_band15_paper.ptGeo", [4, 6, 8, 14, 16]),
       "s04": ("04_ammonia", "nh3_pm6.pkl", "nh3_pm6_scan.ptGeo", [0, 1, 2, 3]),
       "s05": ("05_malonaldehyde", "malonaldehyde_rm1.pkl", "malonaldehyde_rm1_scan.ptGeo", [4, 8, 0]),
       "s06": ("06_formic_dimer", "formic_dimer_pm6.pkl", "formic_dimer_pm6_scan.ptGeo", [1, 2, 4, 6, 7, 9]),
       "s07": ("07_alad_water", "alad_ff14SB_eq.pkl", "alad_band25.ptGeo", [4, 6, 8, 14, 16]),
       "s08": ("08_sn2_clch3cl_water", "sn2_am1_eq.pkl", "sn2_am1_scan.ptGeo", [1, 0, 5])}
RUNS = {"s01_al1": "p1/s01_al1_spu_n2500_eq2000_ep0_it300_s1", "s03_al1": "p1/s03_al1_spu_n2500_eq2000_ep0_it300_s1",
        "s04_al1": "p1/s04_al1_spu_n2500_eq2000_ep0_it300_s1", "s05_al1": "p2_s1/s05_al1_spu_n2500_eq2000_ep0_it150_s1",
        "s06_al1": "p2_s1/s06_al1_spu_n2500_eq2000_ep0_it150_s1", "s07_al1": "p2_s1/s07_al1_spu_n2500_eq2000_ep0_it150_s1",
        "s07_al0": "p2_s1/s07_al0_spu_n2500_eq2000_ep0_it150_s1", "s08_al1": "p2_s1/s08_al1_spu_n2500_eq2000_ep0_it150_s1",
        "s08_al0": "p2_s1/s08_al0_spu_n2500_eq2000_ep0_it150_s1", "s08_al1_ep1": "p2x/s08_al1_spu_n2500_eq2000_ep1_it150_s1"}
COST = {"s01": 10, "s03": 10, "s04": 60, "s05": 300, "s06": 350, "s07": 250, "s08": 700}
for name, run in RUNS.items():
    s = name[:3]; src, pkl, start, atoms = SRC[s]; Z = np.array(rc[run]["centres"])
    windows, image = [Z[0].tolist()], [0]
    for i in range(len(Z) - 1):
        m = max(1, int(np.ceil(np.linalg.norm(Z[i + 1] - Z[i]) / sig / h)))
        for j in range(1, m + 1):
            windows.append(((1 - j / m) * Z[i] + j / m * Z[i + 1]).tolist())
        image.append(len(windows) - 1)
    o = os.path.join(OUT, name); os.makedirs(o, exist_ok=True)
    if not os.path.exists(os.path.join(o, "system.pkl")): shutil.copy(os.path.join(S, src, pkl), os.path.join(o, "system.pkl"))
    if not os.path.exists(os.path.join(o, "start.ptGeo")): shutil.copytree(os.path.join(S, src, start), os.path.join(o, "start.ptGeo"))
    cfg = dict(mode="tether", run=run, atoms=atoms, k=K, windows=windows, image=image, feneb_A=rc[run]["A"], feneb_sd=rc[run]["sd"],
               system="system.pkl", start="start.ptGeo", temperature=300.0, collision=25.0, save_every=10,
               equilibration_ps=5, production_ps=40, cost=COST[s], seed=91 + 1000 * list(RUNS).index(name))
    json.dump(cfg, open(os.path.join(o, "config.json"), "w"))
    print("%-12s images %d windows %d" % (name, len(Z), len(windows)))
