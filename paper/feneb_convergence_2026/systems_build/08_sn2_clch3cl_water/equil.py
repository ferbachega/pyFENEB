import sys, time; sys.path.insert(0, "..")
import qcmm_tools as T
ps = float(sys.argv[1]) if len(sys.argv) > 1 else 20.0
t = time.time()
# reactant complex: x = d(Cl1-C) - d(C-Cl5) held at -1.40 (d(C-Cl5) ~ 3.2 A)
T.equilibrate("sn2_am1.pkl", "sn2_am1_eq.pkl", {"rc": ("md", (1, 0, 5), -1.40, 500.0)}, ps=ps, seed=20261224)
print("wall %.1f s for %.1f ps" % (time.time() - t, ps))
