import sys; sys.path.insert(0, "..")
import qcmm_tools as T
# reactant complex: x = d(Cl1-C) - d(C-N) held at -1.10 (d(C-N) ~ 2.9 A)
T.equilibrate("men_am1.pkl", "men_am1_eq.pkl", {"rc": ("md", (1, 0, 5), -1.10, 500.0)}, ps=20.0, seed=20261224)
