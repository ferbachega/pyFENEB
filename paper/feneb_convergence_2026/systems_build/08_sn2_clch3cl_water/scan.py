import sys; sys.path.insert(0, "..")
import qcmm_tools as T
# x = d(Cl1-C) - d(C-Cl5): -1.4 (reactant complex) -> +1.4 (product complex), symmetric reaction
T.scan("sn2_am1_eq.pkl", "sn2_am1_scan.ptGeo", (1, 0, 5), -1.40, 1.40, 0.10, k=4000.0)
