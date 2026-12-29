import sys; sys.path.insert(0, "..")
import qcmm_tools as T
# x = d(Cl1-C) - d(C-N): -1.1 (NH3...CH3Cl) -> +1.6 (CH3NH3+ ... Cl-)
T.scan("men_am1_eq.pkl", "men_am1_scan.ptGeo", (1, 0, 5), -1.10, 1.60, 0.10, k=4000.0)
