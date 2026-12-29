import sys; sys.path.insert(0, "..")
import qcmm_tools as T
# x = d(O4-H8) - d(H8-O0): -0.62 (enol on O4) -> +0.62 (enol on O0), symmetric
T.scan("malonaldehyde_rm1.pkl", "malonaldehyde_rm1_scan.ptGeo", (4, 8, 0), -0.70, 0.70, 0.04, k=4000.0, gradTol=0.01)
