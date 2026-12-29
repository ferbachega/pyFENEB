"""Reactant from the hand-corrected men_am1_fixed.pkl (NH3 lone pair on the C-Cl backside; the first
equilibration had let NH3 drift to Cl-C-N ~83 deg, so the old scan was a side attack, see old_side_attack/).
Here a flat-bottomed restraint keeps Cl-C-N >= 165 deg in the equilibration and in every scan point."""
import sys; sys.path.insert(0, "..")
import qcmm_tools as T
lin = {"lin": ("minangle", (1, 0, 5), 165.0, 2000.0)}
T.equilibrate("men_am1_fixed.pkl", "men_am1_fixed_eq.pkl", dict({"rc": ("md", (1, 0, 5), -1.10, 500.0)}, **lin), ps=5.0, seed=20261225)
T.drive("men_am1_fixed_eq.pkl", "men_am1_fixed_scan.ptGeo", {"x": ("md", (1, 0, 5), -1.10, 1.60)}, n=28, k=4000.0,
        maxIter=2000, gradTol=0.5, extra=lin)
