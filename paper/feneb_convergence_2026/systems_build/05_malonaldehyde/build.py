import sys
from pBabel import ImportSystem, ExportSystem
from pMolecule.QCModel import QCModelMNDO, ElectronicState
from pSimulation import ConjugateGradientMinimize_SystemGeometry
s = ImportSystem("malonaldehyde.mol")
s.electronicState = ElectronicState.WithOptions(charge=0, multiplicity=1)
s.DefineQCModel(QCModelMNDO.WithOptions(hamiltonian="rm1"))
ConjugateGradientMinimize_SystemGeometry(s, maximumIterations=2000, logFrequency=500, rmsGradientTolerance=0.01)
s.label = "malonaldehyde_rm1"; s.Summary()
ExportSystem("malonaldehyde_rm1.pkl", s)
print("d(O-H), d(H...O):", s.coordinates3.Distance(4, 8), s.coordinates3.Distance(8, 0))
