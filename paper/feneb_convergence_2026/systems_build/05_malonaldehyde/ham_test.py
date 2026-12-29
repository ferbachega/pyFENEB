import numpy as np
from pBabel import ImportSystem
from pMolecule import RestraintModel, RestraintMultipleDistance, RestraintEnergyModel
from pMolecule.QCModel import QCModelMNDO, ElectronicState
from pSimulation import ConjugateGradientMinimize_SystemGeometry
for ham in ("am1", "pm3", "rm1", "pm6", "pddgpm3"):
    try:
        s = ImportSystem("malonaldehyde.mol"); s.electronicState = ElectronicState.WithOptions(charge=0)
        s.DefineQCModel(QCModelMNDO.WithOptions(hamiltonian=ham))
        ConjugateGradientMinimize_SystemGeometry(s, maximumIterations=2000, logFrequency=0, rmsGradientTolerance=0.01)
        e0 = s.Energy(log=None)
        rm = RestraintModel(); s.DefineRestraintModel(rm)
        rm["x"] = RestraintMultipleDistance.WithOptions(distances=[[4, 8, 1.0], [8, 0, -1.0]], energyModel=RestraintEnergyModel.Harmonic(0.0, 4000.0))
        ConjugateGradientMinimize_SystemGeometry(s, maximumIterations=2000, logFrequency=0, rmsGradientTolerance=0.01)
        s.DefineRestraintModel(None); e1 = s.Energy(log=None)
        print("%-8s barrier %.2f kcal/mol" % (ham, (e1 - e0) / 4.184), flush=True)
    except Exception as ex: print(ham, "failed", ex)
