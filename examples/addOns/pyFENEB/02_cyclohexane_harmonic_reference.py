#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Reference for 01_cyclohexane_feneb.py, with the same force field (OPLS) and endpoints:

  1. potential-energy NEB (pDynamo3 ChainOfStatesOptimizePath), then a Baker
     saddle refinement of its highest image -> transition state (TS);
  2. harmonic free energies at chair, TS and twist-boat (classical
     vibrations, as FENEB's Langevin MD is classical):
     a) FENEB-comparable: A(z) = E + (kT/2) ln det(H + T), the harmonic limit of
        the tethered free energy FENEB samples (H = Cartesian Hessian; T = 2 k on
        the tethered carbons' 18 coordinates). A free energy of a POINT in carbon
        space, like FENEB's;
     b) basin free energy: A = E + kT sum ln(h c nu / kT) over the real modes
        (rotation/translation projected, the TS imaginary mode dropped), the usual
        RRHO-type number, a different quantity.

Status with OPLS (bookSmallExamples), NOT VALIDATED: the NEB potential-energy
maximum is 96.6 kJ/mol (image 8), but the Baker refinement stopped at a point
123.5 kJ/mol above the chair with 0 imaginary modes, so it is not a saddle point
and the harmonic numbers below are not a reference yet. The former DYFF values
(TS 57.4, twist-boat 30.0 kJ/mol) no longer apply.

Parameters you can change (below):
  K_TETHER  tether force constant, kJ mol-1 A-2; keep it equal to 01_cyclohexane_feneb.py.
  T         temperature, K.

Output: outPath/reference (reference.log, neb_band.ptGeo).
"""
import numpy

from FENEBCyclohexaneCommon import BuildEndpointsAndBand, BuildSystem, OutputDirectory, RING, RingTorsions

from pBabel      import ExportTrajectory, ImportTrajectory
from pCore       import Clone, TextLogFileWriter
from pMolecule   import SystemGeometryObjectiveFunction
from pScientific.Arrays import Array
from pSimulation import (BakerSaddleOptimize_SystemGeometry, ChainOfStatesOptimizePath_SystemGeometry,
                         NormalModes_SystemGeometry)
from pSimulation.NormalModes import ModifyOption

# . Parameters you can change.
T         = 300.0
K_TETHER  = 1000.0                 # . same as 01_cyclohexane_feneb.py

KT        = 8.314462618e-3 * T     # . kJ/mol
HC_OVER_K = 1.4387769              # . cm K

out    = OutputDirectory("reference")
system = BuildSystem()
chair, twistBoat, initialCoordinates = BuildEndpointsAndBand(system)

log = TextLogFileWriter.WithOptions(path=str(out / "reference.log"))
log.Header()

# . 1. Energy NEB from the same initial band, then TS refinement.
bandPath = str(out / "neb_band.ptGeo")
carrier  = Clone(system)
trajectory = ExportTrajectory(bandPath, carrier, log=None)
trajectory.WriteHeader()
for c in initialCoordinates:
    trajectory.owner.coordinates3 = c
    trajectory.WriteOwnerData()
trajectory.WriteFooter(); trajectory.Close()

system.coordinates3 = Clone(chair)
ChainOfStatesOptimizePath_SystemGeometry(system, ExportTrajectory(bandPath, system, append=True, log=None),
                                          logFrequency=10, maximumIterations=2000,
                                          rmsGradientTolerance=0.05, log=log)
band = ImportTrajectory(bandPath, system, log=None)
nebImages, nebEnergies = [], []
for i in range(len(band)):
    frame = band.ReadFrame(frame=i); c = frame[0] if isinstance(frame, tuple) else frame
    system.coordinates3 = Clone(c)
    nebImages.append(Clone(c)); nebEnergies.append(system.Energy(log=None))
log.Paragraph("NEB energies (kJ/mol, rel. chair): " + " ".join("{:.2f}".format(e - nebEnergies[0]) for e in nebEnergies))

system.coordinates3 = Clone(nebImages[int(numpy.argmax(nebEnergies))])
BakerSaddleOptimize_SystemGeometry(system, logFrequency=10, maximumIterations=500,
                                    rmsGradientTolerance=1.0e-3, log=log)
ts = Clone(system.coordinates3)

# . 2. Harmonic free energies.
def CartesianHessian(c):
    system.coordinates3 = Clone(c)
    of = SystemGeometryObjectiveFunction.FromSystem(system)
    n  = of.numberOfVariables
    x  = Array.WithExtent(n); x.Set(0.0); of.VariablesGet(x)
    h  = of.NumericalHessian(x)
    H  = numpy.array([ [ h[i, j] for j in range(n) ] for i in range(n) ])
    return 0.5 * (H + H.T)

def Frequencies(c):
    system.coordinates3 = Clone(c)
    state = NormalModes_SystemGeometry(system, log=None, modify=ModifyOption.Project)
    return numpy.sort(numpy.array([ state.frequencies[i] for i in range(state.dimension) ]))

tether = numpy.zeros(3 * len(system.atoms))
for a in RING:
    tether[3 * a:3 * a + 3] = 2.0 * K_TETHER

rows = []
for name, c in (("chair", chair), ("TS", ts), ("twist-boat", twistBoat)):
    system.coordinates3 = Clone(c)
    E = system.Energy(log=None)
    sign, logdet = numpy.linalg.slogdet(CartesianHessian(c) + numpy.diag(tether))
    f = Frequencies(c)
    real = f[f > 20.0]
    rows.append((name, E, E + 0.5 * KT * logdet, E + KT * numpy.sum(numpy.log(HC_OVER_K * real / T)),
                 int(numpy.sum(f < -20.0)), RingTorsions(c)))

E0, AT0, AB0 = rows[0][1], rows[0][2], rows[0][3]
log.Paragraph("Harmonic reference, T = {:.0f} K, k_tether = {:.0f} (kJ/mol, relative to the chair):".format(T, K_TETHER))
for (name, E, aT, aB, nImag, torsions) in rows:
    log.Paragraph("SUMMARY {:11s} dE = {:6.2f}  A_tether = {:6.2f}  A_basin = {:6.2f}  imaginary = {:d}  ring torsions: {}".format(
        name, E - E0, aT - AT0, aB - AB0, nImag, " ".join("{:.1f}".format(v) for v in torsions)))
log.Footer(); log.Close()
print("Output:", out)
