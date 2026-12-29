"""Independent PM6 band for Br- + CH3Cl. Generate sampled centers only after the full run."""
from pathlib import Path
import numpy as np, json,sys
from pBabel import ImportSystem, ExportSystem
from pCore import Clone, Pickle
from pMolecule import RestraintModel
from pMolecule.QCModel import ElectronicState,QCModelMNDO
from pSimulation import ConjugateGradientMinimize_SystemGeometry
from pyFENEB import FENEBCoordinate,FENEB_Optimize
system=ImportSystem('SN2_tutorial.xyz',log=None)
system.electronicState=ElectronicState.WithOptions(charge=-1,multiplicity=1)
system.DefineQCModel(QCModelMNDO.WithOptions(hamiltonian='pm6'))
ExportSystem('system.pkl',system,log=None)
atoms=[2,0,5]
terms=[(2,0,1.),(0,5,-1.)]
rc=FENEBCoordinate.MultipleDistance('xi',terms,2000.)
model=RestraintModel()
system.DefineRestraintModel(model)
model['xi']=rc.restraint
frames=[]
Path('start.ptGeo').mkdir()
for i,q in enumerate(np.linspace(-1.30,.85,29)):
    rc.SetReference(system,q)
    ConjugateGradientMinimize_SystemGeometry(system,maximumIterations=300,rmsGradientTolerance=.1,log=None)
    frames.append(Clone(system.coordinates3))
    Pickle('start.ptGeo/frame%d.pkl'%i,frames[-1])
system.DefineRestraintModel(None)
system.coordinates3=Clone(frames[0])
tether=FENEBCoordinate.MultipleTether('RCS',atoms,1046.,frames[0])
z=np.array([tether.ValueFromCoordinates(c) for c in frames])
assert z.shape==(29,9)
if '--check' in sys.argv:
    print('Prepared',z.shape)
    sys.exit()
seed=int(sys.argv[1])
Path('band').mkdir()
opt=dict(maxIterations=150,seed=seed,temperature=300.,timeStep=.001,collisionFrequency=25.,
    forceTolerance=0.,equilibrationSteps=2000,productionSteps=2500,alignImages=True,
    numberOfProcesses=29,profileAveragingIterations=30,forceMetric='atom_rms',tangent='improved',
    optimizer='fire',projection='full',bandScheme='redistribute',removeRotationTranslation=False)
Path('options.json').write_text(json.dumps(opt))
report=FENEB_Optimize(system,[tether],z,initialCoordinates=frames,trajectoryDirectory='band',
    restartFile='band/feneb.restart',writeGeometryTrajectory=False,log=None,**opt)
h=report['history']
assert len(h)==150
profiles=np.array([r['freeEnergies'] for r in h[-30:]])/4.184
assert np.isfinite(profiles).all()
centers=np.array([r['bandImages'] for r in h[-31:-1]]).mean(0)
assert centers.shape==(29,9) and np.isfinite(centers).all()
cfg=json.loads(Path('template.json').read_text())
cfg.update(atoms=atoms,anchor=0,md=terms,seed=seed+300000,
           points={f'i{i:02d}':centers[i].tolist() for i in range(0,29,2)})
Path('config.json').write_text(json.dumps(cfg))
Path('profile.json').write_text(json.dumps({'A_feneb':profiles.mean(0).tolist()}))
us=dict(system='system.pkl',start='start.ptGeo',coords=[dict(kind='md',atoms=terms,k=750.)],
        windows=[[float(x)] for x in np.linspace(-1.6,1.15,38)],equilibration_ps=10,production_ps=100,
        bins=[200],temperature=300.,collision=25.,save_every=10,seed=seed+600000,removeRT=False)
Path('us.json').write_text(json.dumps(us))
