"""Export LinB reactant (image 0), top (image 27 of the final window profile) and product (image 59) of the final band
(lf60 run, band.ptGeo) to PDB for the PyMOL panel of Fig. 7. Data: data/linb/structures/ (D8)."""
import os, sys
EH = os.environ["PDYNAMO3_HOME"]
sys.path.insert(0, EH)
import pBabel
from pBabel import ExportSystem
import pMolecule
from pCore import Unpickle
D = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "linb", "structures")
system = Unpickle(os.path.join(D, "..", "..", "..", "inputs", "linb", "system.pkl"))
if isinstance(system, dict): print(system.keys()); sys.exit(1)
for name, f in (("reactant", 0), ("top", 27), ("product", 59)):
    system.coordinates3 = Unpickle(os.path.join(D, "frame%d.pkl" % f))
    ExportSystem(os.path.join(D, "linb_%s.pdb" % name), system)
    print("written", name)
