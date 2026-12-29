import sys; sys.path.insert(0, "..")
import qcmm_tools as T
# atoms: 0 C1, 1 CL1 (leaving), 2-4 H, 5 Cl- (nucleophile)
T.build("sn2.prmtop", "sn2.inpcrd", qcAtoms=range(6), charge=-1, hamiltonian="am1", centerAtoms=[0], freeRadius=14.0, out="sn2_am1.pkl")
