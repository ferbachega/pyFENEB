import sys; sys.path.insert(0, "..")
import qcmm_tools as T
# atoms: 0 C1, 1 CL1 (leaving), 2-4 H, 5 N1 (nucleophile), 6-8 HN
T.build("men.prmtop", "men.inpcrd", qcAtoms=range(9), charge=0, hamiltonian="am1", centerAtoms=[0], freeRadius=14.0, out="men_am1.pkl")
