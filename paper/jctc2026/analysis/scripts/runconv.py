import sys, types, importlib.util
import os
P=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),"software","")
for n in ("addOns","addOns.pyFENEB"):
    m=types.ModuleType(n); m.__path__=[]; sys.modules[n]=m
def load(name):
    s=importlib.util.spec_from_file_location("addOns.pyFENEB."+name,P+name+".py"); m=importlib.util.module_from_spec(s); sys.modules[s.name]=m; s.loader.exec_module(m); setattr(sys.modules["addOns.pyFENEB"],name,m); return m
load("MeanForce"); load("FENEBAnalysis"); C=load("FENEBConvergence")
sys.exit(C.main(sys.argv[1:]))
