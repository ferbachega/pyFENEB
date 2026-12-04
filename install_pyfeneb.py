#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Install the pyFENEB add-on into a pDynamo3 tree.

    python3 install_pyfeneb.py /path/to/pDynamo3            # install
    python3 install_pyfeneb.py /path/to/pDynamo3 --check    # install and run a quick check

What it does:
  * copies addOns/pyFENEB        -> <pDynamo3>/addOns/pyFENEB
  * copies examples/addOns/pyFENEB -> <pDynamo3>/examples/addOns/pyFENEB
  * with --check: imports the package and runs the cyclohexane example (about a minute).

Requirements: a working pDynamo3 tree (the core modules pCore, pBabel, pMolecule,
pSimulation, pScientific) and the environment variables of that tree
(PDYNAMO3_HOME, PDYNAMO3_PARAMETERS, PDYNAMO3_SCRATCH, PYTHONPATH). Existing
files of the same names are replaced; nothing else in the tree is touched.
"""
import argparse
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PARTS = [
    (os.path.join("addOns", "pyFENEB"), os.path.join("addOns", "pyFENEB")),
    (os.path.join("examples", "addOns", "pyFENEB"), os.path.join("examples", "addOns", "pyFENEB")),
]
IGNORE = shutil.ignore_patterns("__pycache__", "*.pyc")


def install(pdynamoHome):
    if not os.path.isfile(os.path.join(pdynamoHome, "pCore", "__init__.py")):
        sys.exit("Not a pDynamo3 tree (pCore not found): {}".format(pdynamoHome))
    for source, target in PARTS:
        src = os.path.join(HERE, source)
        dst = os.path.join(pdynamoHome, target)
        if os.path.isdir(dst):
            shutil.rmtree(dst)
        shutil.copytree(src, dst, ignore=IGNORE)
        print("installed", dst)


def check(pdynamoHome):
    env = dict(os.environ)
    env["PDYNAMO3_HOME"] = pdynamoHome
    env.setdefault("PDYNAMO3_PARAMETERS", os.path.join(pdynamoHome, "parameters"))
    env.setdefault("PDYNAMO3_SCRATCH", os.path.join(pdynamoHome, "scratch"))
    env["PYTHONPATH"] = pdynamoHome + os.pathsep + env.get("PYTHONPATH", "")
    probe = "import pBabel, pMolecule; from addOns.pyFENEB import FENEB_Optimize; print('import OK')"
    subprocess.run([sys.executable, "-c", probe], check=True, env=env)
    example = os.path.join(pdynamoHome, "examples", "addOns", "pyFENEB", "01_cyclohexane_feneb.py")
    subprocess.run([sys.executable, "-u", example], check=True, env=env, cwd=os.path.dirname(example))
    print("check OK")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("pdynamo3", help="root of the pDynamo3 tree to install into")
    parser.add_argument("--check", action="store_true", help="run a quick check after installing")
    args = parser.parse_args()
    root = os.path.abspath(os.path.expanduser(args.pdynamo3))
    install(root)
    if args.check:
        check(root)
