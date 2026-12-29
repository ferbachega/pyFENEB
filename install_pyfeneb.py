#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Install the pyFENEB add-on into a pDynamo3 tree.

    python3 install_pyfeneb.py /path/to/pDynamo3              # install (copy)
    python3 install_pyfeneb.py /path/to/pDynamo3 --check      # install and run a quick check
    python3 install_pyfeneb.py /path/to/pDynamo3 --link       # symbolic links instead of copies (development)
    python3 install_pyfeneb.py /path/to/pDynamo3 --uninstall  # remove what this script installed

If the path is omitted, $PDYNAMO3_HOME is used.

What it does:
  * copies addOns/pyFENEB          -> <pDynamo3>/addOns/pyFENEB
  * copies examples/addOns/pyFENEB -> <pDynamo3>/examples/addOns/pyFENEB
  * writes the installed version to <pDynamo3>/addOns/pyFENEB/INSTALLED
  * with --check: imports the package and runs 3 iterations of the cyclohexane example
    (a smoke test of a few minutes at most; run the example without options for the full result).

After installation the package is imported as `addOns.pyFENEB`, like the other
pDynamo3 add-ons.

Requirements: a compiled pDynamo3 tree (the core modules pCore, pBabel, pMolecule,
pSimulation, pScientific), numpy, and the environment variables of that tree
(PDYNAMO3_HOME, PDYNAMO3_PARAMETERS, PDYNAMO3_SCRATCH, PYTHONPATH). Existing
folders of the same names are replaced; nothing else in the tree is touched.
"""
import argparse
import datetime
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
MARKER = "INSTALLED"


def Version():
    with open(os.path.join(HERE, "VERSION")) as handle:
        return handle.read().strip()


def PDynamoVersion(root):
    """Version string of the pDynamo3 tree (pCore/Version.py), or 'unknown'."""
    try:
        with open(os.path.join(root, "pCore", "Version.py")) as handle:
            for line in handle:
                if line.strip().startswith("__version__"):
                    return line.split("=", 1)[1].strip().strip("\"'")
    except OSError:
        pass
    return "unknown"


def CheckTree(root):
    if not os.path.isfile(os.path.join(root, "pCore", "__init__.py")):
        sys.exit("Not a pDynamo3 tree (pCore not found): {}".format(root))
    if not os.path.isdir(os.path.join(root, "addOns")):
        sys.exit("No addOns folder in the pDynamo3 tree: {}".format(root))


def Remove(path):
    if os.path.islink(path) or os.path.isfile(path):
        os.remove(path)
    elif os.path.isdir(path):
        shutil.rmtree(path)


def Install(root, link=False):
    CheckTree(root)
    try:
        import numpy  # noqa: F401
    except ImportError:
        sys.exit("numpy is required (pip install numpy).")
    for source, target in PARTS:
        src = os.path.join(HERE, source)
        dst = os.path.join(root, target)
        Remove(dst)
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        if link:
            os.symlink(src, dst, target_is_directory=True)
        else:
            shutil.copytree(src, dst, ignore=IGNORE)
        print("installed", dst, "(link)" if link else "")
    if not link:
        with open(os.path.join(root, "addOns", "pyFENEB", MARKER), "w") as handle:
            handle.write("pyFENEB {}\npDynamo3 {}\ninstalled {}\nsource {}\n".format(
                Version(), PDynamoVersion(root), datetime.date.today().isoformat(), HERE))
    print("pyFENEB {} installed into pDynamo3 {} at {}".format(Version(), PDynamoVersion(root), root))


def Uninstall(root):
    CheckTree(root)
    for _, target in PARTS:
        dst = os.path.join(root, target)
        if os.path.lexists(dst):
            Remove(dst)
            print("removed", dst)
        else:
            print("not present", dst)


def Check(root):
    env = dict(os.environ)
    env["PDYNAMO3_HOME"] = root
    env.setdefault("PDYNAMO3_PARAMETERS", os.path.join(root, "parameters"))
    env.setdefault("PDYNAMO3_SCRATCH", os.path.join(root, "scratch"))
    os.makedirs(env["PDYNAMO3_SCRATCH"], exist_ok=True)
    env["PYTHONPATH"] = root + os.pathsep + env.get("PYTHONPATH", "")
    probe = ("import pBabel, pMolecule; from addOns.pyFENEB import FENEB_Optimize; "
             "from addOns.pyFENEB import FENEBConvergence; print('import OK')")
    subprocess.run([sys.executable, "-c", probe], check=True, env=env)
    example = os.path.join(root, "examples", "addOns", "pyFENEB", "01_cyclohexane_feneb.py")
    subprocess.run([sys.executable, "-u", example, "--iterations", "3"], check=True, env=env, cwd=os.path.dirname(example))
    print("check OK")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("pdynamo3", nargs="?", default=os.environ.get("PDYNAMO3_HOME"),
                        help="root of the pDynamo3 tree (default: $PDYNAMO3_HOME)")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--link", action="store_true", help="symbolic links instead of copies")
    group.add_argument("--uninstall", action="store_true", help="remove the installed folders")
    parser.add_argument("--check", action="store_true", help="run a quick check after installing")
    parser.add_argument("--version", action="version", version="pyFENEB " + Version())
    args = parser.parse_args()
    if not args.pdynamo3:
        parser.error("give the pDynamo3 path or set PDYNAMO3_HOME")
    root = os.path.abspath(os.path.expanduser(args.pdynamo3))
    if args.uninstall:
        Uninstall(root)
    else:
        Install(root, link=args.link)
        if args.check:
            Check(root)
