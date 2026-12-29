#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""FENEB example, case 1 (ALAD in vacuo): barrier and free energy profile of a
finished FENEB run, read with the add-on's own analysis module (FENEBAnalysis).

FENEB_Optimize writes, for every iteration, the free energy profile along the
band (freeEnergies, in kJ/mol, relative to the first image) and the restraint
statistics. This script reads them back and reports:
  * the barrier of the last iteration (maximum of the profile);
  * the barrier averaged over the default window (the last 20 iterations),
    with its standard error (block bootstrap, FENEBAnalysis.ProfileStatistics).

Parameters you can change (below):
  RUN_FOLDER  the FENEB run to analyse: a folder written by 03_alad_vacuum_default.py
              or 05_alad_vacuum_paper.py. Default: the default protocol, seed 1.

Run after 03_alad_vacuum_default.py. Output: printed to the log only.
"""
import os

import pBabel  # noqa: F401  (pBabel before pMolecule, as in the other examples)
try:                                   # . installed into pDynamo3 (install_pyfeneb.py)
    from addOns.pyFENEB import FENEBAnalysis as FA
except ImportError:                    # . pip install / PYTHONPATH to the clone
    from pyFENEB import FENEBAnalysis as FA

from Definitions import outPath

# . Parameters you can change.
RUN_FOLDER = os.path.join(outPath, "easyhybrid_default_s1")

run = FA.LoadRun(RUN_FOLDER)
first, last = FA.DefaultWindow(run)
stats = FA.ProfileStatistics(run, first, last)
barrier = stats["barrier"]

profileS, profileA = run.profiles[-1]          # . last iteration: arc length (A), free energy (kJ/mol)
lastBarrier = float(max(profileA)) / FA.KCAL

print("Run folder:", RUN_FOLDER)
print("Iterations in the run:", len(run), " converged:", run.converged)
print("Barrier, last iteration: {:.2f} kcal/mol".format(lastBarrier))
print("Barrier, mean over iterations {}-{}: {:.2f} +- {:.2f} kcal/mol".format(
      first, last, barrier["mean"] / FA.KCAL, barrier["se"] / FA.KCAL))
print("Profile of the last iteration (kcal/mol):", [round(float(a) / FA.KCAL, 2) for a in profileA])
