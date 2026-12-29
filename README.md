# pyFENEB

Free-energy nudged elastic band (FENEB) for [pDynamo3](https://github.com/pdynamo/pDynamo3).
FENEB optimizes a reaction path as a chain of images in a reaction-coordinate
space (RCS). Each image is sampled by restrained Langevin dynamics, and the mean
restraint force drives a nudged-elastic-band optimization on the free-energy
surface (Semelak, Zeida, Foglia & Estrin, *J. Chem. Theory Comput.* 2023, 19,
6273–6293).

pyFENEB adds to that method:

- RCS from internal coordinates (distances, angles, dihedrals) or Cartesian
  tethers on selected atoms;
- FIRE or the step rule of the original formulation, improved tangent,
  re-spacing of the band, superposition of the images (`alignImages`);
- independent random streams per image and iteration, restart and continuation;
- `FENEBConvergence`: a stopping rule on the free energies (barrier and reaction
  free energy over a window of iterations) and quality checks of the band
  (end points, spacing, overlap, path stability), with a text report.

The package uses only the pDynamo3 core (`pCore`, `pBabel`, `pMolecule`,
`pScientific`, `pSimulation`) and numpy. It is also the FENEB engine of
[EasyHybrid](https://github.com/ferbachega/EasyHybrid3).

## Requirements

- pDynamo3, compiled (see its README). Tested with pDynamo3 3.1.2 (GitHub
  `main`, December 2026).
- numpy.
- The pDynamo3 environment variables: `PDYNAMO3_HOME`, `PDYNAMO3_PARAMETERS`,
  `PDYNAMO3_SCRATCH` and `PYTHONPATH` (written by the pDynamo3 installation to
  `installation/shellScripts/environment_bash.com`).

## Installation

### Option A: into the pDynamo3 tree (recommended)

This is how pDynamo3 add-ons are installed. The package is imported as
`addOns.pyFENEB`, and the examples join the pDynamo3 examples.

```bash
git clone https://github.com/ferbachega/pyFENEB
cd pyFENEB
python3 install_pyfeneb.py $PDYNAMO3_HOME --check
```

The script copies two folders and touches nothing else:

```
<pDynamo3>/addOns/pyFENEB/             <- addOns/pyFENEB
<pDynamo3>/examples/addOns/pyFENEB/    <- examples/addOns/pyFENEB
```

`--check` imports the package and runs three iterations of the cyclohexane
example (seconds). Other options:

```bash
python3 install_pyfeneb.py $PDYNAMO3_HOME --link        # symbolic links, for development
python3 install_pyfeneb.py $PDYNAMO3_HOME --uninstall   # remove both folders
```

The installed version is written to `<pDynamo3>/addOns/pyFENEB/INSTALLED`.

### Option B: without writing into the pDynamo3 tree

Use this when the pDynamo3 tree is shared or read-only (clusters). The package
is imported as `pyFENEB`.

```bash
pip install git+https://github.com/ferbachega/pyFENEB        # pip >= 23
```

or, without pip, put the clone on the path:

```bash
export PYTHONPATH=$PYTHONPATH:/path/to/pyFENEB/addOns
```

pDynamo3 must still be on `PYTHONPATH`. The examples accept both forms of import.

## Quick start

```python
import pBabel                                      # . before pMolecule
from addOns.pyFENEB import FENEBCoordinate, FENEB_Optimize, FENEBConvergence
# from pyFENEB import ...                          # . option B

# . system: a pDynamo3 System with its energy model; reactant: Coordinates3 of the reactant;
# . bandCoordinates: list of Coordinates3 along the initial path (e.g. an interpolation).
rcs    = FENEBCoordinate.MultipleTether("RC1", atomIndices, 1000.0, reactant)   # . k in kJ mol-1 A-2 (E = k dx^2)
images = [rcs.ValueFromCoordinates(c) for c in bandCoordinates]

report = FENEB_Optimize(system, [rcs], images, initialCoordinates=bandCoordinates,
                        maxIterations=60, forceTolerance=0.0,          # . fixed length; the force is a diagnostic
                        alignImages=True,                                # . no fixed atoms, no periodic box
                        trajectoryDirectory="feneb_run", progress=True)

result, files = FENEBConvergence.Analyse("feneb_run")                    # . stopping rule and quality checks
print(result["status"], result.get("qualityVerdict"))
```

From the command line, on any run folder (it reads `feneb_history.jsonl`):

```bash
python3 -m addOns.pyFENEB.FENEBConvergence feneb_run [--preset standard|exploratory|reference]
```

`examples/addOns/pyFENEB/01_cyclohexane_feneb.py` is a complete, commented run.

## Recommended protocol

1. Choose the RCS from the reaction, not from the QC region: the atoms whose
   positions change, a few beyond them, and nothing that only rotates.
2. With Cartesian tethers and no fixed atoms or periodic box, set
   `alignImages=True`. With fixed atoms or a periodic box, leave it off (the
   frame is already defined).
3. Use enough images that neighbouring free energies differ by at most about 4 kT
   (quality check Q3a).
4. Run a fixed number of iterations (at least 40) and apply `FENEBConvergence`.
   The force tolerance (2.5 kcal mol⁻¹ Å⁻¹ in the original formulation) is logged
   as a diagnostic; it is not a reliable stopping criterion.
5. Report the window mean, its uncertainty and the quality verdict. A converged
   band with a quality warning gives stable but possibly biased numbers.
6. The profile A(z) is the free energy of the restrained ensemble. It differs from
   a potential of mean force along one coordinate by a transverse entropy term,
   which grows with the size of the RCS.

## Examples

`examples/addOns/pyFENEB/` contains cyclohexane (OPLS) and alanine dipeptide
(AMBER, in vacuo and in water). Its README gives the run order, timings and
expected results.

## Citation

If you use pyFENEB, please cite the original method and this implementation
(see `CITATION.cff`):

- J. A. Semelak, A. Zeida, N. Foglia, D. A. Estrin. Minimum free energy pathways
  of reactive processes with nudged elastic bands. *J. Chem. Theory Comput.*
  2023, 19, 6273–6293. doi:10.1021/acs.jctc.3c00366
- J. F. Bachega, M. Klein, V. H. Carvalho-Silva, J. A. Semelak, N. J. DeYonker, D. A. Estrin, M. J. Field. Assessing Convergence and Restraint Effects in Free-Energy Nudged Elastic Bands.
  Manuscript submitted for publication (2026). The scripts and inputs that
  reproduce that paper are in [`paper/feneb_convergence_2026`](paper/feneb_convergence_2026/README.md);
  data at doi:10.5281/zenodo.25746045.
- J. F. Bachega. pyFENEB: free-energy nudged elastic band for pDynamo3,
  version 0.2.0 (2026). doi:10.5281/zenodo.25746049

## License

GPL-3.0-or-later (`LICENSE`), as pDynamo3 and EasyHybrid. Third-party input
files are listed in `NOTICE`.

## Version

See `VERSION` and `CHANGELOG.md`.
