# Building the systems of the paper

These scripts built the systems in `../systems/` (the Zenodo archive), using pDynamo3 and, for the solution and enzyme systems, AmberTools.
Rebuilding is optional: run_feneb.py uses the archived systems.
The large inputs listed in `../.gitignore` come with the systems archive (`python3 ../fetch_data.py`). These are the prmtop files and the PDB files of the enzyme. So do the equilibrated systems and restrained scans that the umbrella-sampling setups read.

Shared code:
- `qcmm_tools.py`: build, equilibrate, and run a restrained scan or drive, written as `.ptGeo` plus a `.dat` table. It finds AmberTools through the `AMBERSH` environment variable, the path of `amber.sh`.
- `solution_build.py`: RDKit fragments → GAFF2 → tleap → pDynamo → 10 ps restrained equilibration → drive.

Run each `build.py` from its folder.

| Folder | System | Level | Atoms (free) | QC atoms / charge | Initial path |
|---|---|---|---|---|---|
| 01_butane | butane anti → gauche | OPLS, vacuum | 14 | MM | dihedral scan 180 → 60° |
| 02_cyclohexane | chair → twist-boat | OPLS, vacuum | 18 | MM | 15-image tethered band from restrained minimizations (`FENEBCyclohexaneCommon.py`) |
| 03_alad_vacuum | alanine dipeptide C7eq → C7ax (Semelak et al. case 1) | AMBER prmtop of the MALBECC tutorial | 22 | MM | the authors' optimized extremes, 15 images |
| 04_ammonia | NH₃ inversion | PM6, vacuum | 4 | 4 / 0 | improper dihedral +37.6 → −37.6° |
| 05_malonaldehyde | intramolecular proton transfer | RM1, vacuum | 9 | 9 / 0 | x = d(O4–H8) − d(H8–O0), −0.70 → 0.70 Å |
| 06_formic_dimer | double proton transfer | PM6, vacuum | 10 | 10 / 0 | concerted drive of both protons |
| 07_alad_water | alanine dipeptide C_I → C_II (Semelak case 2) | ff14SB/TIP3P | 4141 (1198) | MM | 25 restrained minimizations along (φ, ψ) through (5, −80) |
| 08_sn2_clch3cl_water | Cl⁻ + CH₃Cl | AM1/TIP3P | 4863 (1167) | 6 / −1 | x = d(Cl1–C) − d(C–Cl5), −1.4 → 1.4 Å |
| 08v_sn2_vacuum | Cl⁻ + CH₃Cl in vacuo | AM1 | 6 | 6 / −1 | collinear complex (x = −1.09), 29-frame scan; built from 08 |
| 09_menshutkin_water | NH₃ + CH₃Cl (Semelak case 3) | AM1/TIP3P | 4695 (1185) | 9 / 0 | x = d(Cl1–C) − d(C–N), −1.1 → 1.6 Å, Cl–C–N ≥ 165° (`scan_fixed.py`) |
| 10_glycine_water | glycine neutral → zwitterion | PM6/TIP3P | 3472 (1192) | 10 / 0 | x = d(O–H) − d(H–N), −0.9 → 0.9 Å |
| 20_enzyme_tim | triosephosphate isomerase (PDB 1NEY), Glu165 abstracts the DHAP pro-R proton | AM1/ff14SB/GAFF2, 26 Å water cap | 11271 (3136) | 35 / −3 | x = d(C3–H) − d(H–OE2), −1.82 → 1.0 Å |

18_enzyme_linb and 21_enzyme_pgmase came from EasyHybrid projects (QC/MM set-up, reactant and product optimized in EasyHybrid). Their systems and endpoint structures are in the archive, in `systems/<name>/system.pkl` and `endpoints.ptGeo`, with no build script.

Common settings of the solution systems:
- AMBER topology from tleap: GAFF2 + AM1-BCC for small molecules, ff14SB for the peptide, TIP3P, cubic box;
- imported into pDynamo3;
- QC/MM with `NBModelCutOff.WithDefaults()` (8/12 Å), no periodic boundaries;
- residues with any atom farther than 14 Å from the solute centre are fixed.

The scan energies are restrained-minimization values. They only provide endpoints and a starting band, not free energies.

The alanine dipeptide files of 03_alad_vacuum come from the MALBECC FENEB tutorial
(https://github.com/MALBECC/feneb). They are redistributed with the authors' permission (see `NOTICE` in the repository root).
