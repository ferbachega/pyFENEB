# Reproducing the 2026 FENEB convergence paper

J. F. Bachega, M. Klein, V. H. Carvalho-Silva, J. A. Semelak, N. J. DeYonker, D. A. Estrin, M. J. Field.
*Assessing Convergence and Restraint Effects in Free-Energy Nudged Elastic Bands.* Manuscript
submitted for publication (2026).

This folder holds the scripts and the small inputs. The pickled systems, initial bands and archived
results are in the Zenodo dataset ([10.5281/zenodo.25746045](https://doi.org/10.5281/zenodo.25746045)).
`fetch_data.py` downloads them and checks their SHA-256 sums before it unpacks them.

    python3 fetch_data.py          # systems/, systems_build/ (large files), archive/

You can reproduce the paper at three levels.

## Level 1: rebuild the tables and figures (minutes, no simulation)

    bash rebuild.sh

This needs Python 3 with NumPy and Matplotlib. It does not need pDynamo3, a network connection or pickle loading.
`rebuild.sh` does four things in turn:
1. checks the archive against its `SHA256SUMS`;
2. confirms that the scripts in `analysis/` match the ones in the archive;
3. runs `archive/rebuild.sh`;
4. ends with `Verified numerical tables, held-out folds, stopping controls, cycle, WHAM and extension.`

The archive README (`archive/README.md`) maps each figure and table to its data.

## Level 2: rerun single FENEB calculations (a workstation)

This level needs pDynamo3 with pyFENEB 0.2.0 (`install_pyfeneb.py` or `pip install`, see the main README).
EasyHybrid 3.4.0, which includes it, works too.

    export OMP_NUM_THREADS=1
    python3 run_feneb.py systems/01_butane --align 1 --production 2500 --iterations 300 --replica 1
    python3 run_feneb.py systems/03_alad_vacuum --align 1 --production 2500 --iterations 300

Each folder in `systems/` holds three things:
- `system.pkl`, the energy model;
- `band.ptGeo`, the initial band;
- `protocol.json`, the reaction coordinate space (Cartesian tethers, k = 1046 kJ mol⁻¹ Å⁻²) and the FENEB settings.

The settings are FIRE, improved tangent, redistribution, spring 10 and 300 K. The Langevin friction is 25 ps⁻¹, with 2 ps of equilibration and 5 ps of production per image and iteration. The iteration budget is fixed (forceTolerance 0).

Command-line options override the settings, as the campaign did:
- `--align` and `--production`;
- `--equilibration` and `--iterations`;
- `--seed` or `--replica r` (seed = protocol seed + 100000 r);
- `--atoms` for the RCS-size scan;
- `--images N`, which rebuilds the band from the endpoint structures for the enzymes;
- `--resume DIR`.

The run folder receives the same files EasyHybrid writes for the same calculation: `output.log`,
`feneb_history.jsonl`, `feneb.restart` and the trajectories. It also receives the report of the paper's stopping rule and quality checks in `convergence/`.
Open the folder in EasyHybrid (FENEB analysis) or run `python3 -m addOns.pyFENEB.FENEBConvergence <run>`.

| System | Images | RCS atoms | Level | Role in the paper |
|---|---|---|---|---|
| 01_butane | 25 | 4 | OPLS, vacuum | calibration |
| 02_cyclohexane | 15 | 6 | OPLS, vacuum | calibration |
| 03_alad_vacuum | 15 | 5 | AMBER (Semelak case 1), vacuum | calibration, equivalence (Fig. 2) |
| 04_ammonia | 25 | 4 | PM6, vacuum | calibration, stopping example (Fig. 3) |
| 05_malonaldehyde | 36 | 3 | RM1, vacuum | calibration |
| 06_formic_dimer | 29 | 6 | PM6, vacuum | calibration |
| 07_alad_water | 25 | 5 | ff14SB/TIP3P | calibration |
| 08_sn2_clch3cl_water | 29 | 3 | AM1/TIP3P | calibration |
| 08v_sn2_vacuum | 29 | 3 | AM1, vacuum | restraint transformation (Fig. 6), RCS size |
| 09_menshutkin_water | 28 | 3 | AM1/TIP3P | calibration |
| 10_glycine_water | 25 | 3 | PM6/TIP3P | umbrella comparison (Table 4) |
| 18_enzyme_linb | 60 | 13 | AM1/AMBER | LinB (Fig. 7) |
| 20_enzyme_tim | 25 | 3 | AM1/ff14SB | umbrella comparison (Table 4) |
| 21_enzyme_pgmase | 60 | 64 | AM1/d-PhoT/AMBER | β-PGM (Fig. 8) |

The cost depends on the system:
- one iteration of the vacuum MM systems takes seconds;
- the QC/MM systems in water need one core per image for hours;
- the enzymes need 60 cores for days.

## Level 3: rerun the campaign (a cluster)

`campaign/design.json` lists the 349 FENEB runs behind the paper:

| Group | Runs | What it is |
|---|---|---|
| calibration (p1, p1b, p2_s1–p2_s3, p2x) | 320 | the quality archive; 160 of these are the stopping-rule runs |
| chloride_vacuum | 2 | — |
| rcs_size | 21 | — |
| enzyme | 6 | — |

`make_campaign.py` writes one command per run and, with `--slurm`, a job-array script:

    python3 campaign/make_campaign.py --group calibration/p1 --system 01_butane --out runs.txt \
            --slurm campaign/array.slurm
    sbatch runs.txt.slurm         # after setting partition, account and the pDynamo3 environment

The run folders keep the campaign tags (`s01_al1_spu_n2500_eq2000_ep0_it300_s1`: alignment, spacing,
production steps, equilibration steps, endpoints, iterations, seed index). Replicas use the seed of the
original run, but you should expect statistically equivalent results, not identical numbers:
- the number of parallel processes can change the order of the floating-point sums;
- the campaign ran development versions of pyFENEB, which preceded the 0.2.0 release.

Some runs used options that are not in pyFENEB 0.2.0:
- adaptive spacing (`spa` in the tag; variables `FENEB_KEEP_SPACING`, `FENEB_ADAPTIVE_SPACING`);
- free endpoints (`ep1`; `FENEB_FREE_ENDPOINTS`).

These options came from a patched copy of the code, which `campaign/original/feneb_keepspacing.patch` records. The patch applies to `Band.py` and `FENEBOptimize.py` of the 2026-11-26 development version.
To repeat those runs, apply the patch to a separate copy and put that copy first on `PYTHONPATH`. To leave them out, pass `--native`.
The calibration (Section 5 and Fig. 3) uses the uniform-spacing runs. The paper excludes the early adaptive-spacing runs of the vacuum systems.

`campaign/original/` holds the scripts that ran the campaign: `make_runs.py`, `scheduler.py`, `batch.slurm`, `collect.py`, `evaluate.py`, `rulecheck.py` and `qeval.py`.
They ran through the EasyHybrid remote runner. The cluster paths are now placeholders. These scripts are kept to document what was done; `run_feneb.py` and `make_campaign.py` replace them.

## Umbrella sampling, BAR and the restraint transformation

`validation/` holds the scripts of the reference calculations:
- `us_setup.py`, `us_setup2.py`, `us_window.py` and `us_wham.py` for umbrella sampling;
- `bar_setup.py` and `bar_analyze.py` for stratified BAR along FENEB bands with the FENEB tether;
- `release_window.py`, `release_analyze.py` and `config.json` for the tether-release cycle of the chloride exchange (Fig. 6);
- `asymmetric/`, the PM6 Br⁻ + CH₃Cl band.

The setup scripts read the build folders, so give `systems_build` as the systems directory. `fetch_data.py` places the equilibrated systems and scans used there.

    python3 validation/us_setup.py systems_build us_runs
    python3 validation/us_window.py us_runs/s01_butane/config.json 0     # one window; loop over all
    python3 validation/us_wham.py us_runs/s01_butane/config.json

The archived results of these calculations are in `archive/data/us`, `archive/data/umbrella` and
`archive/data/replicas`.

The FENEB update-scheme comparison (Fig. 2, Table 2) runs from the archive:
`bash archive/scripts/equivalence/run_all.sh`, with `PDYNAMO3_HOME` set. It also uses the MALBECC tutorial inputs in `archive/tutorial_package`.

## Building the systems

`systems_build/` holds the scripts and inputs that built each system from structures and force fields.
These are AmberTools (tleap, sqm) and pDynamo3, with `qcmm_tools.py` and `solution_build.py`. See
`systems_build/README.md`. You do not need to rebuild: `systems/` holds the systems that were used.

## Notes

- `tools/export_systems.py` produced `systems/` from the original EasyHybrid jobs. Before export it removed local paths from the systems' metadata; the energy models are unchanged.
- The alanine dipeptide inputs of `03_alad_vacuum` come from the MALBECC FENEB tutorial
  (https://github.com/MALBECC/feneb) and are redistributed with the authors' permission (see `NOTICE`).
- Only load pickled systems from this dataset or another source you trust.
