# 04 · Barrier and free-energy profile of a finished run

Script: `04_alad_vacuum_barrier.py`. Run it **after** tutorial 03.

## What it does

It reads the history of a FENEB run and reports:

- the barrier of the last iteration (the maximum of the profile);
- the barrier averaged over the default window (the last 20 iterations), with its
  standard error from a block bootstrap.

It uses the analysis module of the add-on (`FENEBAnalysis`), so it gives the same
numbers as the EasyHybrid window.

## Running it

```bash
cd $PDYNAMO3_HOME/examples/addOns/pyFENEB
python3 -u 04_alad_vacuum_barrier.py
```

Parameter: `RUN_FOLDER`, the run to analyse. By default it is the default
protocol, seed 1 (tutorial 03). It can also be the run of tutorial 05.

The output is printed only; no files are written.

## Expected result (run of tutorial 03)

- Barrier at the last iteration: **8.80 kcal/mol**.
- Barrier over the last 20 iterations: **8.38 ± 0.20 kcal/mol**.

The error here is the standard error of the average, which is smaller than the
spread of 0.68 kcal/mol seen in the window itself.

## Analysing in EasyHybrid

The same numbers appear in **Analysis > FENEB Analysis**:

1. Open `easyhybrid_default_s1/`.
2. In the **Profile** tab, the range fields show the averaging window (first and
   last iteration). The default is the last 20. The barrier plot shows the value
   per iteration.
3. The error printed by the script comes from the same statistics module the
   window uses. Check the **Profile** plot against the script's numbers; if they
   differ, the averaging range is probably not the same.

Use **View > Energy unit** to switch between kcal/mol and kJ/mol.
