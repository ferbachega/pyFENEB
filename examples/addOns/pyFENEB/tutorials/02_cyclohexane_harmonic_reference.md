# 02 · Cyclohexane, NEB and harmonic reference

Script: `02_cyclohexane_harmonic_reference.py`.

> **Not validated.** With the OPLS force field, the transition state found by this
> script is not a saddle point. Do not use its numbers as a reference yet.

## What the script does

It is a reference for tutorial 01, with the same force field and endpoints:

1. A potential-energy NEB (`ChainOfStatesOptimizePath`) from the same initial band,
   followed by a Baker saddle refinement of the highest image.
2. Harmonic free energies at the chair, the transition state and the twist-boat.
   Two quantities are computed:
   - a free energy of a point in carbon space, the harmonic limit of the tethered
     free energy that FENEB samples;
   - the usual RRHO basin free energy, which is a different quantity.

## Running it

```bash
cd $PDYNAMO3_HOME/examples/addOns/pyFENEB
python3 -u 02_cyclohexane_harmonic_reference.py
```

Parameters: `K_TETHER` (keep it equal to tutorial 01) and `T` (300 K).

## Output

The folder is `generatedFiles/reference/`: `reference.log` and `neb_band.ptGeo`.

## What to look at

- The NEB maximum in the log, which is about 96.6 kJ/mol (image 8) with OPLS.
- The Baker refinement stopped at a point 123.5 kJ/mol above the chair with no
  imaginary modes. That is not a saddle point, so the harmonic numbers are not
  yet a reference.

## Analysing in EasyHybrid

The reference does not write a FENEB run, so **FENEB Analysis** does not apply to
it. To inspect the NEB band, open `neb_band.ptGeo` in EasyHybrid as a trajectory.
