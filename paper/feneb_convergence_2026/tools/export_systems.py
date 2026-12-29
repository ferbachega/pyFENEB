"""Export the FENEB systems of the 2026 FENEB convergence paper into the layout read by run_feneb.py.

This is the script that produced the "systems" archive deposited with the paper. It is kept
for transparency; users download the archive (fetch_data.py) instead of running it.

For each system it writes <out>/<NN_name>/
    system.pkl       the pDynamo system (energy model included)
    band.ptGeo/      the initial band, one frame per image
    protocol.json    the reaction coordinate space and the FENEB settings, as plain JSON

The settings come from the EasyHybrid job (parameters.pkl) that served as the base of the
calibration campaign or of the enzyme runs. Run with pDynamo3 and pyFENEB importable:

    python3 export_systems.py <paper folder> <out folder>
"""
import json
import os
import pickle
import shutil
import sys

SETTINGS = ("equilibrationSteps", "productionSteps", "timeStep", "temperature", "collisionFrequency",
            "maxIterations", "forceTolerance", "springForceConstant", "optimizer", "bandScheme", "tangent",
            "convergenceWindow", "profileAveragingIterations", "forceMetric", "alignImages", "projection",
            "stepRule", "seed", "ptResFrequency", "ptGeoFrequency", "writeGeometryTrajectory")

HPC = "systems/feneb_hpc/jobs/20261225-001453-"
# . folder, source job (relative to the paper folder), role in the paper, overrides
SYSTEMS = [
    ("01_butane", HPC + "s01", "calibration (9 systems)", {}),
    ("02_cyclohexane", HPC + "s02", "calibration", {}),
    ("03_alad_vacuum", HPC + "s03", "calibration; equivalence of band updates (Fig. 2)", {}),
    ("04_ammonia", HPC + "s04", "calibration; stopping example (Fig. 3)", {}),
    ("05_malonaldehyde", HPC + "s05", "calibration", {}),
    ("06_formic_dimer", HPC + "s06", "calibration", {}),
    ("07_alad_water", HPC + "s07", "calibration", {}),
    ("08_sn2_clch3cl_water", HPC + "s08", "calibration (aqueous chloride exchange)", {}),
    ("08v_sn2_vacuum", None, "chloride exchange in vacuo: restraint transformation (Fig. 6)", {}),
    ("09_menshutkin_water", HPC + "s09", "calibration", {}),
    ("10_glycine_water", HPC + "s10", "comparison with umbrella sampling (Table 4)", {}),
    ("18_enzyme_linb", "FENEB_JCTC_v4/inputs/linb", "enzyme: LinB (Fig. 7)", {}),
    ("20_enzyme_tim", HPC + "s20", "comparison with umbrella sampling (Table 4)", {}),
    ("21_enzyme_pgmase", "FENEB_JCTC_v4/inputs/pgm", "enzyme: beta-PGM (Fig. 8)", {}),
]


def coordinate(rc):
    out = {"type": rc.get("rc_type"), "atoms": [int(a) for a in rc["ATOMS"]],
           "force_constant": float(rc["force_constant"])}
    if rc.get("ATOM_NAMES"):
        out["atom_names"] = list(rc["ATOM_NAMES"])
    if out["type"] != "cartesian_tether":
        raise ValueError("unexpected coordinate type {}".format(out["type"]))
    return out


def anonymise(path):
    """ Remove local paths from the metadata of a pickled system (EasyHybrid's e_* attributes, the MM
        parameter set path); the model itself is untouched. """
    from pBabel import ExportSystem, ImportSystem
    system = ImportSystem(path)

    def clean(value):
        if isinstance(value, str):
            if value.startswith(("/home/", "/scratch/", "/tmp/")):
                return "" if value.rstrip("/").count("/") <= 2 else os.path.basename(value)   # . home folders -> ""
            return value
        if isinstance(value, dict):
            return {k: clean(v) for k, v in value.items()}
        if isinstance(value, (list, tuple)):
            return type(value)(clean(v) for v in value)
        return value
    for key in [k for k in vars(system) if k.startswith("e_")]:
        setattr(system, key, clean(getattr(system, key)))
    mm = getattr(system, "_mmModel", None) or getattr(system, "mmModel", None)
    for key, value in (vars(mm).items() if hasattr(mm, "__dict__") else ()):
        if isinstance(value, str) and value.startswith(("/home/", "/scratch/")):
            low = value.lower()
            setattr(mm, key, value[low.index("forcefields"):] if "forcefields" in low else os.path.basename(value))
    ExportSystem(path, system)


def write_band_from_coordinates(system_pkl, frames, path):
    """ ptGeo folder from a list of Coordinates3 (enzyme runs started from reactant/product). """
    from pBabel import ExportTrajectory, ImportSystem
    from pCore import Clone
    system = ImportSystem(system_pkl)
    trajectory = ExportTrajectory(path, Clone(system), log=None)
    trajectory.WriteHeader()
    for c3 in frames:
        trajectory.owner.coordinates3 = c3
        trajectory.WriteOwnerData()
    trajectory.WriteFooter()
    trajectory.Close()


def main(paper, out):
    os.makedirs(out, exist_ok=True)
    index = []
    for name, source, role, extra in SYSTEMS:
        target = os.path.join(out, name)
        if os.path.isdir(target):
            shutil.rmtree(target)
        os.makedirs(target)
        if name == "08v_sn2_vacuum":
            # . base protocol of the vacuum chloride exchange runs (campaign phase p4v): the 29-frame
            #   AM1 scan as initial band, Cl-C-Cl tethered, the settings of the other campaign bases
            src = os.path.join(paper, "FENEB_JCTC_v4/inputs/sn2")
            shutil.copyfile(os.path.join(src, "system.pkl"), os.path.join(target, "system.pkl"))
            shutil.copytree(os.path.join(src, "start.ptGeo"), os.path.join(target, "band.ptGeo"))
            base = pickle.load(open(os.path.join(paper, HPC + "s08", "parameters.pkl"), "rb"))
            p = dict(base)
            p.update(numberOfImages=29, seed=20261327008, maxIterations=300, productionSteps=2500, alignImages=True)
            rcs = {"type": "cartesian_tether", "atoms": [1, 0, 5], "atom_names": ["Cl1", "C0", "Cl5"],
                   "force_constant": 1046.0}
            images = 29
        else:
            src = os.path.join(paper, source)
            p = pickle.load(open(os.path.join(src, "parameters.pkl"), "rb"))
            shutil.copyfile(os.path.join(src, "system.pkl"), os.path.join(target, "system.pkl"))
            band = os.path.join(src, "input", "band.ptGeo")
            if os.path.isdir(band):
                shutil.copytree(band, os.path.join(target, "band.ptGeo"))
            elif os.path.isdir(os.path.join(src, "initial_band.ptGeo")):
                shutil.copytree(os.path.join(src, "initial_band.ptGeo"), os.path.join(target, "band.ptGeo"))
            else:
                raise FileNotFoundError("no initial band in " + src)
            rcs = coordinate(p["RC1"])
            images = int(p["numberOfImages"])
            if p.get("input_type") == 3:
                # . enzyme runs: the band was the linear RCS interpolation between these two structures;
                #   run_feneb.py --images N rebuilds it for another image count
                write_band_from_coordinates(os.path.join(target, "system.pkl"),
                                            [p["reac_coordinates"], p["prod_coordinates"]],
                                            os.path.join(target, "endpoints.ptGeo"))
        anonymise(os.path.join(target, "system.pkl"))
        settings = {k: p[k] for k in SETTINGS if k in p}
        settings.update(extra)
        frames = len([f for f in os.listdir(os.path.join(target, "band.ptGeo")) if f.startswith("frame")])
        if frames != images:
            raise ValueError("{}: {} frames in the band, {} images in the protocol".format(name, frames, images))
        protocol = {"name": name, "role": role, "system": "system.pkl", "band": "band.ptGeo", "images": images,
                    "endpoints": "endpoints.ptGeo" if os.path.isdir(os.path.join(target, "endpoints.ptGeo")) else None,
                    "coordinates": [rcs], "feneb": settings,
                    "source": source or "FENEB_JCTC_v4/inputs/sn2 + campaign base s08 settings (phase p4v)",
                    "notes": "Calibration runs vary alignImages, productionSteps, maxIterations and seed around these "
                             "settings (make_campaign.py). Enzyme runs: unaligned, fixed budget."}
        with open(os.path.join(target, "protocol.json"), "w") as handle:
            json.dump(protocol, handle, indent=1)
        index.append({"name": name, "role": role, "images": images, "rcs_atoms": len(rcs["atoms"])})
        print("{:24s} {:3d} images, RCS {:2d} atoms".format(name, images, len(rcs["atoms"])))
    with open(os.path.join(out, "systems.json"), "w") as handle:
        json.dump(index, handle, indent=1)


if __name__ == "__main__":
    main(os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]))
