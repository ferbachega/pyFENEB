"""Write the commands that repeat the FENEB calculations of the 2026 FENEB convergence paper.

    python3 make_campaign.py [--group PREFIX] [--system NAME] [--tag REGEX] [--systems DIR] [--out runs.txt]
                             [--slurm TEMPLATE]

design.json lists every FENEB run behind the paper (349 runs): the calibration campaign (phases p1, p1b,
p2_s1..3, p2x; the 320 runs of the quality archive), the chloride exchange in vacuo (p4v), the RCS-size scan
(p5rcs) and the enzyme bands. Each line written is one call of run_feneb.py, preceded by the environment
variables of the run. The run folders keep the campaign tags, so the analysis can be repeated on them.

Runs with FENEB_KEEP_SPACING / FENEB_ADAPTIVE_SPACING (adaptive spacing, "spa" in the tag) or
FENEB_FREE_ENDPOINTS (free endpoints, "ep1") used a patched copy of pyFENEB (original/feneb_keepspacing.patch).
pyFENEB 0.2.0 ignores those variables, so these runs need the patch applied to a separate copy; see README.md.

With --slurm, a job array script is also written from the template (one array task per line of the
commands file). Run one command by hand with: bash -c "$(sed -n 5p runs.txt)".
"""
import argparse
import json
import os
import re
import shlex

HERE = os.path.dirname(os.path.abspath(__file__))


def command(run, systems, runner, outdir):
    args = [runner, os.path.join(systems, run["system"]), "--out", os.path.join(outdir, run["group"], run["tag"])]
    for key, flag in (("align", "--align"), ("production", "--production"), ("equilibration", "--equilibration"),
                      ("iterations", "--iterations"), ("images", "--images")):
        if key in run:
            args += [flag, str(run[key])]
    if "seed" in run:
        args += ["--seed", str(run["seed"])]
    elif "replica" in run:
        args += ["--replica", str(run["replica"])]
    if "atoms" in run:
        args += ["--atoms", ",".join(str(a) for a in run["atoms"])]
    env = " ".join("{}={}".format(k, v) for k, v in sorted(run["env"].items()))
    return (env + " " if env else "") + "python3 " + " ".join(shlex.quote(a) for a in args)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--group", help="only runs whose group starts with this (calibration, calibration/p1, "
                                        "chloride_vacuum, rcs_size, enzyme)")
    parser.add_argument("--system", help="only this system (e.g. 01_butane)")
    parser.add_argument("--tag", help="only tags matching this regular expression")
    parser.add_argument("--native", action="store_true", help="skip the runs that need the campaign patch")
    parser.add_argument("--systems", default=os.path.join(HERE, "..", "systems"), help="systems folder")
    parser.add_argument("--runs", default="runs", help="folder of the run folders")
    parser.add_argument("--out", default="runs.txt", help="commands file")
    parser.add_argument("--slurm", help="Slurm template (e.g. campaign/array.slurm) -> <out>.slurm")
    args = parser.parse_args(argv)

    design = json.load(open(os.path.join(HERE, "design.json")))
    runner = os.path.abspath(os.path.join(HERE, "..", "run_feneb.py"))
    systems, outdir = os.path.abspath(args.systems), os.path.abspath(args.runs)
    selected = [r for r in design
                if (not args.group or r["group"].startswith(args.group))
                and (not args.system or r["system"] == args.system)
                and (not args.tag or re.search(args.tag, r["tag"]))
                and not (args.native and r["env"])]
    with open(args.out, "w") as handle:
        for run in selected:
            handle.write(command(run, systems, runner, outdir) + "\n")
    print("{} runs -> {} ({} need the campaign patch)".format(len(selected), args.out, sum(1 for r in selected if r["env"])))
    if args.slurm:
        text = open(args.slurm).read().replace("__COMMANDS__", os.path.abspath(args.out)).replace("__N__", str(len(selected) - 1))
        open(args.out + ".slurm", "w").write(text)
        print("job array script: {}.slurm (sbatch it after editing the resources)".format(args.out))


if __name__ == "__main__":
    main()
