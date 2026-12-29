"""Run campaign folders inside one Slurm allocation: keep launching `python3 -m remote.runner <dir>` while the sum of
the running runs' cores (file `cores` = images) fits the allocation. Runs are claimed atomically (mkdir <dir>/claim),
so several allocations can share one phase directory. Usage: python3 scheduler.py <cores> <phase dir> [<phase dir> ...]"""
import glob, json, os, subprocess, sys, time
cap = int(sys.argv[1]); phases = [os.path.abspath(p) for p in sys.argv[2:]]; running = {}
def todo():
    out = []
    for ph in phases:
        for d in sorted(glob.glob(os.path.join(ph, "*", "parameters.pkl"))):
            d = os.path.dirname(d)
            if not os.path.exists(os.path.join(d, "claim")): out.append(d)
    return out
while True:
    for d, (pr, c) in list(running.items()):
        if pr.poll() is not None: del running[d]
    used = sum(c for _, c in running.values()); launched = False
    for d in todo():
        c = int(open(os.path.join(d, "cores")).read())
        if used + c > cap: continue
        try: os.mkdir(os.path.join(d, "claim"))
        except FileExistsError: continue
        env = dict(os.environ); env.update(json.load(open(os.path.join(d, "env.json"))))
        log = open(os.path.join(d, "runner.log"), "w")
        running[d] = (subprocess.Popen([sys.executable, "-u", "-m", "remote.runner", d], cwd=d, env=env, stdout=log, stderr=subprocess.STDOUT), c)
        used += c; launched = True
    if not running and not todo(): break
    time.sleep(5 if launched else 20)
print("scheduler done")
