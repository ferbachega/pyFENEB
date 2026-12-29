"""Per-run stops of candidate rules; error vs the OTHER seeds' final mean (leave-one-out), all configs."""
import json, re, sys, numpy as np
R = {}
for f in sys.argv[1:]: R.update(json.load(open(f)))
def st(x):
    W=len(x); t=np.arange(W); sd=x.std(ddof=1); s_d=np.sqrt(np.mean(np.diff(x)**2)/2)+1e-12
    return sd/s_d, 10*np.polyfit(t,x,1)[0], sd/np.sqrt(W)*max(1,sd/s_d), x.mean()
def stop(r, W, Rmax, dtol, eps, tmin=20):
    b, a = np.array(r['bar']), np.array(r['dA'])
    for t in range(max(W,tmin), len(b)+1):
        sb, sa = st(b[t-W:t]), st(a[t-W:t])
        if max(sb[0],sa[0])<=Rmax and max(abs(sb[1]),abs(sa[1]))<=dtol and max(sb[2],sa[2])<=eps: return t, sb[3], sa[3]
    return None, None, None
G = {}
for t, r in R.items():
    m = re.match(r'(s\d\d)_(al\d_sp[ua]_n\d+_eq\d+_ep\d)_it(\d+)_s(\d)$', t)
    if not m or len(r.get('bar', [])) < 60 or (t.startswith(('s01','s02','s03')) and '_it300_' not in t): continue
    if r['state'] != 'finished': continue
    if re.search(r'_spa_', t) and t.startswith(('s01','s02','s03','s04')): continue   # old adaptive v1
    G.setdefault((m.group(1), m.group(2)), []).append(r)
def fin(r): b=np.array(r['bar']); a=np.array(r['dA']); w=len(b)//2; return b[-w:].mean(), a[-w:].mean()
RULES = [("W30 R1.5 d0.5 e0.5", 30, 1.5, 0.5, 0.5), ("W20 R2 d0.5 e0.5", 20, 2.0, 0.5, 0.5), ("W30 R2 d0.5 e0.25", 30, 2.0, 0.5, 0.25)]
for name, *p in RULES:
    print("==", name)
    tot = bad = stp = 0
    for k in sorted(G):
        S = G[k]
        if len(S) < 2: continue
        out = []
        for i, r in enumerate(S):
            others = np.array([fin(q) for j, q in enumerate(S) if j != i]).mean(0)
            t, eb, ea = stop(r, *p); tot += 1
            if t is None: out.append("  — "); continue
            e = max(abs(eb-others[0]), abs(ea-others[1])); stp += 1; bad += e > 1.0
            out.append("%3d:%s%.1f" % (t, "!" if e > 1 else " ", e))
        print("  %s %-24s %s" % (k[0], k[1], "  ".join(out)))
    print("  stopped %d/%d, bad (err>1 vs other seeds) %d" % (stp, tot, bad))
