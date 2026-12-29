"""Compare replicate errors with strictly subsequent window deviations for Table 3."""
from pathlib import Path
import csv,json,numpy as np
root=Path(__file__).resolve().parents[1]
data=root/'data/calibration'
runs={p.stem+'/'+k:v for p in data.glob('p*.json') for k,v in json.loads(p.read_text()).items()}
aligned={r['tag'] for r in json.loads((data/'stops.json').read_text()) if r['aligned']}
assert len(aligned)==76
rows={}
for r in csv.DictReader((root/'analysis/per_run.csv').open()):
    tag=r['tag']
    if tag not in aligned: continue
    m=r['method']
    a=rows.setdefault(m,[0,0,0,0,0])
    t=float(r['index'])
    if np.isnan(t): continue
    t=int(t)
    x=np.array([runs[tag][k] for k in ('bar','dA')]).T
    a[0]+=1
    a[1]+=int(float(r['replicate_barrier_error'])>1)
    if t+30>=len(x):continue
    a[2]+=1
    stop=x[max(0,t+1-(10 if m=='force' else 30)):t+1].mean(0)
    later=np.lib.stride_tricks.sliding_window_view(x[t+1:],30,axis=0).mean(2)
    gap=abs(later-stop).max(0)
    np.testing.assert_allclose(max(gap),float(r['max_future_gap']),atol=1e-8)
    a[3]+=int(gap[0]>1)
    a[4]+=int(gap[1]>1)
    if m.startswith('(') and gap[0]>1:print(tag,gap)
with (root/'analysis/table3.csv').open('w') as f:
    w=csv.writer(f)
    w.writerow('method stops replicate_B_gt1 followup future_B_gt1 future_dA_gt1'.split())
    for m,a in rows.items():w.writerow([m,*a])
