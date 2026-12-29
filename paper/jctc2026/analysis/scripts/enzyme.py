"""Check the fresh and alternative enzyme bands directly against the recorded profiles."""
from pathlib import Path
import csv,numpy as np,gzip,json
root=Path(__file__).resolve().parents[1]
rows=[]
for run in ['lf60','linb_resume','pr60','pr5']:
    with gzip.open(root/'data/enzyme'/(run+'.gz')) as f:
        header=json.loads(next(f))
        a=[r for r in map(json.loads,f) if 'freeEnergies' in r]
    p=np.array([r['freeEnergies'] for r in a])/4.184
    p-=p[:,0:1]
    x=np.array([p.max(1),p[:,-1]])
    w=np.lib.stride_tricks.sliding_window_view(x,30,axis=1)
    s=w.std(2,ddof=1)
    r=s/(np.sqrt((np.diff(w)**2).mean(2)/2)+1e-12)
    t=np.arange(30)-14.5
    ok=((r<=1.5)&(abs(10*(w@t)/(t@t))<=.5)&(s*np.maximum(1,r)/np.sqrt(30)<=.5)).all(0)
    if run=='lf60':
        np.testing.assert_allclose(x.T,np.loadtxt(root/'data/linb/convergence_series.dat',usecols=(1,2)),atol=.000501)
        assert ok.argmax()+29==48 and ok[48-29:].all()
    rows.append([run,header.get('seed'),len(p),a[0]['iteration'],a[-1]['iteration'],int(ok.argmax()+29) if ok.any() else '',*x[:,-30:].mean(1),p[-30:].mean(0).max()])
    print(*rows[-1])
with (root/'analysis/enzyme.csv').open('w') as f:
    csv.writer(f).writerows([['history','seed','length','start','end','first_pass_index','mean_peak','endpoint','peak_mean'],*rows])
