"""Retrospective analyses from archived, rounded series. No trajectory generation."""
import csv, json, itertools
from pathlib import Path
import numpy as np
from v2style import plt, BLUE, ORANGE, AQUA, save
base=Path(__file__).resolve().parents[1]
data=base/'data'
out=base/'analysis'
out.mkdir(exist_ok=True)
def read(f): return json.loads((data/f).read_text())
def export(name,fields,rows):
    with (out/(name+'.csv')).open('w',newline='') as stream:
        w=csv.writer(stream)
        w.writerow(fields.split())
        w.writerows(rows)
records=read('calibration/stops.json')
runs={p.stem+'/'+k:v for p in sorted((data/'calibration').glob('p*.json')) for k,v in json.loads(p.read_text()).items()}
assert len(set(r['tag'] for r in records))==len(records)==160
systems=np.array([r['system'] for r in records])
al=np.array([r['aligned'] for r in records])
n=np.array([r['n'] for r in records])
X=[np.array([runs[r['tag']][k] for k in ('bar','dA')]).T for r in records]
import sys
inclusive='--include-ends' in sys.argv
if inclusive:
    out=out/'include_ends'
    out.mkdir(exist_ok=True)
    for x in X:
        x[:,0]=np.maximum(x[:,0],np.maximum(0,x[:,1]))
final=np.array([x[len(x)//2:].mean(0) for x in X])
refs=[]
for i,r in enumerate(records):
    peers=[j for j,s in enumerate(records) if j!=i and (s['system'],s['config'])==(r['system'],r['config'])]
    assert peers and len(X[i])==n[i]
    refs.append(final[peers].mean(0))
def windows(x,w):
    y=np.lib.stride_tricks.sliding_window_view(x,w,axis=0)
    sd=y.std(axis=2,ddof=1)
    t=np.arange(w)-(w-1)/2
    R=sd/(np.sqrt((np.diff(y)**2).mean(axis=2)/2)+1e-12)
    return y.mean(2),np.stack([R,abs(10*(y@t)/(t@t)),sd*np.maximum(1,R)/np.sqrt(w)],axis=2).max(1)
stats={w:[windows(x,w) for x in X] for w in range(10,51,10)}
def first(b):
    return int(b.argmax()) if b.any() else None
def evaluate(i,method):
    x=X[i]
    if isinstance(method,tuple):
        w,*lim=method
        j=first((stats[w][i][1]<=lim).all(1))
        t=None if j is None else j+w-1
    elif method.startswith('force'):
        w=10 if method=='force' else 30
        f=np.array(runs[records[i]['tag']]['F'])
        t=first((f<=2.5)&(np.arange(len(f))>=(0 if w==10 else 29)))
    else:
        w=30
        t=int(method)-1
    if t is None: return np.nan,np.nan,np.nan,np.nan,np.nan
    val=x[max(0,t-w+1):t+1].mean(0)
    future=stats[30][i][0][t+1:]  # starts strictly after t
    return t,max(abs(val-refs[i])),max(abs(val-x[-30:].mean(0))),np.max(abs(future-val)) if len(future) else np.nan,max(abs(val[:1]-refs[i][:1]))
standard=(30,1.5,.5,.5)
grid=list(itertools.product(range(10,51,10),[1.25,1.5,2.0],[.25,.5,1.0],[.25,.5,1.0]))
methods=['force','force30','30','40','60']+grid
results={m:np.array([evaluate(i,m) for i in range(len(X))]) for m in methods}
for key,method in [] if inclusive else [('rule',standard),('force','force')]:
    for r,(t,e,*_) in zip(records,results[method]):
        assert np.isnan(t)==(r[key] is None)
        if r[key]: np.testing.assert_allclose([t,e],[r[key]['it'],r[key]['err']],atol=1e-9)
def summary(a,mask):
    t,e,f,h,b=a[mask].T
    ok=np.isfinite(t)
    return [len(t),ok.sum(),(e>1).sum(),np.median(t[ok]) if ok.any() else '',(f>1).sum(),np.isfinite(h).sum(),(h>1).sum(),(b>1).sum(),int(np.nansum(n[mask]-1-t))]
fields='runs stops large_deviations median_index final30_gap_gt1 followup_available future_gap_gt1 barrier_gap_gt1 iterations_unused'
sel=sorted(set(systems))
summ=[]
for k,mask in [('all',n>0),('aligned',al),('unaligned',~al)]+[(s,systems==s) for s in sel]:
    for m,a in results.items(): summ.append([k,str(m),*summary(a,mask)])
export('sensitivity','subset method '+fields,summ)
for row in summ:
    if row[0]=='aligned' and (row[1] in methods[:5] or row[1].endswith('1.5, 0.5, 0.5)')):print(*row)
export('per_run','tag method index replicate_error final30_gap max_future_gap replicate_barrier_error',
       ([r['tag'],str(m),*results[m][i]] for m in methods[:5]+[standard] for i,r in enumerate(records)))
# Maximize fraction of eligible runs with a stop within tolerance. Tie-break on fewer
# deviations, lower median cost including censoring, then a fixed parameter ordering.
def score(m,mask):
    t,e=results[m][mask,:2].T
    return (-(e<=1).sum(),(e>1).sum(),np.median(np.where(np.isnan(t),n[mask],t+1)),m)
held=[]
cv=np.zeros_like(results[standard])
for s in sel:
    chosen=min(grid,key=lambda m:score(m,systems!=s))
    test=systems==s
    cv[test]=results[chosen][test]
    held.append([s,*chosen,*summary(cv,test)])
export('held_out','system L R drift eps '+fields,held)
print('LOSO',summary(cv,n>0),'fixed',summary(results[standard],n>0))
# Correlation sensitivity on LinB, descriptive only.
rng=np.random.default_rng(20261228)
blocks=[]
for name in ['linb','pgm']:
    x=np.loadtxt(data/name/'convergence_series.dat',usecols=(1,2))[-30:]
    for j,a in enumerate(x.T):
        for k in [1,3,5,10]:
            indices=(rng.integers(30,size=(5000,30//k,1))+np.arange(k))%30
            bs=a[indices].mean((1,2))
            blocks.append([name,j,k,a.mean(),np.corrcoef(a[1:],a[:-1])[0,1],bs.std(ddof=1),*np.percentile(bs,[2.5,97.5])])
export('blocks','system observable block mean lag1 resampled_sd q025 q975',blocks)
# Matched restraint cycle, finite-width WHAM convolution and kinematic checks.
bar=read('us/bar_results_rt0.json')['s08v_al1']
pts=sorted(read('release_s08v.json').values(),key=lambda p:p['image'])
def col(k):return np.array([p[k] for p in pts])
c=col('xz')
D=col('dG_rel')-col('dG_rel')[0]
B,F=[np.array(bar[k])[col('image')] for k in ('A_bar','A_feneb')]
np.testing.assert_allclose(B,col('A_feneb'))
def wham(part):
    x,w,count=np.loadtxt(data/f'us/s08v_sn2_vacuum/pmf_{part}.dat').T
    x,w=x[count>0],w[count>0]
    kt=.008314462618*300/4.184
    g=-kt*np.log(np.exp(-(w+750/4.184*(x-c[:,None])**2)/kt).sum(1))
    return g-g[0]
g,g1,g2=map(wham,['all','first','second'])
np.testing.assert_allclose(g,col('G_US'),atol=2e-5)
export('cycle','image q FENEB BAR transfer prediction WHAM half1 half2 residual BAR_residual',zip(col('image'),c,F,B,D,F+D,g,g1,g2,F+D-g,B+D-g))
# Matched controls and persistence at a glance
fig,ax=plt.subplots(1,2,figsize=(7.05,2.7),layout='constrained')
keys=['force','force30','30','40','60',standard]
labels=['Force','Force ≥ 30','Fixed 30','Fixed 40','Fixed 60','Energy']
v=np.array([summary(results[m],al)[1:3] for m in keys])
y=np.arange(len(keys))
ax[0].barh(y,v[:,0]-v[:,1],color=BLUE,label='Within tolerance')
ax[0].barh(y,v[:,1],left=v[:,0]-v[:,1],color=ORANGE,label='Outside')
ax[0].barh(y,76-v[:,0],left=v[:,0],color='#d6dade',label='No stop')
ax[0].set(yticks=y,yticklabels=labels,xlabel='Aligned runs',xlim=(0,76))
ax[0].invert_yaxis()
ax[0].set_title('a   Replicate agreement')
ax[0].legend(loc='upper center',bbox_to_anchor=(.45,-.24),ncol=3,fontsize=6)
a=results[standard][al]
valid=np.isfinite(a[:,3])
for j,lab,color in [(2,'Final window',BLUE),(3,'Worst later window',ORANGE)]:
    z=np.sort(a[valid,j])
    ax[1].step(z,np.arange(1,len(z)+1)/len(z),where='post',label=lab,color=color)
ax[1].axvline(1,color='0.45',ls='--',lw=1)
ax[1].set(xlabel='Within-run deviation (kcal/mol)',ylabel='Cumulative fraction',ylim=(0,1.04),xlim=(0,None))
ax[1].legend(loc='lower right')
ax[1].set_title('b   Persistence after the energy stop')
if not inclusive: save(fig,'Fig9_controls')
# Partition conditional performance on paths with both stops and check the late reference.
e=results[standard]
m=results['force30']
for mask in (al,al&(n==300),al&np.isfinite(m[:,0])&np.isfinite(e[:,0]),al&~np.isfinite(m[:,0])):
    print('energy subset',summary(e,mask),int(n[mask].sum()))
for limit in (0.5,1,1.5,2):
    print(limit,[(int((a[al,1]>limit).sum()),int(np.isfinite(a[al,1]).sum())) for a in (e,m)])
# Protocol-level and system-level checks for a late drift after a pass.
persistence=[]
for i,r in enumerate(records):
    if np.isnan(e[i,0]):continue
    t=int(e[i,0])
    windows30=stats[30][i][0]
    observed=windows30[t-29]
    tail=windows30[t+1:]
    for j,what in enumerate(['B','dA']):
        persistence.append([r['tag'],what,t,observed[j],windows30[-1,j],len(tail),
                            np.max(abs(tail[:,j]-observed[j])) if len(tail) else np.nan])
export('persistence','tag observable index stop final30 later_windows max_gap',persistence)
for what in ('B','dA'):
    print(what,sum(v[-1]>1 for v in persistence if v[1]==what and '_al1_' in v[0]))
# Independent cross-check of the 320-run quality classification.
q=read('calibration/qall.json')
qrows=read('calibration/qeval_rows.json')
limits=json.loads((base/'software/FENEBConvergence_limits.json').read_text())['quality']
lim=[limits[k] for k in ('endDepth','step','peakGain','tsSpread','overlap','segmentRatio','turn','pathShift','lengthChange')]
keys='Q1 Q3a Q3b Q3c Q4a Q4b Q4c Q5a Q5b'.split()
counts=np.zeros((5,2),int)
assert len(q)==320 and len(qrows)==230
for r in qrows:
    v=q[r['tag']]['W30']['stop']
    assert v['it']==r['it']
    flagged=any(v['q'].get(k) is not None and v['q'][k]>h+1e-12 for k,h in zip(keys,lim))
    i=0 if r['cls']=='problem' else 1 if r['bias']>1 else 2 if (r['loo'] or 0)>1 else 3 if '_al1_' in r['tag'] else 4
    counts[i]+=np.array([1,int(flagged)])
assert counts.tolist()==[[20,20],[45,44],[20,11],[99,0],[46,18]]
export('quality','class stops flagged',([name,*v] for name,v in zip(('no_ref','gap','scatter','aligned','unaligned'),counts)))
# Test the consequences of changing the order of averaging on every archived system.
rows=[]
for f in sorted((data/'systems').glob('*/feneb_history.jsonl')):
    a=np.array([r['freeEnergies'] for r in map(json.loads,f.read_text().splitlines()) if 'freeEnergies' in r])/4.184
    a=a-a[:,:1]
    u=a[-30:]
    archive=json.loads((f.parent/'convergence/convergence_summary.json').read_text())
    np.testing.assert_allclose([u.max(1).mean(),u[:,-1].mean()],[archive['current'][k]['mean'] for k in ['barrier','dA']],atol=1e-6)
    rows.append([f.parent.name,len(a),a.shape[1],u.max(1).mean(),u.mean(0).max(),u[:,-1].mean(),archive['status'],archive['qualityVerdict']])
export('profiles','id iterations images mean_peak peak_mean endpoint status warnings',rows)
