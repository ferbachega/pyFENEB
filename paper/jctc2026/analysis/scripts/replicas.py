from pathlib import Path
import sys,json,csv,tempfile,gzip,subprocess
import numpy as np
root=Path(__file__).resolve().parents[1]
data=root/'data'
rep=data/'replicas'
def read(p):return json.loads(p.read_text())
def write(name,columns,rows):
    with (root/'analysis'/name).open('w') as f:csv.writer(f).writerows([columns.split(),*rows])
exec((root/'scripts/runconv.py').read_text().split('sys.exit(C.main')[0])
rows=[]
for d in sorted(rep.glob('*/band.gz'))+[data/'enzyme/lf60.gz']:
    name=d.parent.name if d.stem=='band' else 'linb60_original'
    with gzip.open(d) as f: lines=f.readlines()
    h= json.loads(lines[0])
    for n in ([150] if name.startswith('pm') else [60] if '90_' in name else [60,120]):
        assert [json.loads(r)['iteration'] for r in lines[1:n+1]]==list(range(n))
        with tempfile.TemporaryDirectory() as tmp:
            fn=Path(tmp)/'feneb_history.jsonl'
            fn.write_bytes(b''.join(lines[:n+1]))
            result=C.Evaluate(C.FA.LoadRun(str(fn)))
        p=np.array([json.loads(r)['freeEnergies'] for r in lines[n-29:n+1]])/4.184
        assert p.shape==(30,h['numberOfImages']) and np.isfinite(p).all()
        rows.append([name,n,result['stop']['iteration'],p.max(1).mean(),p.mean(0).max(),p[:,-1].mean(),result['status'],result['qualityVerdict']])
        print(name,n,*[round(float(v),3) for v in rows[-1][2:6]],*rows[-1][6:])
write('bands_v4.csv','band n first_pass mean_peak peak_mean endpoint status flags',rows)
ref=np.genfromtxt(root/'analysis/cycle.csv',delimiter=',',names=True)
rows=[]
for seed in [4242,15379,28431]:
    d=rep/('cl_'+str(seed))
    pts=read(d/'release_results.json' if d.exists() else data/'release_s08v.json')
    p=[pts['i%02d'%i] for i in range(0,29,2)]
    def col(k):return np.array([v[k] for v in p])
    np.testing.assert_allclose(col('xz'),ref['q'])
    np.testing.assert_allclose(col('A_feneb'),ref['BAR' if seed==4242 else 'FENEB'])
    if d.exists():
        cfg=read(d/'config.json')
        assert cfg['seed']==seed and len(cfg['states'])==28
        for key in ('points','states','atoms','md'):assert cfg[key]==read(root/'inputs/config.json')[key]
    wdir=data/'umbrella'/('s08v_sn2_vacuum' if seed==4242 else d.name)
    q,w,c=np.loadtxt(wdir/'pmf_all.dat').T
    kt=.008314462618*300/4.184
    g=-kt*np.log(np.exp(-(w[c>0]+750/4.184*(q[c>0]-ref['q'][:,None])**2)/kt).sum(1))
    g-=g[0]
    np.testing.assert_allclose(g,col('G_US'),atol=.00002)
    D=col('dG_rel')-col('dG_rel')[0]
    pred=ref['FENEB']+D
    delta=pred-g
    print('cycle',seed,D[7],pred[7],g[7],delta[7],np.sqrt((delta**2).mean()),abs(delta).max(),delta[-1])
    rows.extend([[seed,int(ref['image'][j]),ref['q'][j],D[j],pred[j],g[j],delta[j]] for j in range(15)])
write('cycles_v4.csv','seed image q transfer prediction WHAM residual',rows)
d=rep/'pm6_80157'
check=read(d/'us_check.txt')['result']
assert check['verdict']=='OK' and check['windows_found']==len(list((d/'windows').glob('*.done')))==38
subprocess.run([sys.executable,str(root/'inputs/us_wham.py'),str(d/'us.json'),'--out','pmf_all.dat'],check=True)
limits=read(root/'software/FENEBConvergence_limits.json')['quality']
keys='Q1 Q3a Q3b Q3c Q4a Q4b Q4c Q5a Q5b'.split()
lim=[limits[k] for k in 'endDepth step peakGain tsSpread overlap segmentRatio turn pathShift lengthChange'.split()]
q=read(data/'calibration/qall.json')
counts=np.zeros((5,6),int)
for r in read(data/'calibration/qeval_rows.json'):
    m=q[r['tag']]['W30']['stop']['q']
    idx=0 if r['cls']=='problem' else 1 if r['bias']>1 else 2 if (r['loo'] or 0)>1 else 3 if '_al1_' in r['tag'] else 4
    flags=[k for k,L in zip(keys,lim) if m.get(k)!=None and m[k]>L+1e-12]
    counts[idx]+=[1,bool(flags),*[any(k.startswith('Q'+i) for k in flags) for i in '1345']]
    if r['tag']=='p2_s2/s08_al1_spu_n2500_eq2000_ep0_it150_s2':assert flags==['Q1','Q3a']
print(counts)
write('flags_v4.csv','group stops any Q1 Q3 Q4 Q5',[[name,*v] for name,v in zip(['no_ref','gap','scatter','aligned','unaligned'],counts)])
assert set(r['tag'] for r in read(data/'calibration/stops.json')).issubset(q)
