from pathlib import Path
import numpy as np,json,sys,subprocess,csv
root=Path(__file__).resolve().parents[1]
q=np.genfromtxt(root/'analysis/cycle.csv',delimiter=',',names=True)['q']
kt=.008314462618*300/4.184
rows=[]
for d in sorted((root/'data/umbrella').iterdir()):
    cfg=next(d.glob('*.json'))
    c=json.loads(cfg.read_text())
    check=json.loads((d/'us_check.txt').read_text())['result']
    n=len(c['windows'])
    assert n==check['windows_found']==len(list((d/'windows').glob('*.done')))
    assert check['verdict']=='OK'
    subprocess.run([sys.executable,str(root/'inputs/us_wham.py'),str(cfg),'--out','pmf_all.dat'],check=True)
    if d.name.startswith('s'):
        assert (d/'pmf_all.dat').read_bytes()==(root/'data/us'/d.name/'pmf_all.dat').read_bytes()
    val=['','']
    if n==37:
        x,w,h=np.loadtxt(d/'pmf_all.dat').T
        x,w=x[h>0],w[h>0]
        g=-kt*np.log(np.exp(-(w+750/4.184*(x-q[:,None])**2)/kt).sum(1))
        val=[g[7]-g[0],g[-1]-g[0]]
    rows.append([d.name,c['seed'],n,check['min_overlap'],check['halves_difference_within_targets'],*val])
    print(rows[-1])
with (root/'analysis/umbrella.csv').open('w') as f:
    csv.writer(f).writerows([['series','seed','windows','min_overlap','max_half_gap_kJ','center_kcal','end_kcal'],*rows])
