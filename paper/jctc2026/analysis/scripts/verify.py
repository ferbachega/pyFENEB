"""Check numerical claims against the files used to draw the figures."""
import csv,json
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]
def read(name):return json.loads((root/'data'/name).read_text())
def rows(name):return list(csv.DictReader((root/'analysis'/(name+'.csv')).open()))
def table(name,header,records):
    with (root/'analysis'/name).open('w') as f:csv.writer(f).writerows([header.split(),*records])
a=read('equivalence.json')
assert len(a)==12
tab=[]
for v,expected in zip(['executable_al0','executable_al1','text_al1','fire_al1'],[(8.91,6.1,1.80),(8.17,3,0.91),(8.21,4.6,1.38),(8.46,6.2,1.17)]):
    group=[a[v+'_s'+str(i)] for i in (1,2,3)]
    vals=[np.mean([x['final'][k] for x in group]) for k in ('barrier','force','length')]
    assert [round(x,p) for x,p in zip(vals,[2,1,2])]==list(expected),(v,vals)
    tab.append([v,*vals,*[x['rule']['iteration'] for x in group]])
table('table2.csv','variant B force length pass1 pass2 pass3',tab)
v=read('validation.json')
tab=[]
for i,key in enumerate(['s01','s03','s04','s05','s06','s08v','s10','s20','s18']):
    s=v[key]
    tab.append([s['label'],s['feneb']['barrier'],max(s['bar']['A_bar']) if 'bar' in s else '',s['us']['barrier'],s['feneb']['dA'],s['us']['dA']])
np.testing.assert_allclose(np.array(tab)[:,[1,3,4,5]].astype(float),[[3.12,3.37,.97,1.03],[7.93,8.70,1.24,1.5],[5.71,6.04,.02,.12],[6.03,6.95,0,-.01],[3.95,5.86,.10,-.08],[8.71,11.54,-.03,.44],[1.23,1.72,-23.07,-22.97],[8.99,11.82,5.6,4.89],[16.09,19.63,-6.29,-3.96]],atol=.005)
np.testing.assert_allclose([r[2] for r in tab[:6]],[3.23,8.53,5.51,6,3.95,8.71],atol=.005)
table('table4.csv','system B_profile BAR US dA dW',tab)
assert len(rows('profiles'))==23
for prefix,count in [('',15),('include_ends/',17)]:
    assert [sum(int(r[k]) for r in rows(prefix+'held_out')) for k in ['runs','stops','large_deviations']]==[160,146,count]
    d={r['method']:r for r in rows(prefix+'sensitivity') if r['subset']=='aligned'}
    assert [(int(d[m]['stops']),int(d[m]['large_deviations'])) for m in ['force','force30','30','40','60','(30, 1.5, 0.5, 0.5)']]==[(36,10),(35,0),(76,20),(76,4),(76,3),(74,1)]
for k,rms,peak in [('residual',.194,.376),('BAR_residual',.182,.322)]:
    r=np.array([float(row[k]) for row in rows('cycle')])
    np.testing.assert_allclose([np.sqrt((r*r).mean()),max(abs(r))],[rms,peak],atol=.00051)
assert len(rows('extension'))==117 and not any(int(r['pass']) for r in rows('extension'))
u=[float(r['center_kcal']) for r in rows('umbrella') if r['center_kcal']]
np.testing.assert_allclose([np.mean(u),np.std(u,ddof=1)],[11.36,.16],atol=.005)
print('Verified numerical tables, held-out folds, stopping controls, cycle, WHAM and extension.')
assert [int(x['future_B_gt1']) for x in rows('table3')]==[10,0,19,10,5,2]
assert [int(x['followup']) for x in rows('table3')]==[36,35,76,76,76,73]
np.testing.assert_allclose([float(x['residual']) for x in rows('cycles_v4') if x['image']=='14'],[.144,.671,.373],atol=.00051)
assert [int(r['first_pass']) for r in rows('bands_v4') if r['band'].startswith('pm6')]==[29]*3
assert [int(x['any']) for x in rows('flags_v4')]==[20,44,11,0,18]
