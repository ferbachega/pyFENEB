from v2style import *
import numpy as np,json,gzip
from pathlib import Path
out=Path(ROOT)/'analysis'
def profiles(name):
    with gzip.open(Path(DATA)/'extension'/(name+'.gz')) as f:
        rows=[r for r in map(json.loads,f) if 'freeEnergies' in r]
    assert [r['iteration'] for r in rows]==list(range(len(rows)))
    return np.array([r['freeEnergies'] for r in rows])/4.184
p=profiles('restart')
np.testing.assert_array_equal(profiles('base'),p[:100])
x=np.array([p.max(axis=1),p[:,-1]]).T
np.testing.assert_allclose(x[:100],np.loadtxt(Path(DATA)/'pgm/convergence_series.dat',usecols=(1,2)),atol=.000501)
w=np.lib.stride_tricks.sliding_window_view(x,30,axis=0)
s=w.std(2,ddof=1)
r=s/(np.sqrt((np.diff(w)**2).mean(2)/2)+1e-12)
t=np.arange(30)-14.5
b=10*(w@t)/(t@t)
e=s*np.maximum(1,r)/np.sqrt(30)
ok=((r<=1.5)&(abs(b)<=.5)&(e<=.5)).all(1)
print(len(x),w[-1].mean(1),b[-1],r[-1],e[-1],np.where(ok)[0]+29)
np.savetxt(out/'extension.csv',np.column_stack([np.arange(29,len(x)),w.mean(2),b,r,e,ok]),delimiter=',',fmt='%.8g',header='index,B,dA,bB,bdA,RB,RdA,epsB,epsdA,pass',comments='')
z=np.genfromtxt(out/'cycle.csv',names=True,delimiter=',')
fig,axes=plt.subplots(1,2,figsize=(7,2.65),layout='constrained')
a=axes[0]
for key,label,marker,c in [('residual','FENEB','o',BLUE),('BAR_residual','BAR','s',ORANGE)]:
    a.plot(z['q'],z[key],marker+'-',lw=1,ms=4,mfc='white',color=c,label=label)
a.axhline(0,color='gray',ls=':',lw=1)
a.set(xlabel='Distance difference (Å)',ylabel='Prediction − WHAM (kcal/mol)',title='a   Chloride exchange')
a.legend()
a=axes[1]
for j,c,l in [(0,BLUE,'Barrier'),(1,ORANGE,'Endpoint difference')]:
    a.plot(np.arange(29,len(x)),b[:,j],color=c,label=l)
a.axhspan(-.5,.5,color='0.85')
a.axvline(99.5,color='k',ls=':',lw=1)
a.set(xlabel='Last iteration of window',ylabel='Drift (kcal/mol per 10 iterations)',title='b   β-Phosphoglucomutase')
a.legend()
save(fig,'SI_diagnostics')
