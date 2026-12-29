"""Fig. 6 (v2): the transverse term. (a) S_N2 in vacuo: FENEB A(z), A(z) + free energy of releasing the tether,
and the umbrella-sampling window free energy, along xi = d(Cl1-C) - d(C-Cl5). (b) Cl-C-Cl angle with the tether
released. (c) Barrier against the number of tethered atoms (ALAD and S_N2 in vacuo), umbrella-sampling references.
Data: data/release_s08v.json (D6), data/rcs_scan.json (D7), report/us2_pmf + us_results_c/b (D4, D5)."""
import json, os, re
import numpy as np
from v2style import *

R = json.load(open(os.path.join(DATA, "release_s08v.json")))
pts = sorted(R.values(), key=lambda v: v["xz"])
x = np.array([p["xz"] for p in pts]); A = np.array([p["A_feneb"] for p in pts])
band = json.load(open(os.path.join(DATA,"us/bar_results_rt0.json")))["s08v_al1"]
indices = [p["image"] for p in pts]
np.testing.assert_allclose(A, np.asarray(band["A_bar"])[indices])
A = np.asarray(band["A_feneb"])[indices]
Gp = A + np.array([p["dG_rel"] - pts[0]["dG_rel"] for p in pts])
Gu = np.array([p["G_US"] for p in pts])
print("Integrated cycle: central, RMS, max", Gp[7], np.mean((Gp-Gu)**2)**0.5, max(abs(Gp-Gu)))
ang = np.array([p["angle_mean"] for p in pts]); asd = np.array([p["angle_sd"] for p in pts])

S = json.load(open(os.path.join(DATA, "rcs_scan.json")))
def scan(prefix):
    g = {}
    for k, v in S.items():
        m = re.match(prefix + r"_r(\d+)_", k)
        if m and v.get("bar") and len(v["bar"]) >= 300:
            g.setdefault(int(m.group(1)), []).append(np.mean(v["bar"][-100:]))
    n = sorted(g); return np.array(n), np.array([np.mean(g[i]) for i in n]), np.array([np.std(g[i], ddof=1) for i in n])

# umbrella-sampling references (barrier from the reactant end of the band)
d = np.loadtxt(os.path.join(DATA, "us/s08v_sn2_vacuum/pmf_all.dat"))
W = lambda q: np.interp(q, d[:, 0], d[:, 1]); m = (d[:, 0] >= -1.09) & (d[:, 0] <= 1.09)
us_sn2 = d[m, 1].max() - W(-1.09)
us_alad = json.load(open(os.path.join(DATA, "us/us_results_b.json")))["s03_alad_vacuum"]["barrier"]

fig=plt.figure(figsize=(7.1,5.0),layout='constrained')
top,bottom=fig.subfigures(2,1,height_ratios=[1.15,1])
ax=top.subplots(1,3,width_ratios=[1.25,1,1])
a = ax[0]
for rep in ('cl_15379','cl_28431'):
    q,w,h=np.loadtxt(os.path.join(DATA,'umbrella',rep,'pmf_all.dat')).T
    q,w=q[h>0],w[h>0]
    kt=.008314462618*300/4.184
    g=-kt*np.log(np.exp(-(w+750/4.184*(q-x[:,None])**2)/kt).sum(1))
    a.plot(x,g-g[0],lw=.9,color='0.48')
a.plot(x, Gu, color=ORANGE, lw=1.6, label="WHAM window")
a.plot(x, Gp, "s", ms=4, color=AQUA, mfc="none", mew=1, label="FENEB + transfer", zorder=3)
a.plot(x, A, "-o", color=BLUE, ms=3.5, mec="white", mew=0.6, label="FENEB $A(\\mathbf{z})$", zorder=2)
a.set_xlabel("$\\xi$ = d(Cl1–C) − d(C–Cl5) (Å)"); a.set_ylabel("Free energy (" + KCAL + ")")
a.set_title("a  S$_\\mathrm{N}$2 in vacuo"); a.legend(loc="upper left", handlelength=1.4, ncol=1, borderaxespad=0.1)
a.annotate("", xy=(0.0, Gu.max()), xytext=(0.0, A.max()), arrowprops=dict(arrowstyle="<->", color=INK2, lw=0.8))
a.text(0.33, 0.5 * (A.max() + Gu.max()) + 0.2, "%.1f" % (Gu.max() - A.max()), color=INK2, fontsize=7, va="center")
a.plot([0.04, 0.3], [0.5 * (A.max() + Gu.max())] * 2, color=INK2, lw=0.5)
a.set_ylim(-0.5, 17.5)

b = ax[1]
b.fill_between(x, ang - asd, ang + asd, color=AQUA, alpha=0.18, lw=0)
b.plot(x, ang, "-o", color=AQUA, ms=3.5, mec="white", mew=0.6)
b.set_xlabel("$\\xi$ (Å)"); b.set_ylabel("Cl–C–Cl angle, tether released (°)")
b.set_title("b  Released angle"); b.set_ylim(110, 180)

c = ax[2]
for prefix, col, ref, lab in (("s03", BLUE, us_alad, "ALAD (2D US)"), ("s08v", ORANGE, us_sn2, "S$_\\mathrm{N}$2 (1D US)")):
    n, mu, sd = scan(prefix)
    c.errorbar(n, mu, yerr=sd, fmt="-o", ms=4, color=col, mec="white", mew=0.6, capsize=2, label=lab.split(" (")[0] + " FENEB")
    c.axhline(ref, color=col, ls="--", lw=1)
    c.text(0.6, ref + 0.12, lab.split(" (")[1][:-1] + (" ALAD" if prefix == "s03" else " S$_\\mathrm{N}$2"), color=INK2, fontsize=6.5, va="bottom", ha="left")
c.set_xlabel("Tethered atoms"); c.set_ylabel("Barrier (" + KCAL + ")"); c.set_title("c  Size of the RCS")
c.set_xlim(0, 25); c.set_ylim(7, 12.5); c.legend(loc="center right", bbox_to_anchor=(1.0, 0.6))
d,e=bottom.subplots(1,2,width_ratios=[1,1.1])
d.set(xlim=(0,1),ylim=(0,1),title='d  Restraint transformation')
d.axis('off')
for y,color,lab,states in [(.76,BLUE,'Cartesian', [r'$A_k(\mathbf{z}_0)$',r'$A_k(\mathbf{z}_i)$']),(.24,ORANGE,'Umbrella',[r'$G(c_0)$',r'$G(c_i)$'])]:
    for X,txt in zip([.17,.83],states):
        d.text(X,y,txt,color=color,ha='center',va='center',fontsize=10,bbox=dict(boxstyle='round,pad=.45',fc=color+'10',ec=color))
    d.annotate('',xy=(.69,y),xytext=(.31,y),arrowprops=dict(arrowstyle='->',color=color))
    d.text(.5,y+.05,lab,ha='center',color=color)
for X,txt in [(.17,r'$D_0$'),(.83,r'$D_i$')]:
    d.annotate('',xy=(X,.34),xytext=(X,.66),arrowprops=dict(arrowstyle='->',color=INK))
    d.text(X+.03,.50,txt,va='center')
d.text(.5,.50,r'$\Delta G=\Delta A_k+D_i-D_0$',ha='center',va='center',fontsize=9)
cyc=np.genfromtxt(os.path.join(ROOT,'analysis','cycles_v4.csv'),names=True,delimiter=',')
e.axhline(0,color='0.5',lw=.7,ls=':')
for seed,col,m in zip([4242,15379,28431],[BLUE,ORANGE,AQUA],['o','s','^']):
    a=cyc[cyc['seed']==seed]
    e.plot(a['q'],a['residual'],m+'-',ms=3,lw=1,color=col,mfc='white',label=str(seed))
e.set(xlabel='Distance difference (Å)',ylabel='Prediction − WHAM (kcal/mol)',title='e  Paired residuals',ylim=(-.55,1.25))
e.legend(ncol=3,loc='upper center',fontsize=6.5,handlelength=1)
save(fig, "Fig6_transverse")
print("US SN2 %.2f  US ALAD %.2f" % (us_sn2, us_alad))
for p in ("s03", "s08v"): print(p, *[np.round(v, 2) for v in scan(p)])
