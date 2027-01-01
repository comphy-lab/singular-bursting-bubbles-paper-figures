"""Fitted exponents of the hybrid jets against alpha(beta) of the cone at closure: table 1 (Basilisk, 5 cells up to .030) and the wall of the same 20-cell collapse. Prediction written first for .0325, .0375, .0425, whose jets were never fitted."""
import sys, csv, numpy as np
sys.path.insert(0,"PAPER_FIGURES/common"); import shared as sh
exec(open("PAPER_FIGURES/fig10-local-slope/plot.py").read().split("R_M =")[0].split("HERE = ")[0]) if False else None
B=[l.strip().split(",") for l in open("band-rows.csv") if l[0]!="#"][1:]
own={r[1]:float(r[5]) for r in B if r[0].startswith("own") and r[2]=="closure" and r[3]=="0.009-0.05"}; tab={r[1]:float(r[5]) for r in B if r[0].startswith("table") and r[2]=="closure" and r[3]=="0.009-0.05"}
print("PREDICTION (own cone at closure, +-.015):",{k:round(own[k],3) for k in ("0.0325","0.0375","0.0425")})
def jet(oh):
    if oh in (.025,.030,.035,.040): return sh.hybrid_jet(oh)
    c={}
    for r in sh.rows(sh.SHARED/"hybrid-jets/by-cut.csv"):
        if float(r["Oh"])==oh: c.setdefault(float(r["cut"]),set()).add((float(r["r_j"]),float(r["We_j"])))
    o=np.empty((0,2))
    for k in sorted(c,reverse=True):
        a=np.array(sorted(c[k])); o=np.vstack([a[a[:,0]<o[0,0]] if len(o) else a,o])
    return o
RM={oh:m[0][2] for oh,m in sh.maxima().items()}
def fit(oh):
    a=jet(oh); lo=1.5e-3*RM[oh]/RM[.030]; g=np.exp(np.linspace(np.log(lo),np.log(.025),41)); y=lambda x:np.interp(np.log(x),np.log(a[:,0]),np.log(a[:,1])); v=[]
    for i,p in enumerate(g):
        for q in g[i+1:]:
            if q/p>=2-1e-9: x=np.geomspace(p,q,60); v.append(2/(3-np.polyfit(np.log(x),y(x),1)[0]))
    return np.median(v),min(v),max(v),lo,a[-1,0]
st={r["Oh"]:r for r in csv.DictReader(l for l in open("PAPER_FIGURES/fig04-exponents/data/fitted-exponents.csv") if l[0]!="#") if r["method"]=="hybrid" and r["alpha"]}
D=[]
for oh in ("0.025","0.027","0.030","0.0325","0.035","0.0375","0.040","0.0425"):
    m=fit(float(oh)); s=float(st[oh]["alpha"]) if oh in st else np.nan; f=s if np.isfinite(s) else m[0]; D.append((oh,f,own[oh],tab.get(oh,np.nan)))
    print(oh,"fitted here %.3f (%.3f-%.3f), from r_j %.4f; stored %.3f | own cone %.3f diff %+.3f | table 1 %.3f diff %+.3f"%(*m[:4],s,own[oh],f-own[oh],tab.get(oh,np.nan),f-tab.get(oh,np.nan)))
d=np.array([x[1:] for x in D]); five=np.isfinite(d[:,2]); r=lambda x:np.sqrt(np.mean(x**2))
print("rms, the five Oh of table 1: own cone %.4f, table 1 %.4f, one constant (their mean) %.4f, 2/3 %.4f"%(r(d[five,0]-d[five,1]),r(d[five,0]-d[five,2]),np.std(d[five,0]),r(d[five,0]-2/3)))
print("rms, all eight: own cone %.4f, one constant %.4f, 2/3 %.4f"%(r(d[:,0]-d[:,1]),np.std(d[:,0]),r(d[:,0]-2/3)))
w=np.array([x[0] not in ("0.025","0.027") for x in D]); print("rms without .025 and .027: own cone %.4f, one constant %.4f"%(r(d[w,0]-d[w,1]),np.std(d[w,0])))
