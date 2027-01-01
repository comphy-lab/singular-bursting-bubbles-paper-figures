"""kwin.py [TEST]: prefactor K of v_j r_j = K r_j^N, alpha = .607, N = (2 alpha - 1)/alpha, K = exp(mean of ln(v_j r_j) - N ln r_j) over 60 radii even in ln r from 1.5e-3 to 2e-2,
straight lines in logarithms between rows. Partial Oh: the same 60 radii, only those inside its rows; the full Oh over that same part beside it. Local files only."""
import math,sys,glob
import numpy as np
B="RUNS/"; H=B+"HYBRID_RUNS/"; C=B+"HYBRID_FIRST/machine1/runs/"; O=B+"HYBRID_FIRST/machine2/runs/"
AL=.607; N=(2*AL-1)/AL; G=np.exp(np.linspace(math.log(1.5e-3),math.log(2e-2),60))
def rows(ds):
    R=[]
    for d in ds:
        for l in open(d+"/collapse.txt"):
            t=l.split("\t")
            if t[0].strip().isdigit():
                r,q=float(t[10]),float(t[12])
                if r==r and q==q and (not R or r>R[-1][0]): R.append((r,q/math.pi/r**2))
    return np.array(R)
def K(R,g):
    x=np.log(R[:,0]); y=np.log(R[:,0]*R[:,1]); return math.exp(float(np.mean(np.interp(np.log(g),x,y)-N*np.log(g))))
def cover(R): return G[(G>=R[0,0]*(1-1e-9))&(G<=R[-1,0]*(1+1e-9))]
t=lambda n: sorted(glob.glob(H+"runs/"+n+"-t[0-9]*"),key=lambda p:int(p.rsplit("-t",1)[1]))
T={".020":[H+"runs/JO020k20-cut6e-5",H+"machine3/020k20/runs/J020k20-cut0.000116"]+t("J020k20-cut0.000116"),".021":[O+"JO021k20-cut6e-5"]+t("JO021k20-cut6e-5"),
".0225":[H+"runs/JO0225k20-cut6e-5",H+"machine3/0225k20/runs/J0225k20-cut0.000127"]+t("J0225k20-cut0.000127"),".0235":[H+"runs/JO0235k20-cut6e-5"]+t("JO0235k20-cut6e-5"),
".025":[H+"runs/JO025k20-cut6e-5",H+"runs/J025k20-cut0.000155"]+t("J025k20-cut0.000155"),".027":[H+"runs/JO027k20-cut6e-5",H+"machine3/027k20/runs/J027k20-cut0.000154"]+t("J027k20-cut0.000154"),
".030":[H+"runs/J030k20R-cut0.000183",O+"J030k20R-cut0.000183-on",H+"machine3/second/runs/J030k20R-cut0.000183-on2"],".0325":[H+"runs/JO0325k20-cut6e-5"]+t("JO0325k20-cut6e-5"),
".035":[O+"JO035k20-cut6e-5"]+t("JO035k20-cut6e-5"),".0375":[H+"runs/JO0375k20-cut6e-5"]+t("JO0375k20-cut6e-5"),".040":[H+"runs/JO040k20-cut6e-5"]+t("JO040k20-cut6e-5"),
".0425":[O+"JO0425k20-cut6e-5",H+"machine3/second/runs/J0425k20-cut0.000712"]+t("J0425k20-cut0.000712"),".045 (10 cells, thread)":[C+"JO045-cut6e-5"]}
FULL=[".025",".030",".035",".040"]
if __name__=="__main__":
    if len(sys.argv)>1:   # test: a made-up power law, then the old 5-cell curves behind 5.74
        r=np.exp(np.linspace(math.log(1e-3),math.log(.05),37)); print("power law 5.74 ->",K(np.c_[r,5.74*r**(N-1)],G))
        for n in sys.argv[1:]:
            for p in glob.glob(H+"runs/"+n)+glob.glob(C+n)+glob.glob(O+n):
                R=rows([p])
                if len(R)<2: continue
                c=cover(R); print(p.split("/")[-2]+"/"+n,"%.2e to %.2e"%(R[0,0],R[-1,0]),len(c),"K %.4f"%K(R,c) if len(c) else ""); 
        sys.exit()
    D={o:rows(d) for o,d in T.items()}; print("Oh,K,radii of 60,from r_j,to r_j,window,K of the four full ones over the same part (mean),its sample SD")
    for o,R in D.items():
        c=cover(R); full=len(c)==60; q=[K(D[f],c) for f in FULL if len(cover(D[f]))==60]
        print("%s,%.4f,%d,%.3e,%.3e,%s,%s"%(o,K(R,c),len(c),c[0],c[-1],"full" if full else "PARTIAL","" if full or len(q)<4 else "%.4f,%.4f"%(np.mean(q),np.std(q,ddof=1))))
    k=[K(D[f],G) for f in FULL if len(cover(D[f]))==60]
    print("mean of the full ones (%d of 4): %.4f, sample SD %.4f"%(len(k),np.mean(k),np.std(k,ddof=1) if len(k)>1 else float("nan")))
