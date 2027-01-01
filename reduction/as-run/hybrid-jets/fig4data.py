"""fig4data.py [WRITE]: Fig. 4 from the 20-cell jets One jet per Oh, unscaled, from its cut to r_j .03: .025 cut 1.55e-4, .030 cut 1.83e-4, .035 and .040 cut 6e-5.
RULE for the first row, same at the four Oh: r_j >= 1.5 cuts AND from there on We_j within 1 % of the other cut of the same neck at every row that both have.
tau = time - time of this jet's own cut (build_hybrid.py: time - tau of the first row). Rows: r_j smaller than in every later row (build_hybrid.py). Q_j = pi r_j^1.5 We_j^.5."""
import math,sys,os,glob
import numpy as np
H="RUNS/HYBRID_RUNS/"; O="RUNS/HYBRID_FIRST/machine2/runs/"; R=H+"runs/"; S=H+"machine3/second/runs/"
V=os.path.join(os.path.dirname(os.path.abspath(__file__)),"../curves/"); LAST=1.  # the first row beyond .03 stays
t=lambda n: sorted(glob.glob(R+n+"-t[0-9]*"),key=lambda p:int(p.rsplit("-t",1)[1]))
MAIN={".025":("1.55e-4",[R+"J025k20-cut0.000155"]+t("J025k20-cut0.000155")),".030":("1.83e-4",[R+"J030k20R-cut0.000183",O+"J030k20R-cut0.000183-on",S+"J030k20R-cut0.000183-on2"]),
 ".035":("6e-5",[O+"JO035k20-cut6e-5"]+t("JO035k20-cut6e-5")),".040":("6e-5",[R+"JO040k20-cut6e-5"]+t("JO040k20-cut6e-5"))}
OTHER={".025":("6e-5",[R+"JO025k20-cut6e-5"]),".030":("6e-5",[R+"JO030k20R-cut6e-5"]),".035":("3.35e-4",[S+"J035k20-cut0.000335"]),".040":("5.51e-4",[S+"J040k20-cut0.000551"])}
def read(p):
    L=open(p+"/collapse.txt").read().split("\n"); h=L[0].lstrip("# ").split("\t"); i=[h.index(x) for x in("time","tau","r_j","Q_j","step")]; n=len(h)
    return np.array([[float(x.split("\t")[k]) for k in i] for x in L[1:] if x and x[0]!="#" and len(x.split("\t"))==n])
def jet(ds,show=False):
    """time of the cut; rows time, tau, r_j, v_j, We_j, step"""
    P=[read(d) for d in ds]; cut=P[0][0,0]-P[0][0,1]; A=P[0]
    for d,p in zip(ds[1:],P[1:]):
        e=np.nanmax(A[:,2]); q=p[np.isfinite(p[:,2])]; w=lambda a:a[:,3]**2/math.pi**2/a[:,2]**3
        a=A[np.isfinite(A[:,2])]; k=q[(q[:,2]<=e*(1+1e-6))]
        if show: print("   join %s at r_j %.5e: We_j %+.4f %%, time %+.1e"%(os.path.basename(d),q[0,2],100*(w(q[:1])[0]/np.interp(q[0,2],a[:,2],w(a))-1),q[0,0]-np.interp(q[0,2],a[:,2],a[:,0])))
        n=q[(q[:,2]>e)&(q[:,4]>A[-1,4])]; assert n[0,2]<1.05*e; A=np.vstack([A,n])
    A=A[np.isfinite(A).all(1)&(A[:,3]>0)]; A=A[A[:,2]<np.append(np.minimum.accumulate(A[::-1,2])[::-1][1:],np.inf)]
    r,q=A[:,2],A[:,3]; return cut,np.column_stack([A[:,0],A[:,0]-cut,r,q/math.pi/r**2,q**2/math.pi**2/r**3,A[:,4]])
def at(J,x,c=4): return np.exp(np.interp(np.log(x),np.log(J[:,2]),np.log(J[:,c]),left=np.nan,right=np.nan))
def start(oh,J,tol=.01):
    _,K=jet(OTHER[oh][1]); r=J[(J[:,2]>=K[0,2])&(J[:,2]<=K[-1,2]),2]; d=at(J,r)/at(K,r)-1; bad=np.flatnonzero(abs(d)>tol); lo=max(1.5*float(MAIN[oh][0]),1.5*float(OTHER[oh][0]))
    first=r[bad[-1]+1] if len(bad) and bad[-1]+1<len(r) else r[0]
    return max(first,1.5*float(MAIN[oh][0])),K,r,d
def data(): return {o:jet(d)[1] for o,(c,d) in MAIN.items()}
if __name__=="__main__":
    for oh,(c,ds) in MAIN.items():
        cut,J=jet(ds,True); s,K,r,d=start(oh,J); T=J[(J[:,2]>=s*(1-1e-9))&(J[:,2]<=LAST)]; G=r>=s
        print("%s cut %s, tau 0 at t %.10f; jet rows from r_j %.3e; other cut (%s) has %.3e to %.3e; FIRST ROW %.4e; from there the cuts differ by %+.2f to %+.2f %% over %d rows, before it up to %.1f %%; %d rows to %.4e"%(oh,c,cut,J[0,2],OTHER[oh][0],K[0,2],K[-1,2],s,100*d[G].min(),100*d[G].max(),G.sum(),100*abs(d).max(),len(T),T[-1,2]))
        assert (np.diff(T[:,1])>0).all()
        L="tau,r_j,v_j,We_j,Q_j,cut\n"+"".join("%.8e,%.8e,%.6f,%.6f,%.8e,%s\n"%(x[1],x[2],x[3],x[4],math.pi*x[2]**1.5*x[4]**.5,c) for x in T)
        if "WRITE" in sys.argv: open(V+"fig4-20cells-%s.csv"%oh[1:],"x").write(L)
        g=np.geomspace(T[0,2],T[-1,2],45); i=np.unique([abs(np.log(T[:,2]/y)).argmin() for y in g])
        if "SHOW" in sys.argv:
            print("Oh %s\ntau,r_j,v_j,We_j,cut"%oh); [print("%.5e,%.5e,%.3f,%.2f,%s"%(T[k,1],T[k,2],T[k,3],T[k,4],c)) for k in i]
