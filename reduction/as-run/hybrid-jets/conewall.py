"""conewall.py: the wall at a saved neck. For each side (up: above the neck, dn: below) the local half-angle atan(dr/d|z-z_n|) in degrees at r = 2, 3, 5, 10, 20 r_n, on the single-valued stretch from the neck. Slope over r/1.3 to 1.3 r. Reads neck-r*.npz only."""
import numpy as np,sys
from scipy.interpolate import PchipInterpolator as P
def side(x,k,s):
    i=k
    while 0<=i+s<len(x) and (x[i+s,1]-x[i,1])*s>0 and x[i+s,0]>=x[i,0]*(1-1e-3): i+=s
    a=x[k:i+1] if s>0 else x[i:k+1][::-1]
    return a[:,0],np.abs(a[:,1]-x[k,1])
def read(f,q=(2,3,5,10,20)):
    d=np.load(f); x=d["main"]; m=np.where((x[:,1]<-1.4)&(x[:,0]>1e-6))[0]
    lo=[i for i in range(1,len(x)-1) if x[i,0]<=x[i-1,0] and x[i,0]<x[i+1,0] and x[i,0]<2e-3 and x[i,0]>1e-6]; k=min(lo,key=lambda i:x[i,0]); rn=x[k,0]; o={}
    for n,s in(("up",1),("dn",-1)):
        r,h=side(x,k,s); r=np.maximum.accumulate(r); u=np.r_[True,np.diff(r)>1e-3*rn/18]; f_=lambda c:np.interp(c,r[u],h[u]); o[n]=[np.degrees(np.arctan(c*rn*(1.3-1/1.3)/(f_(c*rn*1.3)-f_(c*rn/1.3)))) if c*rn*1.3<r[-1] else np.nan for c in q]
    return rn,o,r[-1]
if __name__=="__main__":
    print("half-angle (deg) at r = 2 3 5 10 20 r_n")
    for f in sys.argv[1:]:
        try: rn,o,_=read(f); print("%-46s r_n %.2e | up "%("/".join(f.split("/")[-2:]),rn)+" ".join("%5.1f"%v for v in o["up"])+" | dn "+" ".join("%5.1f"%v for v in o["dn"]))
        except Exception as e: print(f,type(e).__name__,e)
