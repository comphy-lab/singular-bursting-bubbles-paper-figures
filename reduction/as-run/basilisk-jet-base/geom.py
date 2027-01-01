import numpy as np
from pathlib import Path
def load(f): 
    c,t,it=Path(f).stem.split('_'); return int(c),float(t),int(it),np.load(f)
def surf(a,rmax=.7):
    """open surface: highest f>=1/2 crossing in every radial column at the finest leaf size"""
    z,r,dx,f=a[:,:4].T; st=dx.min(); n=int(rmax/st)
    top=np.full(n,-9.)
    lev=np.full(n,np.nan); fz=np.full(n,np.nan); up=np.full(n,np.nan)
    L=f>=.5
    j=np.rint((r-dx/2)/st).astype(int); m=np.rint(dx/st).astype(int)
    for mm in np.unique(m):
        k=np.flatnonzero(L&(m==mm)&(j<n))
        if len(k)==0: continue
        k=k[np.argsort(z[k])]; idx=(j[k][:,None]+np.arange(mm)); zz=np.repeat(z[k],mm); ff=np.repeat(f[k],mm); idx=idx.ravel()
        ok=idx<n; idx,zz,ff=idx[ok],zz[ok],ff[ok]
        t2=np.full(n,-9.); f2=np.zeros(n); t2[idx]=zz; f2[idx]=ff   # ascending z: last wins
        b=t2>top; top[b]=t2[b]; fz[b]=f2[b]; lev[b]=mm*st
    # cell above (f<1/2): highest-liquid neighbour by height function over +-2 cells
    out=top.copy()
    for mm in np.unique(m):
        k=np.flatnonzero((m==mm)&(j<n)&(f<.5)&(f>1e-6))
        idx=(j[k][:,None]+np.arange(mm)); zz=np.repeat(z[k],mm); ff=np.repeat(f[k],mm); idx=idx.ravel(); ok=idx<n
        t2=np.full(n,np.nan); idx,zz,ff=idx[ok],zz[ok],ff[ok]
        hit=np.abs(zz-top[idx]-(lev[idx]+mm*st)/2)<.3*st
        t2[idx[hit]]=ff[hit]; b=~np.isnan(t2); up[b]=t2[b]
    up=np.where(np.isnan(up),0,up)
    out=top+lev*np.where(fz>up,(fz-.5)/np.maximum(fz-up,1e-9),0)
    return (np.arange(n)+.5)*st,out,lev,st
def troughs(r,z,lev,depth=2.):
    """local minima of z (r>0) deeper than `depth` local cells on both sides; plus axis value"""
    s=lev.copy(); out=[]
    i=0; n=len(z)
    lm=np.flatnonzero((z[1:-1]<=z[:-2])&(z[1:-1]<z[2:]))+1
    for k in lm:
        d=depth*lev[k]
        L=np.flatnonzero(z[:k][::-1]<z[k]-1e-12); R=np.flatnonzero(z[k:]<z[k]-1e-12)
        l0=k-L[0]-1 if len(L) else 0; r0=k+R[0] if len(R) else n
        if z[l0:k+1].max()-z[k]>d and z[k:r0].max()-z[k]>d: out.append(k)
    return out
