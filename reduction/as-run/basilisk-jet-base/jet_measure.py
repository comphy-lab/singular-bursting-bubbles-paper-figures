"""measure.py <group> <of>: jet base of every saved frame, outer range. Surface = highest f=1/2 crossing in each radial column (L/geom.surf).
Base = lowest local minimum of that surface off the axis. Narrow reading: vertex of the parabola through 7 local columns (as L/measure.py).
Wide reading: least-squares parabola over |r-r_j| < max(3.5 h, 0.12 r_j), for the flat trough further out.
Q = 2 pi int_0^{r_j} u_z r dr on the plane through the base (two cell rows, linear). u_j = Q/(pi r_j^2), We_j = Q^2/(pi^2 r_j^3)."""
import glob,sys,csv,numpy as np
from geom import load,surf
from runs import RUNS
g,n=int(sys.argv[1]),int(sys.argv[2]); out=[]; TC={k:v[2] for k,v in RUNS.items()}; F=[f for f in sorted(glob.glob('cells/*.npy')) if float(f.split('_')[1])>TC[int(f.split('/')[1].split('_')[0])]+1e-9][g::n]
for fn in F:
    c,t,it,a=load(fn); a=a[a[:,0]<.75]; rr,zz,lev,st=surf(a,rmax=2.15); ok=~np.isnan(lev)&(zz>-3)
    z,r,dx,fr,u,v=a.T
    m=ok&(rr>2*lev)&(rr<.3); k=np.flatnonzero(m)[np.argmin(zz[m])]
    # centre of the flat lowest stretch
    def col(x,h): s=np.abs(rr-x)<h/2; return zz[s&ok].mean()
    h=lev[k]; r0=(np.floor(rr[k]/h)+.5)*h
    def narrow(r0):
        c7=r0+h*np.arange(-3,4)
        for _ in range(12):
            if c7[0]<=0: return None
            y=np.array([col(x,h) for x in c7]); j=int(np.argmin(y))
            if j==3: break
            c7=c7+(j-3)*h
        A,B,C=np.polyfit((c7-c7[3])/h,y,2)
        if A<=0 or abs(B/(2*A))>1.5: return None
        return c7[3]-h*B/(2*A), C-B*B/(4*A), h/(2*A)     # radius of curvature h^2/(2 A)/... in units: z=A s^2, s=dr/h -> Rc=h^2/(2A)
    def wide(R):
        for _ in range(8):
            w=max(3.5*h,.12*R); s=ok&(np.abs(rr-R)<w)&(rr>0)
            p=np.polyfit(rr[s]-R,zz[s],2)
            if p[0]<=0: return None
            d=-p[1]/(2*p[0]); d=np.clip(d,-w/2,w/2); R=R+d
            if abs(d)<1e-6: break
        res=zz[s]-np.polyval(p,rr[s]-(R-d)); return R,p[2]-p[1]**2/(4*p[0]),1/(2*p[0]),res.std()
    def flux(R,Z):
        def disc(p):
            q=(np.abs(z-p)<dx/2)&(r-dx/2<R); W=(np.minimum(R,r[q]+dx[q]/2)**2-(r[q]-dx[q]/2)**2)/2
            return u[q]@W, fr[q]@W/(R*R/2), W.sum()/(R*R/2), (dx[q]@W)/W.sum(), dx[q].max()
        zc=(np.floor((Z+6)/st-.5)+.5)*st-6+1e-9; fq=(Z-zc)/st; A,B=disc(zc),disc(zc+st)
        if abs(A[2]-1)>2e-3 or abs(B[2]-1)>2e-3: return None
        return 2*np.pi*((1-fq)*A[0]+fq*B[0]),(1-fq)*A[1]+fq*B[1],A[3],A[4]
    try: N=narrow(r0); W=wide(N[0] if N else rr[k])
    except (TypeError,ValueError): print('no clear minimum',fn); continue
    d=dict(run=c,Oh=RUNS[c][1],t=t,h=h,level=int(round(np.log2(10/h))),z_axis=zz[0],r_low=rr[k],z_low=zz[k])
    # how well defined: rise of the surface to each side, and width of the stretch within one cell of the minimum
    zi=zz[ok&(rr<rr[k])]; d['rise_in']=zi.max()-zz[k] if len(zi) else 0
    so=ok&(rr>rr[k]); d['rise_out']=zz[so].max()-zz[k]; d['r_rim']=rr[so][np.argmax(zz[so])]
    near=ok&(zz<zz[k]+h); i=k
    lo=k
    while lo>0 and near[lo-1]: lo-=1
    hi=k
    while hi<len(rr)-1 and near[hi+1]: hi+=1
    d['flat_lo'],d['flat_hi']=rr[lo],rr[hi]
    for nm,X in (('n',N),('w',W)):
        q=flux(*X[:2]) if X else None
        d.update({f'r{nm}':X[0] if X else np.nan,f'z{nm}':X[1] if X else np.nan,f'Q{nm}':q[0] if q else np.nan,f'liq{nm}':q[1] if q else np.nan})
        d[f'We{nm}']=q[0]**2/(np.pi**2*X[0]**3) if q and q[0]>0 else np.nan; d[f'u{nm}']=q[0]/(np.pi*X[0]**2) if q else np.nan
        if nm=='w': d['hdisc_max']=q[3] if q else np.nan
    d['Rc']=W[2] if W else np.nan; d['res']=W[3] if W else np.nan; out.append(d)
w=csv.DictWriter(open(f'm{g}.csv','w'),list(out[0])); w.writeheader(); w.writerows(out)
