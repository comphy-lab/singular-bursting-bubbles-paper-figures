"""score537.py CUT RUN_DIR... [--all]: second cuts. Rows: r_j rising (above its running maximum), r_j >= 1.5 cut unless --all. Fit: ln We_j against ln r_j, parabola through the contiguous rows with We_j >= .95 of the largest.
n = -dln v_j/dln r_j, straight line over |ln(r_j/x)| <= .15, at least 4 rows, window complete; We_j(x) interpolated in logarithms."""
import sys,numpy as np
def rows(ds):
    R=np.zeros((0,3))
    for d in ds:
        a=[]
        for l in open(d+'/collapse.txt').read().splitlines()[1:]:
            v=l.split('\t')
            try: a.append([float(v[1]),float(v[10]),abs(float(v[12]))])
            except Exception: pass
        a=np.array(a).reshape(-1,3); a=a[np.isfinite(a).all(1)]
        if len(R): a=a[a[:,0]>R[-1,0]]
        R=np.vstack([R,a])
    k=np.r_[True,R[1:,1]>np.maximum.accumulate(R[:,1])[:-1]]; return R[k]
def at(r,W,v,x,h=.15):
    m=abs(np.log(r/x))<=h+1e-9; full=r[0]<=x*np.exp(-h)*1.0001 and r[-1]>=x*np.exp(h)*.9999
    n=-np.polyfit(np.log(r[m]),np.log(v[m]),1)[0] if m.sum()>=2 else np.nan
    return n,(np.exp(np.interp(np.log(x),np.log(r),np.log(W))) if r[0]<=x<=r[-1] else np.nan),int(m.sum()),full
if __name__=='__main__':
    A=[a for a in sys.argv[1:] if a[:2]!='--']; cut=float(A[0]); R=rows(A[1:]); r,Q=R[:,1],R[:,2]
    j=np.diff(np.log(r)); print('rows %d, r_j %.4e to %.4e; largest step in ln r_j %.3f at %.3e'%(len(r),r[0],r[-1],j.max(),r[j.argmax()]))
    m=r>=(0 if '--all' in sys.argv else 1.5*cut); r,Q=r[m],Q[m]; W=Q**2/np.pi**2/r**3; v=Q/np.pi/r**2; i=int(W.argmax())
    print('readable rows %d from %.4e; largest We_j %.2f at %.4e = %.2f cut radii; falls: inside %.2f%% (to %.2f at %.3e), outside %.2f%% (to %.2f at %.3e)'%(len(r),r[0],W[i],r[i],r[i]/cut,100*(1-W[:i+1].min()/W[i]),W[:i+1].min(),r[W[:i+1].argmin()],100*(1-W[i:].min()/W[i]),W[i:].min(),r[i+W[i:].argmin()]))
    lo=hi=i
    while lo>0 and W[lo-1]>=.95*W[i]: lo-=1
    while hi<len(W)-1 and W[hi+1]>=.95*W[i]: hi+=1
    x,y=np.log(r[lo:hi+1]),np.log(W[lo:hi+1]); q=np.polyfit(x-x.mean(),y,2); xv=x.mean()-q[1]/2/q[0]; print('fit: %d rows %.3e to %.3e (complete inside %s, outside %s), curvature %.3f, vertex inside %s: We_j %.2f at %.4e; worst residual %.2f%%'%(hi-lo+1,r[lo],r[hi],lo>0,hi<len(W)-1,q[0],x[0]<=xv<=x[-1],np.exp(np.polyval(q,xv-x.mean())),np.exp(xv),100*abs(np.expm1(y-np.polyval(q,x-x.mean()))).max()))
    print('Re_j x Oh: %.4f (row), %.4f (fit)'%((W[i]*r[i])**.5,(np.exp(np.polyval(q,xv-x.mean()))*np.exp(xv))**.5))
    for x0 in (1.5e-4,1.8e-4,4.8e-4):
        print('r_j %.1e: n %.4f We_j %.2f (%d rows, full window %s)'%((x0,)+at(r,W,v,x0)))
