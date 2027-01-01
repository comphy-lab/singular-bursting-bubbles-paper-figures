"""rows.py KEY [N]: r_j, We_j, v_j, Re_j of a line, about N log-spaced real rows (no interpolation) to its end. We_j = Q^2/(pi^2 r_j^3), v_j = Q/(pi r_j^2), Re_j = sqrt(We_j r_j)/Oh. rows.py pair40: both .040 cuts on common radii."""
import sys,os,numpy as np
B='RUNS/'; K=B+'HYBRID_RUNS/runs/'; C=B+'HYBRID_FIRST/machine1/runs/'
R={'25':(.025,C+'JO025a-cut6e-5',C+'JO025a-cut6e-5-far'),'35':(.035,K+'JO035a',K+'JO035a-far'),'27':(.027,C+'JO027a-cut6e-5',C+'JO027a-cut6e-5-far'),'40a':(.04,C+'JO040a-cut6e-5',C+'JO040a-cut6e-5-far'),'40':(.04,K+'JO040',K+'JO040-far')}
def line(k):
    r=np.array([]);q=np.array([])
    for n in R[k][1:]:
        if not os.path.exists(n+'/collapse.txt'): continue
        a=np.genfromtxt(n+'/collapse.txt',delimiter='\t',skip_header=1,usecols=(10,12),invalid_raise=False); a=a[np.isfinite(a).all(1)]; m=a[:,0]>(r.max() if len(r) else 0); r=np.r_[r,a[m,0]]; q=np.r_[q,a[m,1]]
    m=np.r_[True,r[1:]>np.maximum.accumulate(r)[:-1]]; return R[k][0],r[m],q[m]
if __name__=='__main__':
    k=sys.argv[1]
    if k=='pair40':
        o,r,q=line('40a'); _,s,p=line('40'); f=lambda x,r,q:np.exp(np.interp(np.log(x),np.log(r),np.log(q)))**2/np.pi**2/x**3
        print('r_j,We_j_cut6e-5,We_j_cut1.5e-4,diff_percent')
        for x in np.geomspace(1e-3,min(3.8e-3,r[-1]),15): a,b=f(x,r,q),f(x,s,p); print('%.4e,%.2f,%.2f,%+.2f'%(x,a,b,100*(a/b-1)))
    else:
        o,r,q=line(k); n=int(sys.argv[2]) if len(sys.argv)>2 else 35; w=q**2/np.pi**2/r**3; i=sorted({int(abs(np.log(r/x)).argmin()) for x in np.geomspace(r[0],r[-1],n)}|{int(w.argmax())}); print('r_j,We_j,v_j,Re_j')
        for j in i: print('%.4e,%.4g,%.4g,%.2f'%(r[j],w[j],q[j]/np.pi/r[j]**2,np.sqrt(w[j]*r[j])/o))
