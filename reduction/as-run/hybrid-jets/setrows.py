"""setrows.py OH...: 18 rows of the r_m/5 jet of each Oh (r_j, We_j, v_j, tau, z_b) from 1.5 cut radii to the end, one of them the maximum; then the difference of its line from the 6e-5 line."""
import sys,numpy as np, setread as s
for oh,D,c2,c5,J in s.S:
    if oh not in sys.argv[1:]: continue
    k=s.peak(s.load(D+'J%s-cut%s'%(oh,c5)),float(c5)); b=k['b']; r=np.maximum.accumulate(b[:,1]); g=np.r_[True,np.diff(r)>0]
    ref=s.load((s.K if oh=='035' else s.C)+J); ref=ref[np.isfinite(ref[:,1])&np.isfinite(ref[:,2])]; rr=np.maximum.accumulate(ref[:,1]); h=np.r_[True,np.diff(rr)>0]
    Q=lambda q:np.exp(np.interp(np.log(q),np.log(r[g]),np.log(b[g,2]))); Q0=lambda q:np.exp(np.interp(np.log(q),np.log(rr[h]),np.log(ref[h,2]))); f=lambda q,j:np.interp(np.log(q),np.log(r[g]),b[g,j])
    x=np.geomspace(r[0],r[-1],18); i=np.argmin(abs(np.log(x/k['r']))); x[i]=k['r']; print('Oh,cut,r_j,We_j,v_j,tau,z_b')
    for q in x: print('.%s,%s,%.4e,%.2f,%.2f,%.4e,%.5f'%(oh,c5,q,Q(q)**2/np.pi**2/q**3,Q(q)/np.pi/q**2,f(q,4),f(q,3)))
    y=np.geomspace(max(r[0],rr[0]),min(r[-1],rr[-1]),200); d=100*((Q(y)/Q0(y))**2-1); print('# against 6e-5 along the line: first %+.2f last %+.2f extremes %+.2f %+.2f at r_j %.2e %.2e, up to r_j %.2e'%(d[0],d[-1],d.min(),d.max(),y[d.argmin()],y[d.argmax()],y[-1]))
    w=k['We']>.999*k['W']; print('# within .1%% of the maximum: %.2e to %.2e'%(b[w,1].min(),b[w,1].max()))
