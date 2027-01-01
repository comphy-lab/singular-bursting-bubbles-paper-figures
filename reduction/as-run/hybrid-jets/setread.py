"""setread.py: the cut-radius set. For each jet: kinetic energy ratio within 6 cut radii (transfer.json), wall half-angle and spread over 5, 10, 20 r_n
at the state cut (conewall.read), maximum of We_j = Q_j^2/(pi^2 r_j^3) beyond 1.5 cut radii with its falls on both sides, difference from the 6e-5 run. --rows: 18 rows per run.
We_j at the maximum is the largest saved row; r_j also from a parabola in ln r_j through the rows within 1% of the maximum (flat maxima)."""
import json,os,sys
import numpy as np
sys.path.insert(0,os.path.dirname(__file__)); import conewall
C='RUNS/HYBRID_FIRST/machine1/runs/'; K='RUNS/HYBRID_RUNS/runs/'
S=[('025',C,'3.29e-4','1.32e-4','JO025a-cut6e-5'),('027',C,'3.43e-4','1.37e-4','JO027a-cut6e-5'),('030',C,'4.63e-4','1.85e-4','JA3d-cut6e-5'),('035',K,'8.48e-4','3.39e-4','JO035c-cut6e-5'),('040',C,'1.380e-3','5.52e-4','JO040a-cut6e-5')]
def load(p):
    o=[]
    for l in open(p+'/collapse.txt').read().splitlines()[1:]:
        v=l.split('\t')
        try: o.append([float(v[i]) for i in (0,10,12,11,50,5)])
        except Exception: pass
    a=np.array(o).reshape(-1,6); return a
def peak(a,cut):
    b=a[np.isfinite(a[:,1])&np.isfinite(a[:,2])&(a[:,1]>1.5*cut)]
    if len(b)<5: return None
    W=b[:,2]**2/np.pi**2/b[:,1]**3; i=int(np.argmax(W)); m=(W>.99*W[i]); x=np.log(b[m,1]); r2=np.nan
    if m.sum()>5:
        q=np.polyfit(x-x.mean(),W[m],2)
        if q[0]<0: r2=np.exp(x.mean()-q[1]/2/q[0])
    return dict(W=W[i],r=b[i,1],rp=r2,inn=1-W[0]/W[i] if i else 0.,infall=1-W[:i+1].min()/W[i],out=1-W[i:].min()/W[i],last=b[-1,1],b=b,We=W)
if __name__=='__main__':
    for oh,D,c2,c5,J in S:
        O=float('.'+oh); ref=peak(load((K if J=='JO035c-cut6e-5' else C)+J),6e-5)
        print('.%s  6e-5 run: We_j %.2f r_j %.3e (parabola %.3e) Re_j %.1f'%(oh,ref['W'],ref['r'],ref['rp'],(ref['W']*ref['r'])**.5/O))
        for c in (c2,c5):
            n='J%s-cut%s'%(oh,c); p=D+n; cut=float(c)
            t=json.load(open(p+'/transfer.json')); e=t['budget_projected']['local']['kinetic_energy']/t['budget_transferred']['local']['kinetic_energy']
            rn,o,_=conewall.read(D+'N%s-set/neck-r%.6f.npz'%(oh,cut)); h=np.array(o['up'][2:]); sp=(h.max()-h.min())/h.mean()*100
            s='  %s r_m/%.1f energy %.4f wall %s spread %.0f%%'%(c,ref['r']/cut,e,'/'.join('%.1f'%q for q in h),sp)
            k=peak(load(p),cut)
            if k is None: print(s,'| no row beyond 1.5 cut radii yet'); continue
            print(s,'| max %.2f at %.3e (par. %.3e = %.1f cut radii) Re_j %.1f; falls: inside %.1f%%, outside %.1f%%; last r_j %.2e | against 6e-5: We_j %+.2f%%, r_j %+.1f%% (par. %+.1f%%)'%(k['W'],k['r'],k['rp'],k['r']/cut,(k['W']*k['r'])**.5/O,100*k['infall'],100*k['out'],k['last'],100*(k['W']/ref['W']-1),100*(k['r']/ref['r']-1),100*(k['rp']/ref['rp']-1)))
            if '--rows' in sys.argv:
                b=k['b']; x=np.geomspace(b[0,1],b[-1,1],18); print('r_j,We_j,v_j,tau,z_b')
                for q in x:
                    f=lambda j:np.interp(q,np.maximum.accumulate(b[:,1]),b[:,j]); Q=f(2); print('%.4e,%.2f,%.2f,%.4e,%.5f'%(q,Q*Q/np.pi**2/q**3,Q/np.pi/q**2,f(4),f(3)))
