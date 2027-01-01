"""finaltable.py [OUT.csv]: the final table of Fig. 6 (one row per Oh), read from the stored rows with score537's reading. Local files only."""
import sys,numpy as np
from score537 import rows
B='RUNS/'; C=B+'HYBRID_FIRST/machine1/runs/'; K=B+'HYBRID_RUNS/runs/'; O=K+'machine2/'; H=K+'../machine3/second/runs/'; Z=K+'../machine3/'
def rd(d,cut):
    R=rows(d if isinstance(d,list) else [d]); r,Q=R[:,1],R[:,2]; m=r>=1.5*cut; r,Q=r[m],Q[m]; W=Q**2/np.pi**2/r**3; i=int(W.argmax()); lo=hi=i
    while lo>0 and W[lo-1]>=.95*W[i]: lo-=1
    while hi<len(W)-1 and W[hi+1]>=.95*W[i]: hi+=1
    x,y=np.log(r[lo:hi+1]),np.log(W[lo:hi+1]); q=np.polyfit(x-x.mean(),y,2); xv=x.mean()-q[1]/2/q[0]
    return dict(W=W[i],r=r[i],Wf=np.exp(np.polyval(q,xv-x.mean())),rf=np.exp(xv),full=hi<len(W)-1 and lo>0,fo=1-W[-1]/W[i],fi=1-W[:i+1].min()/W[i],end=r[-1])
# Oh, cells, cut of the point, run, spread %, 10-cell run, second cuts (cut, run, spread)
T=[('.020',20,6e-5,K+'JO020k20-cut6e-5',2,O+'JO020k10-cut6e-5',[(1.16e-4,Z+'020k20/runs/J020k20-cut0.000116',24)]),
('.021',20,6e-5,O+'JO021k20-cut6e-5',2,K+'JO021k10-cut6e-5',[(1.16e-4,H+'J021k20-cut0.000116',23)]),
('.0225',20,6e-5,K+'JO0225k20-cut6e-5',3,K+'JO0225k10-cut6e-5',[(1.27e-4,Z+'0225k20/runs/J0225k20-cut0.000127',23)]),
('.0235',20,6e-5,K+'JO0235k20-cut6e-5',4,K+'JO0235k10-cut6e-5-machine3',[(1.38e-4,H+'J0235k20-cut0.000138',24)]),
('.025',20,6e-5,K+'JO025k20-cut6e-5',5,O+'JO025k10-cut6e-5',[(1.55e-4,K+'J025k20-cut0.000155',22)]),
('.027',20,6e-5,K+'JO027k20-cut6e-5',7,K+'JO027k10-cut6e-5',[(1.54e-4,Z+'027k20/runs/J027k20-cut0.000154',12)]),
('.030',20,6e-5,K+'JO030k20R-cut6e-5',8,K+'JO030k10R-cut6e-5',[(1.83e-4,K+'J030k20R-cut0.000183',3)]),
('.0325',20,6e-5,K+'JO0325k20-cut6e-5',10,K+'JO0325-cut6e-5',[(2.44e-4,H+'J0325k20-cut0.000244',None)]),
('.035',20,6e-5,O+'JO035k20-cut6e-5',13,K+'JO035c-cut6e-5',[(3.35e-4,H+'J035k20-cut0.000335',5)]),
('.0375',20,6e-5,K+'JO0375k20-cut6e-5',14,O+'JO0375-cut6e-5',[(4.37e-4,H+'J0375k20-cut0.000437',None)]),
('.040',20,6e-5,K+'JO040k20-cut6e-5',15,C+'JO040a-cut6e-5',[(5.51e-4,H+'J040k20-cut0.000551',11)]),
('.0425',20,6e-5,O+'JO0425k20-cut6e-5',17,O+'JO0425-cut6e-5',[(7.12e-4,H+'J0425k20-cut0.000712',23)]),
('.045',10,6e-5,[C+'JO045-cut6e-5',C+'JO045-cut6e-5-far'],36,None,[(1.5e-4,[C+'JO045-cut1.5e-4',C+'JO045-cut1.5e-4-far'],36)]),
('.050',10,3e-4,K+'JO050n-s-thr3e-4',None,None,[(1.5e-4,K+'JO050n-s-thr1.5e-4',None)])]
out=[]
for oh,n,c,d,sp,ten,sec in T:
    o=float(oh); a=rd(d,c); L=(16.7*o/5.74)**2.84; cuts=1; txt=[]
    for c2,d2,s2 in sec:
        try: b=rd(d2,c2)
        except Exception as e: txt.append('%.3g: no row yet'%c2); continue
        ok=b['fo']>=.02 and b['fi']>=.02 and b['r']>=3*c2; cuts+=ok
        txt.append('%.3g: We_j %.2f (%+.1f%%), r_m %.3e (%+.1f%%), fall outside %.2f%%, %s'%(c2,b['W'],100*(b['W']/a['W']-1),b['r'],100*(b['r']/a['r']-1),100*b['fo'],'past 2%' if ok else 'NOT past 2%'))
    if ten: t=rd(ten,6e-5); dW,dr=a['W']/t['W']-1,a['r']/t['r']-1; e='%.1f,%.3e'%(2*a['W']-t['W'],2*a['r']-t['r']); s='%+.1f,%+.1f,%+.1f,%+.1f'%(100*dW,100*dr,100*(1-t['W']/a['W']),100*(1-t['r']/a['r']))
    else: s='not tested with 20 cells,,,'; e=','
    out.append('%s,%d,%.3g,%d,%.2f,%.3e,%.3e,%s,%.1f,%.3e,%.2f,%+.1f,%s,%s,%s,%s,%s,%.1f,%.1f'%(oh,n,c,cuts,a['W'],a['r'],a['rf'],'yes' if a['full'] else 'SHORT',(a['W']*a['r'])**.5/o,L,a['r']/L,100*(L/a['r']-1),'ON' if abs(L/a['r']-1)<=.2 else 'OFF',s,e,{'.025':'-4.9 (10 cells),+5.9 (10 cells)','.050':'-0.3,+2.3'}.get(oh,'not tested,not tested'),'' if sp is None else sp,100*a['fi'],100*a['fo'])); print(out[-1],'|',' ; '.join(txt))
h='Oh,cells,cut,counted_cuts,We_j_max,r_m_row,r_m_fit,fit_window_complete,Re_j,r_forecast,r_m/forecast,forecast/r_m-1_%,line,change_We_j_from_10_cells_%,change_r_m_from_10_cells_%,remaining_We_j_first_order_%,remaining_r_m_first_order_%,We_j_extrapolated,r_m_extrapolated,levels_We_j_%,levels_r_m_%,wall_spread_%,fall_inside_%,fall_outside_%'
print(h)
if len(sys.argv)>1: open(sys.argv[1],'x').write(h+'\n'+'\n'.join(out)+'\n')
