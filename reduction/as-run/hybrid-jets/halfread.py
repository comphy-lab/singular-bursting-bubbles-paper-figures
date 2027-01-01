"""halfread.py TAG...: the jet cut at r_m/2 against the 6e-5 jet (20 cells): rows from r_j >= the cut; largest stored row decides (2 % We_j, 5 % r_j), fit beside it.
WRITE=1 writes ../curves/half-rm-<oh>-28Dec.csv (all rows, never overwritten). SELF=1: reads the r_m/5 jet instead (test of this script)."""
import sys,os,glob,json,math
import numpy as np
from kwin import rows,H,O
M={"020k20":(H+"runs/JO020k20-cut6e-5"),"021k20":O+"JO021k20-cut6e-5","0225k20":H+"runs/JO0225k20-cut6e-5","0235k20":H+"runs/JO0235k20-cut6e-5","025k20":H+"runs/JO025k20-cut6e-5","027k20":H+"runs/JO027k20-cut6e-5",
"030k20R":H+"runs/JO030k20R-cut6e-5","0325k20":H+"runs/JO0325k20-cut6e-5","035k20":O+"JO035k20-cut6e-5","0375k20":H+"runs/JO0375k20-cut6e-5","040k20":H+"runs/JO040k20-cut6e-5","0425k20":O+"JO0425k20-cut6e-5"}
def top(R,lo):
    r=R[:,0]; w=r*R[:,1]**2; k=r>=lo; r,w=r[k],w[k]; i=int(w.argmax()); m=w>.95*w[i]; x=np.log(r[m]); p=np.polyfit(x-x.mean(),w[m],2)     # as in settab28.py; We_j = v_j^2 r_j
    return w[i],r[i],math.exp(x.mean()-p[1]/2/p[0]),100*(1-w[0]/w[i]),100*(1-w[-1]/w[i]),r,w,R[k,1]
if __name__=="__main__":
    print("Oh,cut,cut/r_m,max We_j,r_m (row),r_m (fit),Re_j,dWe_j %,dr_m % (row),dr_m % (fit),fall inside/outside %,verdict")
    for t in sys.argv[1:]:
        g=sorted(glob.glob(H+"runs/J%s-cut*"%t)+(glob.glob(H+"machine3/*/runs/J%s-cut*"%t) if os.environ.get("SELF") else []))
        for d in g:
            if d.rsplit("-t",1)[-1].isdigit() or not os.path.exists(d+"/transfer.json"): continue
            a=json.load(open(d+"/transfer.json"))["args"]; c=float(a["cut"]); oh=float(a["oh"]); W,rm,rf,_,_,r0,w0,_=top(rows([M[t]]),9e-5)
            if not os.environ.get("SELF") and not .4<c/rm<.6: continue
            R=rows([d]+sorted(glob.glob(d+"-t[0-9]*")))
            if len(R)<5 or R[-1,0]<c: print(t,"no rows yet"); continue
            w,r,f,i,o,rr,ww,vv=top(R,c); dw,dr=100*(w/W-1),100*(r/rm-1); ok=abs(dw)<=2 and abs(dr)<=5
            s="NOT YET 2 % past" if o<2 else "AGREES" if ok else "DOES NOT AGREE"
            print("%s,%.3e,%.3f,%.2f,%.3e,%.3e,%.1f,%+.2f,%+.1f,%+.1f,%.1f/%.1f,%s"%(("%g"%oh)[1:],c,c/rm,w,r,f,math.sqrt(w*r)/oh,dw,dr,100*(f/rf-1),i,o,s))
            h=rr[(rr>=1.5*c)]; q=[np.interp(math.log(x),np.log(r0),w0) for x in h]; e=100*(np.interp(np.log(h),np.log(rr),ww)/q-1) if len(h) else [0]
            print("   beyond 1.5 cut radii the two curves differ by %+.2f to %+.2f %%"%(min(e),max(e)))
            if os.environ.get("WRITE"): open("../curves/half-rm-%s-28Dec.csv"%("%g"%oh)[2:],"x").write("Oh,cells,cut,r_j,We_j,v_j\n"+"".join("%g,20,%g,%.6e,%.4f,%.4f\n"%(oh,c,a,b,v) for a,b,v in zip(rr,ww,vv)))
