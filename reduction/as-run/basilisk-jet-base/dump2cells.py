"""dump2cells.py <case number> <out folder> <dump>...: leaves (z,r,dx,f,u_z,u_r) near the cavity, in L's cells format (same region as L/fetch.py)."""
import sys,struct,numpy as np
case,out=sys.argv[1:3]
for p in sys.argv[3:]:
    raw=open(p,'rb').read(); t,n,it,dep=struct.unpack_from('<dqii',raw); o=56; names=[]
    for _ in range(n): m=struct.unpack_from('<I',raw,o)[0]; o+=4; names.append(raw[o:o+m].decode()); o+=m
    z0,r0,_,box=struct.unpack_from('<4d',raw,o); o+=32
    a=np.frombuffer(raw,np.dtype([('fl','<u4'),('v','<f8',(n,))]),offset=o); cnt=a['v'][:,0].astype(np.int64); c=[names.index(k) for k in('f','u.x','u.y')]
    N=len(a); assert cnt[0]==N; z=np.empty(N); r=np.empty(N); d=np.empty(N); z[0],r[0],d[0]=z0,r0,box
    todo=np.array([0])
    while len(todo):                                  # one level at a time; children follow their parent in the file
        par=todo[cnt[todo]>1]; k=par+1; nxt=[]
        for iz in(0,1):
            for ir in(0,1):
                d[k]=d[par]/2; z[k]=z[par]+iz*d[k]; r[k]=r[par]+ir*d[k]; nxt.append(k); k=k+cnt[k]
        todo=np.concatenate(nxt) if len(par) else np.array([],int)
    lf=(cnt==1)&(r<.8)&(z<-.55)&(z+d>-2.3); v=a['v'][lf]
    np.save(f'{out}/{case}_{t:.9f}_{it}.npy',np.column_stack([z[lf]+d[lf]/2,r[lf]+d[lf]/2,d[lf],v[:,c[0]],v[:,c[1]],v[:,c[2]]]))
