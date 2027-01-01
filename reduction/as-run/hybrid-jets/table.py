"""table.py [N]: the report's rows. N radii (40) even in ln r_j from the first new row to the last, nearest stored row each, as Oh,cells,cut,tau,r_j,v_j,We_j; also written to curves/table-NAME.csv."""
import csv,glob,math,os,sys
T=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); n=int(sys.argv[1]) if len(sys.argv)>1 else 40
for f in sorted(glob.glob(T+'/curves/fig6-to-rj1-*.csv')):
    R=list(csv.DictReader(open(f))); r=[float(x['r_j']) for x in R]; a,b=math.log(r[0]),math.log(r[-1]); k=[]
    for i in range(n):
        t=a+(b-a)*i/(n-1); j=min(range(len(r)),key=lambda j: abs(math.log(r[j])-t))
        if j not in k: k.append(j)
    L=['%s,%s,%s,%.6e,%.5e,%.5g,%.5g'%(R[j]['Oh'],R[j]['cells'],R[j]['cut'],float(R[j]['tau']),r[j],float(R[j]['v_j']),float(R[j]['We_j'])) for j in k]
    open(f.replace('fig6-to-rj1-','table-'),'w').write('Oh,cells,cut,tau,r_j,v_j,We_j\n'+'\n'.join(L)+'\n'); print('\n'.join(L)); print()
