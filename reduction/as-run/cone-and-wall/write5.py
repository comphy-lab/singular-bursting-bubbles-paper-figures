import pickle, csv, json, numpy as np
G=pickle.load(open("flow.pkl","rb")); CL={x["Oh"]:x for x in csv.DictReader(open("out/closure.csv"))}; T=[]
for tag,end in (("first",""),("same","-present-rj")):
    A=open("out/a7b-angle%s.csv"%end,"w"); L=open("out/a7b-lines%s.csv"%end,"w"); A.write("run,frame,r,r_over_rj,angle_deg\n"); L.write("run,line,r,z\n")
    for oh,g,h,a,l,prof in G:
        if g!=tag: continue
        name="first" if tag=="first" else "present-rj"
        for x in a: A.write("%s,%s,%.6g,%.6g,%.4f\n"%(oh,name,*x))
        for n,q in enumerate(l,1):
            for p in q: L.write("%s,%d,%.6f,%.6f\n"%(oh,n,*p))
        T.append((oh,name,"%.2e"%h["tau"],"%.3e"%h["r_j"],"%.1f"%max(abs(x[2]) for x in a if x[1]>=2 and x[0]<=.05),"%.3f"%max(x[0] for x in a if abs(x[2])<10)))
        if tag=="same":
            q=np.array([list(map(float,y.split()[:3])) for y in open(prof).read().split("\n")[2:] if y]); r,z=q[:,1],q[:,2]; apex=float(CL[oh]["apex_closure"]); keep=lambda i:r[i]<.07 and apex-.04<z[i]<apex+.1
            with open("out/wall-near-%s-present-rj.csv"%oh,"w") as f: f.write("z1,r1,z2,r2\n"); [f.write("%.9g,%.9g,%.9g,%.9g\n"%(z[i],r[i],z[i+1],r[i+1])) for i in range(len(r)-1) if keep(i) or keep(i+1)]
    A.close(); L.close()
with open("out/a7b-frames.csv","w") as f: f.write("run,frame,tau,r_j,largest_angle_2rj_to_0.05,within_10_degrees_up_to_r\n"); [f.write(",".join(t)+"\n") for t in T]
S=[("0.020","5 cells level 15 (two runs); 20 cells level 15; 40 cells level 16","20 cells, cut 1.16e-4","another"),("0.025","5 cells level 15 (three runs)","20 cells, cut 1.55e-4","another"),("0.027","5 cells","20 cells, cut 1.54e-4","another"),("0.028","5 cells level 15","20 cells, still running","another"),("0.030","5 cells levels 16, 17 and 18","20 cells, cut 1.83e-4","another"),("0.035","10 cells level 15","20 cells, cut 6e-5","another"),("0.040","10 cells level 16 (two runs)","20 cells, cut 6e-5","another"),("0.045","10 cells level 15","10 cells, cut 6e-5","same")]
with open("out/fig4c-collapses.csv","w") as f: f.write("Oh,circle_basilisk,diamond_hybrid,collapse_of_the_circle\n"); [f.write(",".join('"%s"'%x if "," in x else x for x in s)+"\n") for s in S]
