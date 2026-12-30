"""usage: e2_rrap.py group ; groups A rho sweep, B repair sweep, C idle sweep, D uncertainty, E fine rho sweep, H interruption (p=0), I interruption (p=1)"""
import os; os.environ.setdefault("OMP_NUM_THREADS","1")
import sys, json, numpy as np
from concurrent.futures import ProcessPoolExecutor
import rrap
RH=(.8,.85,.9,.95,.99)
CC=(1.,.99,.98,.96,.94,.92,.9,.8,.6,.4,.2,0.)
G=dict(H=[(P,dict(rho=r,p=0,c=c),pol) for P in('P1','P2') for r in(.9,.95,.99) for c in CC for pol in('mixed','free')],
 I=[(P,dict(rho=r,p=1,c=c),'free') for P in('P1','P2') for r in(.8,.9,.95,.99) for c in(1.,.95,.9,.5,0.)],
 E=[(P,dict(rho=round(r,3),p=p),pol) for P in('P1','P2') for r in [.8+.02*i for i in range(10)]+[.99] for p,pol in((0,'mixed'),(1,'free'))],
 A=[(P,dict(rho=r,p=p),pol) for P in("P1","P2") for r in RH for p in(0,1) for pol in("mixed","free")],
 B=[(P,dict(rho=r,p=round(p,2)),"free") for P in("P1","P2") for r in(.8,.9) for p in np.arange(0,1.01,.05)],
 C=[(P,dict(rho=.95,p=0,w=w),pol) for P in("P1","P2") for w in(0,.01,.02,.05,.1,.2,.4) for pol in("mixed","free")],
 D=[(P,dict(rho=r,p=p,sigma=.3,delta=.05),pol) for P in("P1","P2") for r in(.8,.9,.95) for p in(0,1) for pol in("mixed","free")])
def job(a):                                                  # one condition: tables shared by both problems; saved at once
    g,c,pol,probs=a; f=f"../results/parts/{g}_"+"_".join(f"{k}{v:g}" for k,v in c.items())+f"_{pol}.json"
    if os.path.exists(f): return json.load(open(f))
    if "sigma" in c: rrap.GU=np.linspace(np.log(3e-3),np.log(1.),70)
    T=rrap.envelope(c,pol); R=[dict(prob=P,cond=c,policy=pol,**rrap.solve(P,c,pol,T=T)) for P in probs]
    json.dump(R,open(f+".tmp","w")); os.replace(f+".tmp",f); return json.load(open(f))
if __name__=="__main__":
    g=sys.argv[1]; n=int(sys.argv[2]); os.makedirs("../results/parts",exist_ok=True)
    J=[(g,{k:float(v) for k,v in c.items()},pol,("P1","P2")) for P,c,pol in G[g] if P=="P1"]
    with ProcessPoolExecutor(n) as ex: R=sorted(sum(ex.map(job,J),[]),key=lambda x:x["prob"])
    json.dump(R,open(f"../results/rrap_{g}.json","w"),indent=1)
    for x in R: print(x["prob"],x["cond"],x["policy"],"F=%.4e"%x["F"],"spl %.0e"%abs(x["F_spline"]/x["F"]-1),[ "%d+%d/K%d"%tuple(d) for d in x["design"]])
