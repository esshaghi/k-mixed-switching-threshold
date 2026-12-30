"""worked example (illustrative inputs) and cost of assuming that interruptions are always survived"""
import json,numpy as np; from rrap import *
lam,T,rho,g=1e-5,1e4,.99,20.; opts={"3 active":(3,0,1),"2+1, K=1":(2,1,1),"2+1, K=2":(2,1,2),"1+2, K=1":(1,2,1)}; ex={}
for name,d,p in(("A",5.,0.),("B",8.,0.),("C",8.,.9)):
    c=1-np.exp(-g/d); ex[name]=dict(mean_switch_ms=d,p=p,c=c,F={k:F(*o,lam*T,rho,p,0.,c=c)[0] for k,o in opts.items()}); print(name,ex[name])
crit=np.log(3/(lam*T)); print("critical hold-up/mean switchover ratio",crit,"-> longest mean switchover",g/crit)
H=json.load(open("../results/rrap_A.json")); out=[]
for P in("P1","P2"):
    for r in(.8,.85,.9,.95,.99):
        d=next(x for x in H if (x["prob"],x["cond"]["rho"],x["cond"]["p"],x["policy"])==(P,r,0,"mixed")); row=dict(prob=P,rho=r,predicted=d["F"])
        for c in(.95,.9): b=solve(P,dict(rho=r,p=0.,c=c),"free"); row[str(c)]=dict(actual=evaluate(P,d,dict(rho=r,p=0.,c=c)),best=b["F"],design=b["design"])
        out.append(row); print(P,r,*["c=%s actual/pred %.2f actual/best %.2f"%(c,row[c]["actual"]/d["F"],row[c]["actual"]/row[c]["best"]) for c in("0.95","0.9")],flush=True)
json.dump(dict(example=ex,critical_ratio=crit,mismatch_c=out),open("../results/example.json","w"),indent=1)
