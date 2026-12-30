# design optimised for full repair (p=1), evaluated with other repair probabilities; and published K-mixed designs
import json; from rrap import *
A=json.load(open("../results/rrap_A.json")); out=[]
g=lambda P,r,p,pol: next(x for x in A if x["prob"]==P and x["cond"]["rho"]==r and x["cond"]["p"]==p and x["policy"]==pol)
for P in("P1","P2"):
  for r in(.8,.85,.9,.95,.99):
    d=g(P,r,1,"free"); m=g(P,r,0,"mixed"); d1=dict(d,design=[(a,s,1) for a,s,k in d["design"]])
    row=dict(prob=P,rho=r,predicted=d["F"],actual={str(p):evaluate(P,d,dict(rho=r,p=p)) for p in(0,.25,.5,.75)},same_n_K1=evaluate(P,d1,dict(rho=r)),mixed_opt=m["F"]); out.append(row)
    print(P,r,"pred %.3e | p=0 actual %.3e ratio %.2f | mixed opt %.3e regret %.2f | gain %.3f"%(d["F"],row["actual"]["0"],row["actual"]["0"]/d["F"],m["F"],row["actual"]["0"]/m["F"],m["F"]/d["F"]))
json.dump(out,open("../results/mismatch.json","w"),indent=1)
