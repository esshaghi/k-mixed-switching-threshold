"""recomputes the numbers quoted in the text of the manuscript"""
import json,numpy as np; from rrap import *
J=lambda n:json.load(open("../results/"+n)); A=J("rrap_A.json"); D=J("rrap_D.json"); C=J("rrap_C.json"); t=J("theory_d.json")["rows"]; c=J("theory_c.json")["rule_p"]
print("feasible n",len(feasible_n("P1")),len(feasible_n("P2")),"with nmax 8:",len(feasible_n("P1",8)),len(feasible_n("P2",8)),"| options n=6",len(list(options(6,"free"))),len(list(options(6,"mixed"))))
g=lambda X,P,r,p,pol:next(x for x in X if x["prob"]==P and x["cond"]["rho"]==r and x["cond"]["p"]==p and x["policy"]==pol)
for P in("P1","P2"):
    print(P,"gain % p=1:",[round(100*(1-g(A,P,r,1,"free")["F"]/g(A,P,r,0,"mixed")["F"]),1) for r in(.8,.85,.9,.95,.99)],"n subsystems K>1:",[sum(z[2]>1 for z in g(A,P,r,1,"free")["design"]) for r in(.8,.85,.9,.95,.99)],"max K",max(z[2] for x in A if x["prob"]==P for z in x["design"]))
    print("  free=mixed at p=0:",max(abs(g(A,P,r,0,"free")["F"]/g(A,P,r,0,"mixed")["F"]-1) for r in(.8,.85,.9,.95,.99)),"uncertainty gain %:",[round(100*(1-g(D,P,r,1,"free")["F"]/g(D,P,r,0,"mixed")["F"]),1) for r in(.8,.9,.95)],"p=0 free/mixed",[g(D,P,r,0,"free")["F"]/g(D,P,r,0,"mixed")["F"] for r in(.8,.9,.95)])
    print("  idle:",[(x["cond"]["w"],"%.3e"%x["F"],max(z[2] for z in x["design"])) for x in C if x["prob"]==P and x["policy"]=="free" and x["cond"]["w"] in(0,.4)],"K>1 anywhere",any(z[2]>1 for x in C for z in x["design"]))
print("published factors",[(x["prob"],x["rho"],round((1-x["same_K_p0"])/(1-x["published"]),2),"%.3e %.3e"%(1-x["published"],1-x["same_K_p0"]),round(x["cost"]-175,2),x["K1_p0"]>x["same_K_p0"]) for x in t])
b=g(A,"P1",.99,1,"free"); print("best P1 .99",b["design"],np.round(b["r"],4),"%.9f"%(1-b["F"]),lhs("P1",b["n"],b["r"]),"less unrel.",1-b["F"]/(1-.999993926)); print("threshold cases",sum(v["n"] for v in c.values()),c)
