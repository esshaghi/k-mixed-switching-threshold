"""finer search for Table 5 and the numbers quoted in version 2"""
import json,numpy as np; from concurrent.futures import ProcessPoolExecutor; import rrap
J=lambda n:json.load(open("../results/"+n)); H=J("rrap_H.json"); I=J("rrap_I.json")
g=lambda X,P,r,c,pol="free":next(x for x in X if x["prob"]==P and x["cond"]["rho"]==r and x["cond"]["c"]==c and x["policy"]==pol)
R=[(P,r,c) for P in("P1","P2") for r in(.9,.95,.99) for c in(.96,.9,0.)]
def job(a): x=g(H,*a); return a,rrap.solve(a[0],x["cond"],"free",m=44,keep=40)["F"]/x["F"]-1
if __name__=="__main__":
    for P in("P1","P2"):
        print(P,"first loss with K>1:",{r:round(1-max(x["cond"]["c"] for x in H if x["prob"]==P and x["cond"]["rho"]==r and x["policy"]=="free" and any(d[2]>1 for d in x["design"])),2) if any(any(d[2]>1 for d in x["design"]) for x in H if x["prob"]==P and x["cond"]["rho"]==r) else None for r in(.9,.95,.99)},
          "gain c=0",[round(100*(1-g(H,P,r,0.)["F"]/g(H,P,r,0.,"mixed")["F"]),1) for r in(.9,.95,.99)],"p=1 c=.9 rho=.9 %.4e gain %.1f"%(g(I,P,.9,.9)["F"],100*(1-g(I,P,.9,.9)["F"]/g(H,P,.9,.9,"mixed")["F"])))
    print("max K p=0:",max(d[2] for x in H for d in x["design"]),"| K=3 at p=1 for rho",sorted({x["cond"]["rho"] for x in I if any(d[2]>2 for d in x["design"])}))
    print("K>=2-only designs independent of c:",np.ptp([rrap.evaluate("P2",g(H,"P2",.99,.9),dict(rho=.99,p=0.,c=c)) for c in(0,.5,1)]))
    n=6; print("strategies n=6:",sum(min(a,2) if a<n else 1 for a in range(1,n+1)))
    b=J("interrupt_b.json"); print("cases",sum(v["n"] for v in b.values()),"max",max(v["max_abs_diff_c"] for v in b.values()),"median",max(v["median_abs_diff_c"] for v in b.values()))
    d=J("interrupt_d.json"); print("ratio error %",[round(100*(1-v["rule"]/v["exact"]),2) for k,v in d.items() if k.endswith("p0")]); e=J("example.json")["example"]; print("scrubbing gain %.1f"%(100*(1-e["C"]["F"]["2+1, K=2"]/e["B"]["F"]["2+1, K=2"])))
    with ProcessPoolExecutor(9) as ex:
        z=list(ex.map(job,R)); print("finer search, max |rel diff| over",len(z),"cases: %.1e"%max(abs(x) for _,x in z))
