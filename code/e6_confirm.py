import json,sys; from concurrent.futures import ProcessPoolExecutor; import rrap,numpy as np
def job(i):
    if i<20:
        A=json.load(open("../results/rrap_A.json")); x=[a for a in A if a["cond"]["p"]==1 or a["policy"]=="mixed"]; x=[a for a in x if not(a["cond"]["p"]==1 and a["policy"]=="mixed")][i]; m,k=44,40
    else:
        rrap.GU=np.linspace(np.log(3e-3),0,70); x=[a for a in json.load(open("../results/rrap_D.json")) if a["prob"]=="P2" and a["cond"]["rho"]==.95 and a["policy"]=="free" and a["cond"]["p"]==1][0]; m,k=36,40
    b=rrap.solve(x["prob"],x["cond"],x["policy"],m=m,keep=k); return x["prob"],x["cond"],b["F"]/x["F"]-1,b["n"],x["n"]
if __name__=="__main__":
    with ProcessPoolExecutor(9) as ex:
        for r in ex.map(job,range(21)): print(r[0],r[1],"rel diff %.1e"%r[2],"" if abs(r[2])<1e-6 else (r[3],r[4]))
