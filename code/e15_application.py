"""Application with published data (new in the LCRSE rev versions).
Pumps: INL/EXT-21-65055 (2020 update of NUREG/CR-6928), Table 45, normally running motor-driven pumps, service water (SWS) and component cooling
water (CCW): mean and 5 %/95 % values of the probability of failure to start (FTS, per demand) and the rate of failure to run (FTR, 1/h).
Power supply: Tripathi et al. 2026, LCRSE 15:523-537, 22-out-of-28 and 13-out-of-16 DC modules, 6.4e-6 1/h per module, 8000 h run.
usage: e15_application.py   (about 20 s)"""
import json, numpy as np
from math import log, exp
from scipy.optimize import brentq
from chain_k import fk
def f2(k,a,s,K,u,rho,c=1.,eps=1e-17):
    """second convention of Section 3.1: a failed attempt disables only that spare and the next one is tried at once (p has no meaning, w=0)"""
    st=[(i,j) for i in range(a,k-1,-1) for j in range(s+1)]; ix={x:n for n,x in enumerate(st)}; Z=len(st); P=np.zeros((Z+1,Z+1)); P[Z,Z]=1
    for (i,j),n in ix.items():
        lost=ix[(i-1,0)] if i-1>=k else Z
        if j==0 or i-1>=K: P[n,ix[(i-1,j)] if i-1>=k else Z]+=i/a
        else:
            b=1. if i-1>=k else c
            for m in range(j): q=(1-rho)**m*rho*i/a; P[n,ix[(i,j-1-m)]]+=q*b; P[n,Z]+=q*(1-b)
            P[n,lost]+=(1-rho)**j*i/a
        P[n,n]+=1-P[n].sum()
    v=np.zeros(Z+1); v[ix[a,s]]=1; q=a*u; t=exp(-q); tot=0.; n=0
    while True:
        tot+=t*v[Z]; n+=1; t*=q/n; v=v@P
        if n>q and t<eps*max(tot,1e-300): return tot
def sim(k,a,s,K,u,rho,c,N,seed):                       # event simulation of the second convention, no shared code
    rng=np.random.default_rng(seed); X=rng.exponential(1/u,(N,a)); X.sort(1); bad=0
    for x in X[X[:,a-k]<1]:                            # without spares the life is the (a-k+1)th failure; others survive anyway if no interruption
        act=list(x); j=s; dead=False
        while True:
            t=act.pop(0)
            if t>=1: break
            if len(act)<K and j:
                if len(act)<k and rng.random()>c: dead=True; break
                while j:
                    j-=1
                    if rng.random()<rho: act.append(t+rng.exponential(1/u)); act.sort(); break
            if len(act)<k: dead=True; break
        bad+=dead
    return bad/N
if __name__=="__main__":
    out={}; print("check f2 = fk for one spare:",max(abs(f2(k,k+m,1,K,.05,.9,c)/fk(k,k+m,1,K,.05,.9,0.,0.,c)-1) for k in(1,5) for m in(1,2) for K in(k,k+1) for c in(.3,1.)))
    PUMP=dict(SWS=dict(fts=7.43e-4,lam=4.20e-6,lam5=3.09e-7,lam95=1.19e-5,fts95=2.36e-3),CCW=dict(fts=4.57e-4,lam=1.77e-6,lam5=2.86e-7,lam95=4.33e-6,fts95=1.49e-3)); R=[]
    def crit(u,r,p,a=2):                               # loss above which K=2 is better, exact
        g=lambda L:fk(1,a,1,2,u,r,p,0.,1-L)-fk(1,a,1,1,u,r,p,0.,1-L); return 0. if g(0)<0 else brentq(g,0,1,xtol=1e-14)
    for s,d in PUMP.items():
        for T in(2190.,8760.,13140.):
            u=d["lam"]*T; r=1-d["fts"]; L=crit(u,r,0.)
            R.append(dict(system=s,T=T,lamT=u,loss_rule=u/3,loss_exact=L,loss_exact_p1=crit(u,r,1.),loss_lam5=crit(d["lam5"]*T,r,0.),loss_lam95=crit(d["lam95"]*T,r,0.),ratio_rule=log(3/u),ratio_exact=-log(L),
               F3=fk(1,3,0,1,u,1.),F_K1_c1=fk(1,2,1,1,u,r,0.,0.,1.),F_K1_c0=fk(1,2,1,1,u,r,0.,0.,0.),F_K2=fk(1,2,1,2,u,r,0.,0.,1.),F_K2_p1=fk(1,2,1,2,u,r,1.,0.,1.),F_K1_c90=fk(1,2,1,1,u,r,0.,0.,.9)))
        R[-1]["T_repair_limit_rule"]=3*d["fts"]/d["lam"]; g=lambda T:fk(1,2,1,2,d["lam"]*T,1-d["fts"],1.)-fk(1,2,1,1,d["lam"]*T,1-d["fts"],1.); R[-1]["T_repair_limit_exact"]=brentq(g,1,1e4)
        R[-1]["T_repair_limit_fts95"]=3*d["fts95"]/d["lam"]
    out["pumps"]=R
    for x in R: print({k:(float("%.4g"%v) if isinstance(v,float) else v) for k,v in x.items()})
    DC=[]
    for k,n in((22,28),(13,16)):
        u=6.4e-6*8000; row=dict(k=k,n=n,lamT=u,all_active=fk(k,n,0,k,u,1.),rho={})
        for r in(.9,.95,.97,.98,.99,.995,.999,1.):
            z={f"a{a}_K{K}_c{c:g}":f2(k,a,n-a,K,u,r,c) for a in range(k,n) for K in(k,k+1) if K<=a for c in(1.,.99,.9,0.)}
            row["rho"][str(r)]=z
        h=lambda r,a:f2(k,a,n-a,k+1,u,r)-row["all_active"]
        row["breakeven_rho"]={a:(brentq(h,.01,1.,args=(a,)) if h(.01,a)>0>h(1.,a) else None) for a in range(k+1,n)}
        row["crit_loss"]={f"a{a}_rho{r}":brentq(lambda L:f2(k,a,n-a,k+1,u,r)-f2(k,a,n-a,k,u,r,1-L),0,1,xtol=1e-14) for a in range(k+1,n) for r in(.95,.99,.999)}
        DC.append(row); print(k,n,"all active %.3e"%row["all_active"],"break-even rho",row["breakeven_rho"],"\n crit loss",{a:"%.2e"%v for a,v in row["crit_loss"].items()})
        for r in row["rho"]: print("  rho",r,{q:"%.2e"%v for q,v in row["rho"][r].items() if ("K%d_c1"%(k+1) in q) or ("K%d_c0.99"%k in q) or ("K%d_c1"%k in q)})
    out["dc"]=DC; u=.0512*4                              # simulation at a longer mission, where failures are frequent enough to count
    out["sim"]=[dict(case=x,chain=f2(*x),sim=sim(*x,200000,i)) for i,x in enumerate([(13,14,2,14,u,.9,1.),(13,14,2,13,u,.9,.9),(22,24,4,23,u,.95,1.)])]
    for x in out["sim"]: x["std_err"]=(x["chain"]*(1-x["chain"])/2e5)**.5; print(x)
    json.dump(out,open("../results/application.json","w"),indent=1)
