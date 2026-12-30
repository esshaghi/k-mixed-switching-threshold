"""k-out-of-n subsystems and shared spare pools (N required units = k).  python e13_pool.py t|r|p|m"""
import sys,json,numpy as np; from math import factorial as f; from chain_k import fk; from scipy.optimize import brentq
part=sys.argv[1]; rng=np.random.default_rng(13); out={}
def kappa(k,a,s,K,u,r): m=a-k+1; return 1. if s==1 else 1-r+((K+1)**s-K**s)*(r*u)**(s-1)*f(m+1)/f(m+s)
if part=="t":     # Theorem 1 for k>1 with the exact chain
    n=v=nb=vb=0
    for _ in range(1500):
        k=int(rng.integers(2,9)); a=k+int(rng.integers(1,5)); s=int(rng.integers(1,5)); u=np.exp(rng.uniform(np.log(.01),np.log(.6))); r=rng.uniform(.5,1); c=rng.uniform()
        g=[fk(k,a,s,K,u,r,0.,0.,c) for K in range(k,a+1)]
        for x,y in zip(g[1:],g[2:]): n+=1; v+=y<x*(1-1e-10)
        g1=fk(k,a,s,k,u,r,0.,0.,1.); nb+=1; vb+=g[1]<g1*(1-1e-10)
    out=dict(comparisons_a=n,violations_a=int(v),comparisons_b=nb,violations_b=int(vb))
if part=="r":     # critical c: rule with n_A replaced by n_A-k+1
    for s in(1,2,3):
        d=[]; tried=0
        while len(d)<150 and tried<4000:
            tried+=1; k=int(rng.integers(2,9)); a=k+int(rng.integers(1,4)); u=np.exp(rng.uniform(np.log(.05),np.log(1.)))/k; r=rng.uniform(.7,.999); p=rng.uniform(0,1)*(rng.random()<.5); m=a-k+1
            g=lambda c:fk(k,a,s,k+1,u,r,p,0.,c)-fk(k,a,s,k,u,r,p,0.,c)
            if g(0.)*g(1.)>=0: continue
            c=brentq(g,0,1,xtol=1e-10); x=(1-r)*p; h=(1-kappa(k,a,s,k,u,r)*u/(m+1))/(1-x); d.append((k*u,abs(h-c)))
        d=np.array(d); out[s]=dict(n=len(d),median=float(np.median(d[:,1])),max=float(d[:,1].max()),max_kuT_below_03=float(d[d[:,0]<.3,1].max()))
if part=="p":     # shared pool, setting of the mission-time experiment of S-RAP: N=7, 8 spares, lam=.003/h, T=100 h, rho=.97
    N,M,u,r=7,8,.3,.97; C={"p=1, c=1":(1.,1.),"p=1, c=0.9":(1.,.9),"p=0, c=1":(0.,1.),"p=0, c=0.9":(0.,.9)}
    out=dict(setting=dict(N=N,spares=M,u=u,rho=r),fixed_a4={n:[fk(N,N+4,4,K,u,r,p,0.,c) for K in range(N,N+5)] for n,(p,c) in C.items()},best={},best_mixed={},pool={})
    for n,(p,c) in C.items():
        z=[(fk(N,N+a,M-a,K,u,r,p,0.,c),a,K-N) for a in range(M+1) for K in range(N,N+a+1) if a<M or K==N]; out["best"][n]=min(z); out["best_mixed"][n]=min(x for x in z if x[2]==0); out["pool"][n]=[min((x for x in z if x[1]==a),default=None) for a in range(M+1)]
if part=="m":     # map of F2/F1 over repair probability and interruption loss
    from model import F
    P=np.linspace(0,1,81); L=np.linspace(0,.2,81); pp,ll=np.meshgrid(P,L)
    for r in(.9,.99): o=np.ones(pp.size); out[str(r)]=(F(2,1,2,.1*o,r,pp.ravel(),0.,c=1-ll.ravel())/F(2,1,1,.1*o,r,pp.ravel(),0.,c=1-ll.ravel())).reshape(pp.shape).tolist()
    out["p"]=P.tolist(); out["loss"]=L.tolist()
json.dump(out,open(f"../results/pool_{part}.json","w"),default=float)
if part=="m": print({r:(np.min(out[r]),np.max(out[r]),out[r][0][0],out[r][-1][0],out[r][0][-1],out[r][-1][-1]) for r in("0.9","0.99")})
else: print(json.dumps(out,default=float)[:2600])
