"""usage: e10_interrupt.py a|b|c|d.  Interruption (c<1): a theorem checks, b rule accuracy, c Weibull critical c, d hold-up ratio"""
import sys,json,numpy as np; from math import factorial; from scipy.optimize import brentq; from scipy.integrate import quad
from model import F; from e0_kappa import kappa
part=sys.argv[1]; f=lambda *a,c=1.:F(*a,c=c)[0]; out={}
if part=="a":                                                                    # Theorem 1 with interruptions: chain and paths; Theorem 2(b)
    rng=np.random.default_rng(11); n=v=0; best={}
    for _ in range(1500):
        a=int(rng.integers(2,6)); s=int(rng.integers(1,5)); u=10**rng.uniform(-2.5,.6); r=rng.uniform(.05,1); c=rng.random()
        x=[f(a,s,k,u,r,0.,0.,c=c) for k in range(1,a+1)]; b=int(np.argmin(x))+1; best[b]=best.get(b,0)+1
        for y,z in zip(x[1:],x[2:]): n+=1; v+=int(z<y*(1-1e-12))
    out["chain"]=dict(comparisons=n,violations=v,best_K=best); n=v=0
    def life(X,Z,B,I,K,k):
        act=sorted(X); s=0; dead=False
        while True:
            t=act.pop(0)
            if len(act)<K and s<len(Z) and not dead:
                if B[s]:
                    if len(act)<k and not I[s]: return t                       # interruption not survived
                    act.append(t+Z[s]); act.sort()
                else: dead=True
                s+=1
            if len(act)<k: return t
    for _ in range(25000):
        a=rng.integers(3,7); s=rng.integers(1,4); k=rng.integers(1,a-1); fr=rng.gamma(1.5); sh=rng.choice([.7,1,2.5]); X=fr*rng.weibull(sh,a); Z=fr*rng.weibull(sh,s)
        B=rng.random(s)<rng.random(); I=rng.random(s)<rng.random(); t=[life(X,Z,B,I,K,k) for K in range(k+1,a+1)]; n+=len(t)-1; v+=sum(y>x+1e-12 for x,y in zip(t,t[1:]))
    out["paths"]=dict(comparisons=int(n),violations=int(v)); n=v=0
    for _ in range(1500):                                                        # sufficient condition, one spare
        a=int(rng.integers(2,6)); u=10**rng.uniform(-2.5,.6); r=rng.uniform(.05,1); w=u*10**rng.uniform(-3,1); lim=min(1.,w*(1-np.exp(-u))/(u*(1-np.exp(-w)))); c=lim*rng.choice([1.,rng.random()])
        for t in(.05,.3,.7,1.): n+=1; v+=F(a,1,2,u,r,0.,w,t=t,c=c)[0]>F(a,1,1,u,r,0.,w,t=t,c=c)[0]*(1+1e-9)
    out["thm2b"]=dict(comparisons=n,violations=int(v))
if part=="b":                                                                    # critical c for K=2 against K=1, rule vs exact
    rng=np.random.default_rng(5); E={1:[],2:[],3:[]}
    while min(map(len,E.values()))<120:
        s=int(rng.integers(1,4)); a=int(rng.integers(2,5)); u=10**rng.uniform(-2,-.5); r=rng.uniform(.7,.995); p=rng.choice([0.,rng.random()]); w=u*rng.uniform(0,.3)*(rng.random()<.5)
        k=kappa(a,s,1,u,r); q=(k*u-w)/(a+1); x=(1-r)*p; z=(q-x)/(1-x); g=lambda y:f(a,s,2,u,r,p,w,c=1-y)-f(a,s,1,u,r,p,w,c=1-y)
        if z>1e-4 and g(0)>0>g(1): E[s].append(((1-z),1-brentq(g,0,1,xtol=1e-14)))
    out={s:dict(n=len(e),max_abs_diff_c=max(abs(x-y) for x,y in e),median_abs_diff_c=float(np.median([abs(x-y) for x,y in e])),median_rel=float(np.median([abs((x-y)/(1-y)) for x,y in e])),max_rel=max(abs((x-y)/(1-y)) for x,y in e)) for s,e in E.items()}
if part=="c":                                                                    # one spare, p=0, w=0: critical c does not depend on rho
    def crit(n,b,Q):
        th=(-np.log1p(-Q))**(-1/b); G=lambda y:-np.expm1(-(y/th)**b); I=lambda h:quad(h,0,1,epsabs=1e-15,epsrel=1e-10,limit=300)[0]     # integrate over v=G(y)/Q
        inv=lambda v:th*(-np.log1p(-v))**(1/b); A1=I(lambda z:n*Q**n*z**(n-1)*G(max(0,1-inv(Q*z)))); A2=I(lambda z:n*(n-1)*Q**n*z**(n-2)*(1-z)*G(max(0,1-inv(Q*z)))); return (Q**n-A2)/(Q**n-A1)
    grid=[.01,.02,.05,.1,.15,.2,.25,.3,.4]; out={f"{n}_{b}":[crit(n,b,Q) for Q in grid] for n in(2,3) for b in(.7,1.,1.5,2.,3.)}; out["Q"]=grid
    Q=.2; u=-np.log(1-Q); g=lambda c:f(2,1,2,u,.9,0.,0.,c=c)-f(2,1,1,u,.9,0.,0.,c=c); out["check_exponential"]=[crit(2,1.,Q),brentq(g,0,1),brentq(lambda c:f(2,1,2,u,.6,0.,0.,c=c)-f(2,1,1,u,.6,0.,0.,c=c),0,1)]
if part=="d":                                                                    # hold-up time / mean switchover time needed for K=1, exponential switchover time
    for a in(2,3):
        for u in(.01,.05,.1,.2):
            for r,p in((.99,0.),(.99,1.)):
                g=lambda c:f(a,1,2,u,r,p,0.,c=c)-f(a,1,1,u,r,p,0.,c=c); x=(1-r)*p; z=(u/(a+1)-x)/(1-x)
                out[f"nA{a}_u{u}_p{p:g}"]=dict(rule=-np.log(z) if z>0 else None,exact=-np.log(1-brentq(g,0,1,xtol=1e-14)) if g(1)>0>g(0) else None)
json.dump(out,open(f"../results/interrupt_{part}.json","w"),indent=1); print(json.dumps(out)[:2600])
