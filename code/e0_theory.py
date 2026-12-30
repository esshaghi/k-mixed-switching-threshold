"""usage: e0_theory.py part  (a: CTMC checks, b: pathwise simulation, c: design-rule accuracy, d: published designs)"""
import sys, json, itertools, numpy as np
from scipy.optimize import brentq
from model import *
import math
def kappa(a,s,K,u,r): return (1-r)*(s>1)+((K+1)**s-K**s)*(r*u)**(s-1)*math.factorial(a+1)/math.factorial(a+s)
part=sys.argv[1]; T3=(.1,.4,1.); out={}
def curve(a,s,K,u,r,p,w): return np.array([F(a,s,K,u*t,r,p,w*t)[0] for t in T3])       # time enters only through lam*t and w*t
if part=="a":
    rng=np.random.default_rng(1); n=v=0
    for _ in range(1500):
        a=int(rng.integers(2,6)); s=int(rng.integers(1,5)); u=10**rng.uniform(-3,.7); r=rng.uniform(.01,1); C=[curve(a,s,k,u,r,0,0) for k in range(1,a+1)]
        for x,y in zip(C,C[1:]): n+=3; v+=int((y<x*(1-1e-12)).sum())
    out["thm1_ctmc"]=dict(comparisons=n,violations=v)
    n=v=0; gap=0
    for _ in range(1500):
        a=int(rng.integers(2,7)); K=int(rng.integers(1,a)); u=10**rng.uniform(-1,.5); r=rng.uniform(.05,1); x=10**rng.uniform(-1.5,1.5)
        d=curve(a,1,K+1,u,r,0,x*u)/curve(a,1,K,u,r,0,x*u)-1; n+=3; v+=int((d*(1 if x<1 else -1)<-1e-9).sum())
        gap=max(gap,float(abs(curve(a,1,K+1,u,r,0,u)/curve(a,1,K,u,r,0,u)-1).max()))
    out["thm2"]=dict(comparisons=n,violations=v,max_rel_gap_at_w_eq_lambda=gap)
if part=="b":
    rng=np.random.default_rng(5); n=v=0
    def life(X,Z,B,K,k,mode):
        act=sorted(X); s=0; dead=False
        while True:
            t=act.pop(0)
            while len(act)<K and s<len(Z) and not dead:
                ok=B[s]; z=Z[s]; s+=1
                if ok: act.append(t+z); act.sort(); break
                dead=mode=="switch"
            if len(act)<k: return t
    for _ in range(25000):
        a=rng.integers(2,6); s=rng.integers(1,4); k=rng.integers(1,a); fr=rng.gamma(1.5); sh=rng.choice([.7,1,2.5])
        X=fr*rng.weibull(sh,a); Z=fr*rng.weibull(sh,s); B=rng.random(s)<rng.random()
        for m in("switch","unit"):
            t=[life(X,Z,B,K,k,m) for K in range(k,a+1)]; n+=1; v+=any(y>x+1e-12 for x,y in zip(t,t[1:]))
    out["thm1_paths"]=dict(cases=n,violations=int(v))
if part=="c":
    rng=np.random.default_rng(7); E={1:[],2:[],3:[]}; lim=[]
    for _ in range(420):
        a=int(rng.integers(2,5)); s=int(rng.integers(1,4)); u=10**rng.uniform(-2,-.5); r=rng.uniform(.7,.95); k=kappa(a,s,1,u,r); w=u*rng.uniform(0,.5)*k; rule=(k*u-w)/((a+1)*(1-r))
        g=lambda p:F(a,s,2,u,r,p,w)[0]/F(a,s,1,u,r,p,w)[0]-1
        if rule<.8 and g(0)>0>g(1): E[s].append(rule/brentq(g,0,1)-1)
    out["rule_p"]={s:dict(n=len(x),median_abs=float(np.median(np.abs(x))),p90_abs=float(np.quantile(np.abs(x),.9)),worst=float(min(x)),max=float(max(x))) for s,x in E.items()}
    for a,s,K in((2,2,1),(3,2,2),(4,3,3)):
        for r in(.8,.95): lim.append(dict(nA=a,nS=s,K=K,rho=r,**{f"rule u={u}":round(kappa(a,s,K,u,r),4) for u in(.1,.02,.002)},**{f"u={u}":round(brentq(lambda x:F(a,s,K+1,u,r,0,x*u)[0]/F(a,s,K,u,r,0,x*u)[0]-1,1e-7,5),4) for u in(.1,.02,.002)}))
    out["idle_crossover"]=lim
if part=="d":
    P={"P1":{.99:((2,2,1,1,2),(1,1,1,1,1),(1,1,1,1,1),(.82814129,.848448019,.906570829,.897945262,.861447146),.999993926),
     .95:((2,2,2,1,2),(1,1,0,0,1),(1,1,2,1,2),(.822978338,.842524110,.902512354,.909323921,.866364897),.999984755),
     .9:((2,2,2,1,2),(1,1,0,0,1),(2,2,2,1,2),(.826696616,.848929360,.899529527,.910367422,.861712837),.999982423),
     .85:((2,2,2,1,2),(1,1,0,0,1),(2,2,2,1,2),(.824238953,.850146493,.904717445,.907007645,.861470988),.999979880),
     .8:((2,2,2,1,2),(1,1,0,0,1),(2,2,2,1,2),(.822164979,.844610251,.915372768,.887082137,.864750978),.999975656)},
    "P2":{.99:((2,2,1,2,1),(1,1,1,2,0),(1,1,1,1,1),(.828737567,.848144673,.929726545,.622615199,.754484453),.999984017),
     .95:((2,2,2,2,1),(1,1,0,2,0),(1,1,2,2,1),(.800727349,.871617749,.873891435,.709800144,.767530016),.999954623),
     .9:((2,2,2,2,1),(1,1,0,2,0),(2,2,2,2,1),(.828865650,.852193470,.929175170,.619923869,.745960223),.999946674),
     .85:((2,2,2,2,1),(1,1,0,2,0),(2,2,2,2,1),(.828762448,.854721516,.927755659,.622854701,.731509014),.999936758),
     .8:((2,2,2,2,1),(1,1,0,2,0),(2,2,2,2,1),(.828865650,.852193470,.929175170,.619923869,.745960223),.999917864)}}
    P["P1"][.99]=((2,2,1,1,2),(1,1,1,0,1))+P["P1"][.99][2:]
    A={(x["prob"],x["cond"]["rho"],x["cond"]["p"],x["policy"]):x for x in json.load(open("../results/rrap_A.json"))}; rows=[]
    for pr in P:
        for r,(a,s,k,rel,pub) in P[pr].items():
            u=-np.log(rel); R=lambda kk,p:1-float(system(np.array([F(x,y,z,l,r,p)[0] for x,y,z,l in zip(a,s,kk,u)]),PROB[pr]["st"])); g=lhs(pr,np.add(a,s),rel)
            rows.append(dict(prob=pr,rho=r,published=pub,same_K_p1=R(k,1),same_K_p0=R(k,0),K1_p0=R((1,)*5,0),cost=g[1],our_opt_p1=1-A[pr,r,1,"free"]["F"],our_opt_p0=1-A[pr,r,0,"mixed"]["F"]))
            print(pr,r,*("%.9f"%z for z in list(rows[-1].values())[2:]))
    u=-np.log(P["P2"][.99][3]); q=[.01*F(x,0,1,z)[0]+.99*F(x,y,1,z,1.)[0] if y else F(x,0,1,z)[0] for x,y,z in zip((2,2,1,2,1),(1,1,1,2,0),u)]
    out=dict(rows=rows,P2_99_rho_applied_once=1-float(system(np.array(q),"bridge")))
json.dump(out,open(f"../results/theory_{part}.json","w"),indent=1); print(json.dumps(out)[:1500] if part!="d" else out["P2_99_rho_applied_once"])
