"""Explicit switch repair (exponential, rate mu): longest mean repair time for which K=2 beats K=1, rule vs exact chain."""
import numpy as np, json
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.integrate import quad
def Fx(nA,K,u,r,m):                                    # one spare, w=0, mission time 1; states (a, s, switch up?)
    S=[(a,s,z) for a in range(1,nA+1) for s in(0,1) for z in(1,0) if s or z]; ix={x:i for i,x in enumerate(S)}; n=len(S); Q=np.zeros((n+1,n+1))
    g=lambda a,s,z: ix[(a,s,z if s else 1)] if a else n
    for (a,s,z),i in ix.items():
        f=a*u
        if s and a-1<K and z: Q[i,g(a,0,1)]+=f*r; Q[i,g(a-1,1,0)]+=f*(1-r)
        else: Q[i,g(a-1,s,z)]+=f                       # no demand, no spare, or the switch is still under repair
        if s and not z: Q[i,g(a,1,1)]+=m
    Q-=np.diag(Q.sum(1)); return expm(Q)[ix[(nA,1,1)],n]
def p_of(m,nA): return 1-quad(lambda y:nA*(1-y)**(nA-1)*np.exp(-m*y),0,1,epsabs=1e-12)[0]
out=[]
for nA in(2,3):
    for u in(.05,.1,.2):
        for r in(.8,.9,.95):
            ps=u/((nA+1)*(1-r)); g=lambda x:Fx(nA,2,u,r,1/x)/Fx(nA,1,u,r,1/x)-1
            rule=1/brentq(lambda m:p_of(m,nA)-ps,1e-6,1e5) if ps<1 else None
            ex=brentq(g,1e-3,1e3) if g(1e-3)<0<g(1e3) else None
            out.append(dict(nA=nA,lamT=u,rho=r,p_star=ps,mttr_rule=rule,mttr_exact=ex)); print(out[-1])
print("K=1 unaffected by repair:",Fx(2,1,.2,.9,.01),Fx(2,1,.2,.9,1e3))
json.dump(out,open("../results/repair_time.json","w"),indent=1)
