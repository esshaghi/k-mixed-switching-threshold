import numpy as np, itertools
from model import *
rng=np.random.default_rng(1)
# unified rule: F_{K+1}-F_K ~ rho (lam)^nA { [lam(1-rho)^[nS>=2] - w]/(nA+1) - [(1-rho)p]^K }  (T=1)
print("p-crossover between K=1 and K=2: exact vs rule p*=(kappa*u-w)/((nA+1)(1-rho))")
from scipy.optimize import brentq
for nA,nS in((2,1),(3,1),(2,2),(3,2)):
  for rho in(.8,.95):
    for u in(.002,.02):
      for x in(0,.05):
        k=(1-rho) if nS>1 else 1; pr=(k-x)*u/((nA+1)*(1-rho))
        g=lambda p:F(nA,nS,2,u,rho,p,x*u)[0]/F(nA,nS,1,u,rho,p,x*u)[0]-1
        try:s=brentq(g,0,1)
        except ValueError:s=float("nan")
        print((nA,nS),rho,u,"w/lam",x,"exact %.5f rule %.5f"%(s,pr))
# unmatched published values
pub={"P2,.99":((2,2,1,2,1),(1,1,1,2,0),(.82873757,.84814467,.92972655,.6226152,.75448445),.99,.99998402,(1,1,1,1,1)),
"P2,.99T6":((2,2,1,2,1),(1,1,1,2,0),(.828737567,.848144673,.929726545,.622615199,.754484453),.99,.999984017,(1,1,1,1,1)),
"P2,.95":((2,2,2,2,1),(1,1,0,2,0),(.800727349,.871617749,.873891435,.709800144,.767530016),.95,.999954623,(1,1,2,2,1))}
for nm,(a,s,r,rho,val,K0) in pub.items():
    u=-np.log(r); n=np.add(a,s); g=lhs("P2",n,r)
    print(nm,"published",val,"slacks",[round(z-y,6) for z,y in zip((110,175,200),g)])
    q1rho=[(1-rho)*F(x,0,1,z)[0]+rho*F(x,y,1,z,1.)[0] if y else F(x,0,1,z)[0] for x,y,z in zip(a,s,u)]
    print("   single rho factor however many switchings, K=1: %.9f"%(1-system(np.array(q1rho),"bridge")))
    for p in(0,1):
        b=[(1-system(np.array([F(x,y,k,z,rho,p)[0] for x,y,k,z in zip(a,s,kk,u)]),"bridge"),kk) for kk in itertools.product(*[range(1,x+1) if y else (x,) for x,y in zip(a,s)])]
        print("   p",p,"closest %.9f K %s"%min(b,key=lambda z:abs(z[0]-val)))
