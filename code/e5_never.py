# fixed number of units n: is any K>=2 with spares ever the best of all (nA,nS,K)?  p=0, any w; and smallest p for which it is
import numpy as np, sys
from model import F
rng=np.random.default_rng(int(sys.argv[1])); N=0; win=0; ex=[]; pw=[]
for _ in range(2600):
    n=int(rng.integers(3,7)); u=10**rng.uniform(-2,.5); r=1-10**rng.uniform(-3,0); w=u*10**rng.uniform(-2,1) if rng.random()<.8 else 0.
    v=[(F(a,n-a,k,u,r,0.,w)[0],a,n-a,k) for a in range(1,n+1) for k in (range(1,a+1) if a<n else (1,))]
    b1=min(x for x in v if x[3]==1); b2=min((x for x in v if x[3]>1),default=None); N+=1
    if b2 and b2[0]<b1[0]*(1-1e-10): win+=1; ex.append((b1[0]/b2[0]-1,round(u,3),round(r,4),round(w/u,3),b2[1:],b1[1:]))
print("p=0: K>=2 strictly best in",win,"of",N,sorted(ex,reverse=True)[:4])
