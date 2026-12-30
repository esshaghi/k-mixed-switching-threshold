"""k-out-of-n subsystem: a active units, s cold spares, k needed, threshold K. A demand that finds fewer than k units working interrupts the service.
k=1 is the subsystem of model.py; k=N, a=N+m_a, K=N+m_a, p=1, c=1 is the K-mixed shared pool of S-RAP."""
import numpy as np
def fk(k,a,s,K,u,rho,p=0.,w=0.,c=1.,eps=1e-17):
    """unreliability by uniformization; u = unit failure rate x mission time, w = idle switch rate / unit rate"""
    st=[(i,j) for i in range(a,k-1,-1) for j in range(s+1)]; ix={x:n for n,x in enumerate(st)}; F=len(st); L=(a+w)*1.0; P=np.zeros((F+1,F+1)); P[F,F]=1
    for (i,j),n in ix.items():
        def go(x,r): P[n,ix.get(x,F) if x[0]>=k else F]+=r/L
        if j==0 or i-1>=K: go((i-1,j),i)
        elif i-1>=k: go((i,j-1),i*rho); go((i-1,j),i*(1-rho)*p); go((i-1,0),i*(1-rho)*(1-p))
        else: go((i,j-1),i*rho*c); P[n,F]+=i*(1-rho*c)/L
        if j>0 and w>0: go((i,0),w)
        P[n,n]+=1-P[n].sum()
    v=np.zeros(F+1); v[ix[a,s]]=1; q=L*u; term=np.exp(-q); tot=0.; cum=0.; n=0
    while True:
        tot+=term*v[F]; cum+=term; n+=1; term*=q/n; v=v@P
        if n>q and term<eps*max(tot,1e-300): break
    return tot
if __name__=="__main__":
    from model import F
    rng=np.random.default_rng(1); e=0
    for _ in range(300):
        a,s=rng.integers(1,6),rng.integers(0,4); K=rng.integers(1,a+1); u,r,p,c,w=rng.uniform(.01,.6),rng.uniform(.5,1),rng.uniform(),rng.uniform(),rng.uniform(0,2); x=fk(1,a,s,K,u,r,p,w,c); y=F(a,s,K,u,r,p,w*u,c=c); y=np.ravel(y)[0]; e=max(e,abs(x/y-1))
    print("k=1 vs model.py, max rel diff %.1e"%e)
    print("S-RAP Fig. 11 (rho=.91, lam t=.5):"); 
    for N,m,a,pub in((3,15,5,.999999),(10,8,1,.874051)): print(N,m,a,"ours p=1 %.6f"%(1-fk(N,N+a,m-a,N+a,.5,.91,1.)),"published",pub,"| p=0 %.6f"%(1-fk(N,N+a,m-a,N+a,.5,.91,0.)))
