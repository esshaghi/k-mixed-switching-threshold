"""Published reliabilities of S-RAP (doi 10.1016/j.ress.2026.113195) against its printed K-mixed rules (Algorithm 4) and against a variant with one
further refill attempt after a switchover without an active spare (state k=0, j>0)."""
import numpy as np; from scipy.linalg import expm
def R(N,m,a,l,r,t,extra):
    b=m-a; S=(a+1)*(b+1); Q=np.zeros((S+1,S+1)); ix=lambda k,j:(a+1)*(b-j)+(a-k)
    for j in range(b+1):
        for k in range(a+1):
            n=ix(k,j); f=(k+N)*l
            if j==0: Q[n,ix(k-1,0) if k else S]+=f
            elif k>0: Q[n,ix(k,j-1)]+=f*r; Q[n,ix(k-1,j)]+=f*(1-r)
            else:
                Q[n,S]+=f*(1-r)
                if extra and a>0 and j>1: Q[n,ix(1,j-2)]+=f*r*r; Q[n,ix(0,j-1)]+=f*r*(1-r)
                else: Q[n,ix(0,j-1)]+=f*r
    np.fill_diagonal(Q,0); np.fill_diagonal(Q,-Q.sum(1)); return 1-expm(Q*t)[0,S]
if __name__=="__main__":
    pub={50:.999986,100:.998582,200:.946138,300:.717156,400:.444505,500:.227970}
    for t,x in pub.items(): print("N=7 m=8 lam=.003 rho=.97 t=%d"%t,"published %.6f"%x,*["%s %.6f (a=%d)"%((n,)+max((R(7,8,a,.003,.97,t,e),a) for a in range(8))) for n,e in(("| Algorithm 4",0),("| with extra attempt",1))])
    print("N=10 m=8 a=1 lam=.005 rho=.91 t=100 published 0.874051",*["%.6f"%R(10,8,1,.005,.91,100,e) for e in(0,1)]); print("N=10 m=8 rho=.95 published 0.892160",*["%.6f"%max(R(10,8,a,.005,.95,100,e) for a in range(8)) for e in(0,1)])
