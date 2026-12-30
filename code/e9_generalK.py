"""Eq. (8) for K >= 2: value of p at which F_{K+1} = F_K, rule versus exact"""
from scipy.optimize import brentq; from model import F; from e0_kappa import kappa
for a,s,K,r in((3,1,2,.6),(3,1,2,.8),(4,1,3,.6),(3,2,2,.7),(4,2,3,.6)):
    row=[]
    for u in(.1,.02,.004):
        g=lambda p:F(a,s,K+1,u,r,p,0.)[0]/F(a,s,K,u,r,p,0.)[0]-1; q=(kappa(a,s,K,u,r)*u/(a+1))**(1/K)/(1-r)
        row.append(f"u={u}: rule {q:.4f} exact "+(f"{brentq(g,0,1):.4f}" if g(0)>0>g(1) else "none"))
    print(a,s,K,r,row)
