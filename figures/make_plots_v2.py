"""Figures 2-4 from the results files (Fig. 2 from the exact model). Run from this folder."""
import sys,json,numpy as np; sys.path.insert(0,"../code")
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.optimize import brentq
from model import F
from e0_kappa import kappa
plt.style.use("paper.mplstyle"); C=['#000000','#0072B2','#D55E00','#009E73']; M="os^D"; LS=['-','--','-.',':']
def save(f,n): f.savefig(n+".pdf"); f.savefig(n+".png",dpi=600); plt.close(f)
def pstar(a,s,u,r,x):
    g=lambda p:F(a,s,2,u,r,p,x*u)[0]/F(a,s,1,u,r,p,x*u)[0]-1
    return 0. if g(0)<=0 else (np.nan if g(1)>0 else brentq(g,0,1))
f,ax=plt.subplots(1,2,figsize=(6.85,2.9)); rr=np.linspace(.7,.99,59); W=json.load(open("../results/interrupt_c.json"))
for i,u in enumerate((.05,.1,.2,.4)):
    e=[pstar(2,1,u,r,0) for r in rr]; q=u/(3*(1-rr)); ax[0].plot(rr,e,color=C[i],ls='-',marker=M[i],markevery=(3*i,12),label=rf"$\lambda T$ = {u:g}"); ax[0].plot(rr,np.where(q<=1,q,np.nan),color=C[i],ls=':',marker='',lw=1)
C5=C+['#CC79A7']; M5=M+'v'; Q=np.array(W["Q"])
for i,b in enumerate((.7,1.,1.5,2.,3.)): ax[1].plot(Q,1-np.array(W[f"2_{b}"]),color=C5[i],marker=M5[i],ls='-',label=f"shape {b:g}")
x=np.linspace(.01,.4,50); ax[1].plot(x,-np.log(1-x)/3,color=C5[1],ls=':',marker='',lw=1)
ax[0].set(xlabel=r"Switch reliability $\rho$",ylabel=r"Repair probability $p$",ylim=(0,1.02),xlim=(.7,1)); ax[1].set(xlabel="Unit unreliability over the mission",ylabel=r"Interruption loss 1 $-$ $c$",xlim=(0,.41),ylim=(0,.18))
ax[0].text(.93,.06,"(a)",transform=ax[0].transAxes); ax[1].text(.93,.06,"(b)",transform=ax[1].transAxes); ax[0].text(.715,.70,"$K$ = 2 better",fontsize=8); ax[1].text(.05,.125,"$K$ = 2 better",fontsize=8)
for k,n in((0,2),(1,3)): ax[k].legend(loc="lower center",bbox_to_anchor=(.5,1.0),ncol=n,columnspacing=1.,handlelength=1.8)
save(f,"fig_limits")
H=json.load(open("../results/rrap_H.json")); f,ax=plt.subplots(1,2,figsize=(6.85,2.7))
for k,P in enumerate(("P1","P2")):
    for i,(r,pol,l) in enumerate(((.95,"mixed",r"$\rho$ = 0.95, $K$ = 1"),(.95,"free",r"$\rho$ = 0.95, best $K$"),(.99,"mixed",r"$\rho$ = 0.99, $K$ = 1"),(.99,"free",r"$\rho$ = 0.99, best $K$"))):
        d=sorted((1-y["cond"]["c"],y["F"]*1e5) for y in H if y["prob"]==P and y["policy"]==pol and y["cond"]["rho"]==r and y["cond"]["c"]>.7); ax[k].plot(*zip(*d),color=C[i],marker=M[i],ls=LS[i],label=l)
    ax[k].set(xlabel=r"Interruption loss 1 $-$ $c$",ylim=(0,None),xlim=(-.005,.205)); ax[k].text(.93,.06,"("+"ab"[k]+")",transform=ax[k].transAxes)
ax[0].set_ylabel(r"System unreliability ($\times 10^{-5}$)"); f.legend(*ax[0].get_legend_handles_labels(),loc="outside upper center",ncol=2); save(f,"fig_interrupt")
J=json.load(open("../results/rrap_E.json")); D=json.load(open("../results/theory_d.json"))["rows"]
f,ax=plt.subplots(1,2,figsize=(6.85,2.7))
for k,P in enumerate(("P1","P2")):
    for i,(pol,p,l) in enumerate((("mixed",0,"No repair (mixed optimal)"),("free",1,"Switch always repaired"))):
        d=sorted((x["cond"]["rho"],x["F"]) for x in J if x["prob"]==P and x["policy"]==pol and x["cond"]["p"]==p); ax[k].semilogy(*zip(*d),color=C[i],marker=M[i],ls=LS[i],label=l)
    d=[x for x in D if x["prob"]==P and x["cost"]<175.0001]
    ax[k].semilogy([x["rho"] for x in d],[1-x["published"] for x in d],color=C[2],marker="^",ls="",label="Published design, repair assumed"); ax[k].semilogy([x["rho"] for x in d],[1-x["same_K_p0"] for x in d],color=C[3],marker="D",mfc="none",ls="",label="Same design, no repair")
    ax[k].set(xlabel=r"Switch reliability $\rho$",xlim=(.79,1),ylim=((3e-6,2e-4),(1e-5,1e-3))[k]); ax[k].text(.92,.9,"("+"ab"[k]+")",transform=ax[k].transAxes)
ax[0].set_ylabel("System unreliability"); f.legend(*ax[0].get_legend_handles_labels(),loc="outside upper center",ncol=2); save(f,"fig_design")
B=json.load(open("../results/rrap_B.json")); f,ax=plt.subplots(1,2,figsize=(6.85,2.6))
for k,P in enumerate(("P1","P2")):
    for i,r in enumerate((.8,.9)):
        d=sorted((x["cond"]["p"],x["F"],any(z[2]>1 for z in x["design"])) for x in B if x["prob"]==P and x["cond"]["rho"]==r)
        ax[k].plot([z[0] for z in d],[z[1]*1e5 for z in d],color=C[i],ls=LS[i],marker="",label=rf"$\rho$ = {r}")
        ax[k].plot([z[0] for z in d if not z[2]],[z[1]*1e5 for z in d if not z[2]],color=C[i],marker=M[i],mfc="w",ls=""); ax[k].plot([z[0] for z in d if z[2]],[z[1]*1e5 for z in d if z[2]],color=C[i],marker=M[i],ls="")
        print(P,r,"first p with K>1 in the optimum:",next(z[0] for z in d if z[2]))
    ax[k].set(xlabel=r"Repair probability $p$",ylim=(0,None)); ax[k].text(.03,.06,"("+"ab"[k]+")",transform=ax[k].transAxes)
ax[0].set_ylabel(r"System unreliability ($\times 10^{-5}$)"); f.legend(*ax[0].get_legend_handles_labels(),loc="outside upper center",ncol=2); save(f,"fig_repair")
