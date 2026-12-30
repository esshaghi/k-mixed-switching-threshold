"""Figures added for LCRSE_Esshaghi_rev1: fig_subsystem_r1 (subsystem and time lines) and fig_application_r1 (pumps and power supply).
Run from this folder: python new_rev1.py"""
import sys, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt; from matplotlib.patches import Rectangle
sys.path.insert(0,"../code"); from chain_k import fk; from e15_application import f2; from scipy.optimize import brentq
plt.style.use("paper.mplstyle")
def save(f,n): f.savefig(n+".png",dpi=600); f.savefig(n+".pdf"); plt.close(f)
def subsystem():
    f=plt.figure(figsize=(6.85,2.6),layout="none"); a=f.add_axes([.005,.02,.30,.96]); a.set_xlim(0,2.05); a.set_ylim(0,2.64); a.axis("off")
    L=lambda x,y,**k:a.plot(x,y,color="k",lw=.9,marker="",ls=k.get("ls","-"),solid_capstyle="butt"); B=lambda x,y,w,h,t,ls="-":(a.add_patch(Rectangle((x,y),w,h,fill=False,lw=.9,ls=ls)),a.text(x+w/2,y+h/2,t,ha="center",va="center",fontsize=8.5))
    y1,y2,y3=2.0,1.35,.7
    for y,t in((y1,"Unit 1"),(y2,"Unit 2")): L([.18,.95],[y,y]); B(.95,y-.17,.62,.34,t); L([1.57,1.85],[y,y])
    L([.18,.42],[y3,y3]); B(.42,y3-.15,.36,.30,"Sw"); L([.78,.95],[y3,y3]); B(.95,y3-.17,.62,.34,"Spare",(0,(4,2.5))); L([1.57,1.85],[y3,y3])
    L([.18,.18],[y3,y1]); L([1.85,1.85],[y3,y1]); L([.03,.18],[y2,y2]); L([1.85,2.02],[y2,y2])
    a.text(.05,2.555,"(a)",fontsize=9); a.text(1.0,.30,"Sw: switch with reliability "+r"$\rho$",ha="center",va="center",fontsize=8)
    X1,X2,Z,D=3.,6.,4.,.55
    for i,(lab,K) in enumerate((("(b) $K=1$",1),("(c) $K=2$",2))):
        b=f.add_axes([.415,.565-.485*i,.575,.36]); s=(X2 if K==1 else X1); e=s+D+Z; b.set_xlim(0,11.6); b.set_ylim(-.15,4.); b.axis("off")
        rows=[("Unit 1",[(0,X1)]),("Unit 2",[(0,X2)]),("Spare",[(s+D,e)]),("Service",[(0,s),(s+D,e)] if K==1 else [(0,e)])]
        for j,(n,g) in enumerate(rows):
            y=3.25-j*.95; b.text(-.15,y+.25,n,ha="right",va="center",fontsize=8.5)
            for p,q in g: b.add_patch(Rectangle((p,y),q-p,.5,facecolor="0.80" if n=="Service" else "white",edgecolor="k",lw=.9))
        b.plot([s,s],[.2,4.0],color="k",lw=.6,ls=(0,(3,2)),marker=""); b.plot([s+D,s+D],[.2,4.0],color="k",lw=.6,ls=(0,(3,2)),marker="")
        b.text(s+D+.12,3.6,"switchover",fontsize=8,va="center"); b.text(-1.75,4.35,lab,fontsize=9,va="center")
        if K==1: b.text(s+D/2,-.12,"interruption",ha="center",va="center",fontsize=8)
        b.text(e+.1,.65,"failure",fontsize=8,va="center")
        if K==2: b.annotate("",(10.6,-.1),(0,-.1),arrowprops=dict(arrowstyle="-|>",lw=.7,color="k")); b.text(10.7,-.1,"time",fontsize=8,va="center",ha="left",clip_on=False)
    save(f,"fig_subsystem_r1")
def application():
    f,(a,b)=plt.subplots(1,2,figsize=(6.85,2.55)); T=np.linspace(400,17520,40)
    def crit(u,r,p):
        g=lambda x:fk(1,2,1,2,u,r,p,0.,1-x)-fk(1,2,1,1,u,r,p,0.,1-x); return 0. if g(0)<0 else brentq(g,0,1,xtol=1e-14)
    for n,l,q,c,m in(("Service water",4.20e-6,7.43e-4,"C0","o"),("Component cooling",1.77e-6,4.57e-4,"C1","s")):
        a.plot(T/1000,[100*crit(l*t,1-q,0.) for t in T],color=c,marker=m,ls="-",markevery=6,label=n); a.plot(T/1000,[100*crit(l*t,1-q,1.) for t in T],color=c,marker="",ls="--",label=n+", repair")
    a.set(xlabel="Mission time (1000 h)",ylabel="Interruption loss $1-c$ (%)",xlim=(0,17.6),ylim=(0,2.6),xticks=[0,4,8,12,16]); a.text(5.0,1.75,"$K=2$ better",fontsize=8.5,ha="center"); a.text(13.6,.22,"$K=1$ better",fontsize=8.5,ha="center"); a.legend(loc="lower center",bbox_to_anchor=(.48,1.),ncol=2,columnspacing=1.,handlelength=2.4)
    R=np.linspace(.95,1,26); k,n,u=22,28,.0512
    b.axhline(f2(k,n,0,k,u,1.),color="C0",ls="-",marker="",label="28 active")
    for (K,c),s in zip(((23,1.),(22,1.),(22,.99)),(dict(color="C1",marker="s",ls="-"),dict(color="C2",marker="^",ls="-"),dict(color="C3",marker="D",ls="-"))):
        b.plot(R,[f2(k,24,4,K,u,r,c) for r in R],markevery=5,label=f"$K={K}$"+("" if K==23 else f", $c={c:g}$"),**s)
    b.set(xlabel=r"Switch reliability $\rho$",ylabel="Unreliability",yscale="log",xlim=(.95,1),ylim=(1e-4,3e-3)); b.legend(loc="lower center",bbox_to_anchor=(.48,1.),ncol=2,columnspacing=1.,handlelength=2.4)
    a.text(.03,.92,"(a)",transform=a.transAxes); b.text(.03,.05,"(b)",transform=b.transAxes); save(f,"fig_application_r1")
if __name__=="__main__": subsystem(); application()
