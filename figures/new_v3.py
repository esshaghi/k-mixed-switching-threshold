exec(open("make_plots_v2.py").read().split("f,ax=plt.subplots")[0])
D=json.load(open("../results/pool_m.json")); f,ax=plt.subplots(1,2,figsize=(6.85,3.0),sharey=True); P,L=np.array(D["p"]),np.array(D["loss"]); lv=[.25,.35,.5,.7,1.,1.4,2.]; import matplotlib.colors as mc
for k,r in enumerate((.9,.99)):
    Z=np.array(D[str(r)]); h=ax[k].contourf(P,L,Z,levels=lv,cmap="cividis",norm=mc.LogNorm(.25,2.)); ax[k].contour(P,L,Z,levels=[.35,.5,.7],colors="white",linewidths=.6); ax[k].contour(P,L,Z,levels=[1.],colors="k",linewidths=1.8)
    x=np.linspace(0,1,200); y=(.1/3-(1-r)*x)/(1-(1-r)*x); ax[k].plot(x,np.where(y>=0,y,np.nan),color="white",ls="--",marker="",lw=1.3)
    ax[k].set(xlabel=r"Repair probability $p$",xlim=(0,1),ylim=(0,.2)); ax[k].text(.03,.92,"("+"ab"[k]+")",transform=ax[k].transAxes,color="white"); ax[k].text((.33,.5)[k],(.107,.13)[k],"$K$ = 2 better",color="white",ha="center",fontsize=9)
ax[0].text(.02,.006,"$K$ = 1",fontsize=8,color="k"); ax[1].text(.35,.010,"$K$ = 1 better",fontsize=8,color="k"); ax[0].set_ylabel(r"Interruption loss 1 $-$ $c$")
cb=f.colorbar(h,ax=ax,ticks=lv); cb.ax.set_yticklabels([f"{x:g}" for x in lv]); cb.ax.minorticks_off(); cb.set_label(r"Unreliability ratio $F_2/F_1$"); save(f,"fig_map")
D=json.load(open("../results/pool_p.json")); f,ax=plt.subplots(1,2,figsize=(6.85,2.8),sharey=True); N=7
for i,(n,l) in enumerate((("p=0, c=1","$p$ = 0, $c$ = 1"),("p=0, c=0.9","$p$ = 0, $c$ = 0.9"),("p=1, c=1","$p$ = 1, $c$ = 1"),("p=1, c=0.9","$p$ = 1, $c$ = 0.9"))):
    y=D["fixed_a4"][n]; j=int(np.argmin(y)); ax[0].plot(range(5),y,color=C[i],marker=M[i],ls=LS[i],label=l); ax[0].plot(j,y[j],marker="o",ms=11,mfc="none",mec=C[i],ls="",mew=1.1)
    z=D["pool"][n]; y=[q[0] for q in z]; j=int(np.argmin(y)); ax[1].plot(range(9),y,color=C[i],marker=M[i],ls=LS[i]); ax[1].plot(j,y[j],marker="o",ms=11,mfc="none",mec=C[i],ls="",mew=1.1)
ax[0].set(yscale="log",ylabel="System unreliability",xlabel=r"Excess threshold $K - k$",xticks=range(5)); ax[1].set(xlabel="Active spares",xticks=range(9))
for k in(0,1): ax[k].text(.92,.9,"("+"ab"[k]+")",transform=ax[k].transAxes)
f.legend(*ax[0].get_legend_handles_labels(),loc="outside upper center",ncol=4,columnspacing=1.2); save(f,"fig_pool")
