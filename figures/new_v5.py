"""Reliability block diagrams of the benchmarks P1 and P2 (Fig. 4 of version 5): PDF, PNG and an editable .drawio. Run from this folder."""
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; from xml.sax.saxutils import quoteattr as Q
plt.rcParams.update({"font.family":"Times New Roman","pdf.fonttype":42}); W,H=38,24          # units: 100 = 1 inch
def shift(p,dx): return [(x+dx,y) for x,y in p]
B1={1:(120,40),2:(215,40),3:(110,108),4:(110,152),5:(225,130)}; Y=85
L1=[[(20,Y),(45,Y)],[(45,40),(45,130)],[(45,40),(101,40)],[(139,40),(196,40)],[(234,40),(285,40)],[(45,130),(70,130)],[(70,108),(70,152)],[(70,108),(91,108)],[(70,152),(91,152)],[(129,108),(150,108)],[(129,152),(150,152)],[(150,108),(150,152)],[(150,130),(206,130)],[(244,130),(285,130)],[(285,40),(285,130)],[(285,Y),(310,Y)]]
B2={1:(105,40),2:(225,40),3:(105,130),4:(225,130),5:(165,Y)}
L2=[[(20,Y),(45,Y)],[(45,40),(45,130)],[(45,40),(86,40)],[(124,40),(206,40)],[(244,40),(285,40)],[(45,130),(86,130)],[(124,130),(206,130)],[(244,130),(285,130)],[(165,40),(165,73)],[(165,97),(165,130)],[(285,40),(285,130)],[(285,Y),(310,Y)]]
D1=[(45,Y),(70,130),(150,130),(285,Y)]; D2=[(45,Y),(165,40),(165,130),(285,Y)]
f=plt.figure(figsize=(6.85,1.75)); ax=f.add_axes([0,0,1,1]); ax.set(xlim=(0,685),ylim=(175,0)); ax.axis("off"); cells=[]; n=2
def cell(style,x,y,w,h,label=""):
    global n; cells.append(f'<mxCell id="{n}" value={Q(label)} style="{style}" vertex="1" parent="1"><mxGeometry x="{x:g}" y="{y:g}" width="{w:g}" height="{h:g}" as="geometry"/></mxCell>'); n+=1
for t,B,L,D,dx in(("(a) P1",B1,L1,D1,5),("(b) P2",B2,L2,D2,350)):
    for l in L:
        (a,b),(c,d)=shift(l,dx); ax.plot((a,c),(b,d),color="k",lw=1,solid_capstyle="projecting")
        cells.append(f'<mxCell id="{n}" style="endArrow=none;html=1;strokeWidth=1;" edge="1" parent="1"><mxGeometry relative="1" as="geometry"><mxPoint x="{a}" y="{b}" as="sourcePoint"/><mxPoint x="{c}" y="{d}" as="targetPoint"/></mxGeometry></mxCell>'); n+=1
    for x,y in shift(D,dx): ax.plot(x,y,"ko",ms=3); cell("ellipse;fillColor=#000000;",x-2,y-2,4,4)
    for x in(20+dx,310+dx): ax.plot(x,Y,"o",ms=5,mfc="w",mec="k",mew=1,zorder=3); cell("ellipse;fillColor=#FFFFFF;",x-3.5,Y-3.5,7,7)
    for k,(x,y) in B.items():
        x+=dx; ax.add_patch(plt.Rectangle((x-W/2,y-H/2),W,H,fc="w",ec="k",lw=1,zorder=3)); ax.text(x,y+.5,str(k),ha="center",va="center",fontsize=10,zorder=4); cell("rounded=0;html=1;fontFamily=Times New Roman;fontSize=14;",x-W/2,y-H/2,W,H,str(k))
    ax.text(dx+5,12,t,fontsize=10,va="center"); cell("text;html=1;align=left;verticalAlign=middle;fontFamily=Times New Roman;fontSize=14;",dx+5,2,60,20,t)
f.savefig("fig_benchmarks_v4.pdf"); f.savefig("fig_benchmarks_v4.png",dpi=600)
open("fig_benchmarks_v4.drawio","w",encoding="utf8").write('<mxfile><diagram name="P1 and P2"><mxGraphModel><root><mxCell id="0"/><mxCell id="1" parent="0"/>'+"".join(cells)+'</root></mxGraphModel></diagram></mxfile>')
# check: connectivity of the drawn lines gives the structure functions of ../code/model.py
import sys,itertools,numpy as np; sys.path.insert(0,"../code"); from model import system
def on(p,l): (a,b),(c,d)=l; return min(a,c)<=p[0]<=max(a,c) and min(b,d)<=p[1]<=max(b,d)
for B,L,st in((B1,L1,"sp"),(B2,L2,"bridge")):
    for up in itertools.product((0,1),repeat=5):
        S=[L.index(next(l for l in L if (20,Y) in l))]
        for i in S:
            for j,m in enumerate(L):
                if j in S: continue
                touch=any(on(p,m) for p in L[i]) or any(on(p,L[i]) for p in m)
                near=lambda l,k:any(abs(p[0]-B[k][0])<=W/2+.1 and abs(p[1]-B[k][1])<=H/2+.1 for p in l)
                if touch or any(up[k-1] and near(L[i],k) and near(m,k) for k in B): S.append(j)
        ok=any((310,Y) in L[i] for i in S); assert ok==(system(1-np.array(up,float),st)==0),(st,up)
print("drawing agrees with the structure functions in all 2 x 32 states")
