"""Figures 2-7 of version 4: same data and code as versions 2 and 3, lower height, saved as fig_*_v4. Run from this folder."""
import sys
H={"6.85,2.9":"6.85,2.5","6.85,3.0":"6.85,2.45","6.85,2.7":"6.85,2.35","6.85,2.6":"6.85,2.2","6.85,2.8":"6.85,2.4"}
def src(f):
    s=open(f,encoding="utf8").read()
    for a,b in H.items(): s=s.replace("figsize=("+a+")","figsize=("+b+")")
    return s.replace("xlim=(-.005,.205))","xlim=(-.005,.205),xticks=[0,.05,.1,.15,.2])")
base=src("make_plots_v2.py").replace('n+".pdf"','n+"_v4.pdf"').replace('n+".png"','n+"_v4.png"')
if "a" in sys.argv[1]: exec(base)
if "b" in sys.argv[1]: s=src("new_v3.py"); exec(base.split("f,ax=plt.subplots")[0]+"\n"+s[s.index("\n")+1:])
