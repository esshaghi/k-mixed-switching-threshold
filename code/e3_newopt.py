# independent check of the improved P1 design: feasibility + event simulation of the subsystem model, no shared code for F
import numpy as np, math
n=(2,2,2,2,4); r=(.82192331,.84685340,.89548898,.89548898,.86730603); des=((1,1),(1,1),(1,1),(1,1),(3,1)); rho=.99
v=(2,4,5,8,4);al=(2.5,1.45,.541,.541,2.1);w=(3.5,4,4,3.5,4.5)
print("V",sum(a*x*x for a,x in zip(v,n)),"C",sum(a*1e-5*(-1000/math.log(z))**1.5*(x+math.exp(x/4)) for a,z,x in zip(al,r,n)),"W",sum(a*x*math.exp(x/4) for a,x in zip(w,n)))
def cold(z): l=-math.log(z); return 1-(math.exp(-l)+rho*l*math.exp(-l))                      # 1 active + 1 cold spare, closed form
def mix(z,nA=3):                                                                              # closed form K=1, one spare, by quadrature
    l=-math.log(z); x=(np.arange(200000)+.5)/200000
    M=(1-math.exp(-l))**nA; pdf=nA*l*np.exp(-l*x)*(1-np.exp(-l*x))**(nA-1)
    return M-rho*float(np.mean(pdf*np.exp(-l*(1-x))))
q=[cold(r[0]),cold(r[1]),cold(r[2]),cold(r[3]),mix(r[4])]
F=(q[0]+q[1]-q[0]*q[1])*(q[2]*q[3]+q[4]-q[2]*q[3]*q[4]); print("F closed form %.6e  R %.9f"%(F,1-F))
