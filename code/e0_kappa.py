import math
def kappa(a,s,K,u,r):
    """exposure coefficient of Proposition 1: (1-rho) for two or more spares plus the all-switches-succeed term"""
    return (1-r)*(s>1)+((K+1)**s-K**s)*(r*u)**(s-1)*math.factorial(a+1)/math.factorial(a+s)
