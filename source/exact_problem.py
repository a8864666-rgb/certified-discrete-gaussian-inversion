"""Standard-library exact rational seed and uniform tail helpers."""
from fractions import Fraction as Q
DMAX=Q(1,8192)
def seed(r):
    t=r/(1-r);s=1/(2*((1-r)**2/r+r*r/(1-r)))
    D=2*(1/t+t*t);c=s*2*(-1/t**2+2*t)-1
    return t,s,[[1/(1-r),Q(0)],[-c/((1-r)*D),1/D]]
def tail_bounds(K):
    k=K+1;T=k*(k+1)//2
    M=[5*4**k*(k+1)**j*DMAX**T/(1-4*2**j*DMAX**(k+1)) for j in range(3)]
    return [M[1]/DMAX,M[2]/DMAX**2+M[0]/DMAX]
