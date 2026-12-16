"""A specified dyadic interval graph and exact width/range certificate.
The certified precision is for one normalized map evaluation, not Arb's graph.
Rational seed preparation, tail planning and logarithmic reconstruction are separate.
"""
from fractions import Fraction as Q
from pathlib import Path
import json
from original_cover import I, DMAX
from exact_problem import seed, tail_bounds

P0=64
def ceilq(x):return -((-x.numerator)//x.denominator)
def rounded(x,p):
    scale=1<<p
    return I(Q((x.lo*scale).__floor__(),scale),Q((x.hi*scale).__ceil__(),scale))

class Node:
    """Reference ranges rounded to p bits, plus universal width coefficient."""
    p=P0
    def __init__(self,x,k=0):self.x=I.cast(x);self.k=int(k)
    @classmethod
    def cast(cls,x):return x if isinstance(x,cls) else cls(x)
    @classmethod
    def inp(cls,x,clip=None):
        # A point converted outward at any p>=P0 has width <=q.
        e=Q(1,1<<cls.p);x=I.cast(x).inflate(e)
        if clip:x=I(max(x.lo,clip[0]),min(x.hi,clip[1]))
        return cls(rounded(x,cls.p),1)
    def __add__(self,y):
        y=self.cast(y);return Node(self.x+y.x,self.k+y.k)
    __radd__=__add__
    def __neg__(self):return Node(-self.x,self.k)
    def __sub__(self,y):return self+-self.cast(y)
    def __rsub__(self,y):return self.cast(y)+-self
    def __mul__(self,y):
        y=self.cast(y)
        k=ceilq(y.x.absmax()*self.k+self.x.absmax()*y.k)+2
        return Node(rounded(self.x*y.x,self.p),k)
    __rmul__=__mul__
    def __truediv__(self,y):
        y=self.cast(y);assert y.x.lo>0 or y.x.hi<0
        low=min(abs(y.x.lo),abs(y.x.hi))
        k=ceilq(Q(self.k)/low+self.x.absmax()*y.k/low**2)+2
        return Node(rounded(self.x/y.x,self.p),k)
    def __rtruediv__(self,y):return self.cast(y)/self
    def __pow__(self,n):
        if n<0:return (1/self)**(-n)
        out=Node(1);base=self
        while n:
            if n&1:out=out*base
            n//=2
            if n:base=base*base
        return out

def graph(r,d,u,v,t0,s0,Y,K):
    t=t0+d*u;s=s0+d*v
    h1=(1-r)*u
    h2=u*(2*s0*(-1/(t*t0)+t+t0)-1)+v*2*(1/t+t*t)
    for k in range(1,K+1):
        T=k*(k+1)//2
        for n in (-k,k+1):
            z=t**n*d**(T-1)*s**T
            h1+=(n-r)*z;h2-=z
            if k>=2:h2+=n*(n-1)*t**n*d**(T-2)*s**T
    return [u-Y[0][0]*h1-Y[0][1]*h2,v-Y[1][0]*h1-Y[1][1]*h2]

def seeds(r):
    t=r/(1-r);s=1/(2*((1-r)**2/r+r*r/(1-r)))
    D=2*(1/t+t*t);c=s*2*(-1/t**2+2*t)-1
    return t,s,[[1/(1-r),I(0)],[-c/((1-r)*D),1/D]]

def tail_plan(bits):
    # Safe suprema from a coarse r interval; only for tail planning.
    _,_,Y=seeds(I(Q(1,4),Q(3,4)))
    tau=Q(1,1<<(bits+12));K=1
    while True:
        B=tail_bounds(K)
        E=[sum(Y[i][j].absmax()*B[j] for j in range(2)) for i in range(2)]
        if max(E[0],E[1]/8)<=tau/4:return K,B
        K+=1

def certify(bits,N=256):
    K,B=tail_plan(bits);rows=[]
    for i in range(N):
        r=I(Q(1,4)+Q(i,2*N),Q(1,4)+Q(i+1,2*N))
        t,s,Y=seeds(r)
        out=graph(Node.inp(r),Node.inp(I(0,DMAX),(Q(0),DMAX)),
                  Node.inp(I(-32,32),(Q(-32),Q(32))),
                  Node.inp(I(-256,256),(Q(-256),Q(256))),
                  Node.inp(t),Node.inp(s),[[Node.inp(y) for y in row] for row in Y],K)
        c=max(out[0].k,(out[1].k+7)//8)
        rows.append({'cell':i,'first_width_coefficient':out[0].k,
                     'second_width_coefficient':out[1].k,'weighted_coefficient':c})
    C=max(row['weighted_coefficient'] for row in rows)
    guard=(C-1).bit_length()+12
    p=max(P0,bits+guard)
    assert Q(C,1<<p)<=Q(1,1<<(bits+12))
    return {'bits':bits,'pairs':K,'weighted_width_coefficient':C,
            'map_working_bits':p,'map_guard_bits':p-bits,
            'tail_bounds':list(map(str,B)),'cells':rows}

def fixed_eval(r,d,u,v,K,p):
    """Executable same graph at grid spacing 2^-p; returns finite-sum intervals."""
    class Grid:
        def __init__(self,x):self.x=rounded(I.cast(x),p)
        @classmethod
        def cast(cls,x):return x if isinstance(x,cls) else cls(x)
        def __add__(self,y):return Grid(self.x+self.cast(y).x)
        __radd__=__add__
        def __neg__(self):return Grid(-self.x)
        def __sub__(self,y):return self+-self.cast(y)
        def __rsub__(self,y):return self.cast(y)+-self
        def __mul__(self,y):return Grid(self.x*self.cast(y).x)
        __rmul__=__mul__
        def __truediv__(self,y):return Grid(self.x/self.cast(y).x)
        def __rtruediv__(self,y):return self.cast(y)/self
        def __pow__(self,n):
            if n<0:return (1/self)**(-n)
            out=Grid(1);base=self
            while n:
                if n&1:out=out*base
                n//=2
                if n:base=base*base
            return out
    t,s,Y=seed(r)
    args=[Grid(x) for x in (r,d,u,v,t,s)]
    return [z.x for z in graph(*args,[[Grid(y) for y in row] for row in Y],K)]

def main():
    rows=[]
    for b in (64,128,256,512,1024):
        row=certify(b);rows.append(row)
        print(json.dumps({k:v for k,v in row.items() if k not in ('cells','tail_bounds')}),flush=True)
    path=Path(__file__).resolve().parents[1]/'results/map_precision.json'
    path.write_text(json.dumps({'scope':'finite normalized map only; exact seed preparation excluded',
                               'reference_bits':P0,'results':rows},indent=2))

if __name__=='__main__':main()
