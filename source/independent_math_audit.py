"""Independent rational interval + automatic differentiation audit.
Does not import the original interval class or its hand-written derivatives.
"""
from fractions import Fraction as F
from pathlib import Path
import json

class R:
    def __init__(self,a,b=None):self.a=F(a);self.b=F(a if b is None else b);assert self.a<=self.b
    @staticmethod
    def c(x):return x if isinstance(x,R) else R(x)
    def __add__(self,x):
        if hasattr(x,'g'):return NotImplemented
        y=self.c(x);return R(self.a+y.a,self.b+y.b)
    __radd__=__add__
    def __neg__(self):return R(-self.b,-self.a)
    def __sub__(self,x):
        if hasattr(x,'g'):return NotImplemented
        return self+-self.c(x)
    def __rsub__(self,x):return self.c(x)+-self
    def __mul__(self,x):
        if hasattr(x,'g'):return NotImplemented
        y=self.c(x);v=(self.a*y.a,self.a*y.b,self.b*y.a,self.b*y.b);return R(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,x):
        if hasattr(x,'g'):return NotImplemented
        y=self.c(x);assert y.a>0 or y.b<0;return self*R(1/y.b,1/y.a)
    def __rtruediv__(self,x):return self.c(x)/self
    def __pow__(self,n):
        if n<0:return (1/self)**(-n)
        if n==0:return R(1)
        if n%2:return R(self.a**n,self.b**n)
        return R(0 if self.a<=0<=self.b else min(self.a**n,self.b**n),max(self.a**n,self.b**n))
    def norm(self):return max(abs(self.a),abs(self.b))
    def inflate(self,e):return self+R(-e,e)

class AD:
    def __init__(self,x,g=None):self.x=R.c(x);self.g=list(g) if g is not None else [R(0) for _ in range(4)]
    @staticmethod
    def c(x):return x if isinstance(x,AD) else AD(x)
    @staticmethod
    def variable(x,i):
        g=[R(0) for _ in range(4)];g[i]=R(1);return AD(x,g)
    def __add__(self,y):
        y=self.c(y);return AD(self.x+y.x,[a+b for a,b in zip(self.g,y.g)])
    __radd__=__add__
    def __neg__(self):return AD(-self.x,[-x for x in self.g])
    def __sub__(self,y):return self+-self.c(y)
    def __rsub__(self,y):return self.c(y)+-self
    def __mul__(self,y):
        y=self.c(y);return AD(self.x*y.x,[a*y.x+self.x*b for a,b in zip(self.g,y.g)])
    __rmul__=__mul__
    def __pow__(self,n):
        if n==0:return AD(1)
        return AD(self.x**n,[n*self.x**(n-1)*a for a in self.g])
    def __truediv__(self,y):return self*self.c(y)**(-1)
    def __rtruediv__(self,y):return self.c(y)/self

def cell(i,N=256):
    dmax=F(1,8192)
    rr=R(F(1,4)+F(i,2*N),F(1,4)+F(i+1,2*N))
    # Alternative, algebraically equivalent seed expression.
    t0=rr/(1-rr);s0=rr*(1-rr)/(2-6*rr*(1-rr))
    t=AD.variable(t0+R(-32*dmax,32*dmax),0)
    s=AD.variable(s0+R(-256*dmax,256*dmax),1)
    d=AD.variable(R(0,dmax),2);r=AD.variable(rr,3)
    f=[-r+(1-r)*t,-1-t];Z=AD(1)+t
    for k in range(1,4):
        for n in (-k,k+1):
            T=n*(n-1)//2;tn=t**n
            w=tn*d**T*s**T
            f[0]+=(n-r)*w
            f[1]+=n*(n-1)*tn*d**(T-1)*s**T-w
            Z+=w
    M=[5*4**4*5**j*dmax**10/(1-4*2**j*dmax**5) for j in range(5)]
    jt=[[4*M[2],8*M[3]],[4*(M[3]/dmax+M[1]),8*(M[4]/dmax+M[2])]]
    J=[[f[i].g[j].inflate(jt[i][j]) for j in range(2)] for i in range(2)]
    fd=[f[0].g[2].inflate(M[3]/dmax),f[1].g[2].inflate(M[4]/dmax**2+M[2]/dmax)]
    det=J[0][0]*J[1][1]-J[0][1]*J[1][0];assert det.a>0
    inv=[[J[1][1]/det,-J[0][1]/det],[-J[1][0]/det,J[0][0]/det]]
    td,sd=[-sum(inv[i][j]*fd[j] for j in range(2)) for i in range(2)]
    zz=Z.x.inflate(M[0]);tr,sr=inv[0][0]*zz,inv[1][0]*zz
    bounds={'t_delta':td.norm(),'s_delta':sd.norm(),'eta_delta':(td/t.x).norm(),
       'm_delta_remainder':(sd/(2*s.x)).norm(),
       'beta_delta_remainder':(-sd/(2*s.x)+td/t.x).norm(),
       't_r':tr.norm(),'s_r':sr.norm(),'eta_r':(tr/t.x).norm(),
       'm_r':(sr/(2*s.x)).norm(),'beta_r':(-sr/(2*s.x)+tr/t.x).norm()}
    return bounds

def primitive_checks():
    count=0
    values=[F(i,4) for i in range(-8,9)]
    for a,b in [(-2,-1),(-1,1),(0,2),(1,3)]:
        x=R(a,b)
        for power in (0,1,2,3,4,-1,-2):
            if power<0 and a<=0<=b:continue
            y=x**power
            for z in values:
                if a<=z<=b:
                    assert y.a<=z**power<=y.b;count+=1
    return count

def main():
    checks=primitive_checks();rows=[cell(i) for i in range(256)]
    maxima={k:max(row[k] for row in rows) for k in rows[0]}
    claimed={'t_delta':12,'s_delta':2,'eta_delta':4,'m_delta_remainder':4,
             'beta_delta_remainder':8,'t_r':17,'s_r':2,'eta_r':6,'m_r':5,'beta_r':11}
    assert all(maxima[k]<=claimed[k] for k in claimed)
    out={'arithmetic':'independently implemented rational intervals and four-variable forward AD',
         'cells':256,'primitive_point_checks':checks,'all_original_integer_bounds_confirmed':True,
         'independent_maxima':{k:str(v) for k,v in maxima.items()},
         'claimed_bounds':claimed}
    (Path(__file__).resolve().parents[1]/'audit_results/independent_sensitivity.json').write_text(json.dumps(out,indent=2))
    print(json.dumps({'cells':256,'all_ten_bounds_confirmed':True,'primitive_checks':checks}),flush=True)
if __name__=='__main__':main()
