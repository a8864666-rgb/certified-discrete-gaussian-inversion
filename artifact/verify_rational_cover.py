"""Independent exact-rational interval verification of the global cover.

Python standard library only. No FLINT, floating-point bounds, prior root box,
or saved certificate is used as a premise. See manuscript Appendix A.
"""
from fractions import Fraction as Q
from pathlib import Path
import json


class I:
    def __init__(self,lo,hi=None):
        self.lo=Q(lo); self.hi=Q(lo if hi is None else hi)
        assert self.lo <= self.hi
    @staticmethod
    def cast(x): return x if isinstance(x,I) else I(x)
    def __add__(self,x):
        x=self.cast(x);return I(self.lo+x.lo,self.hi+x.hi)
    __radd__=__add__
    def __neg__(self):return I(-self.hi,-self.lo)
    def __sub__(self,x):return self+-self.cast(x)
    def __rsub__(self,x):return self.cast(x)+-self
    def __mul__(self,x):
        x=self.cast(x)
        p=[self.lo*x.lo,self.lo*x.hi,self.hi*x.lo,self.hi*x.hi]
        return I(min(p),max(p))
    __rmul__=__mul__
    def reciprocal(self):
        assert self.lo>0 or self.hi<0
        return I(1/self.hi,1/self.lo)
    def __truediv__(self,x):return self*self.cast(x).reciprocal()
    def __rtruediv__(self,x):return self.cast(x)*self.reciprocal()
    def __pow__(self,n):
        assert isinstance(n,int)
        if n<0:return self.reciprocal()**(-n)
        if n==0:return I(1)
        if n%2:return I(self.lo**n,self.hi**n)
        if self.lo<=0<=self.hi:return I(0,max(self.lo**n,self.hi**n))
        return I(min(self.lo**n,self.hi**n),max(self.lo**n,self.hi**n))
    def absmax(self):return max(abs(self.lo),abs(self.hi))
    def inflate(self,e):return self+I(-e,e)


DMAX=Q(1,8192)


def cell(i,N=256):
    lo=Q(1,4)+Q(i,2*N);hi=Q(1,4)+Q(i+1,2*N)
    r=I(lo,hi);delta=I(0,DMAX)
    t0=r/(1-r);s0=1/(2*((1-r)**2/r+r**2/(1-r)))
    D=2*(1/t0+t0**2);c=s0*2*(-1/t0**2+2*t0)-1
    Y=[[1/(1-r),I(0)],[-c/((1-r)*D),1/D]]
    t=t0+I(-32*DMAX,32*DMAX);s=s0+I(-256*DMAX,256*DMAX)
    assert t.lo>Q(1,4) and t.hi<4 and s.lo>Q(1,8) and s.hi<1
    # First omitted pair is k=4 (T=10); derivative majorants j=0,...,4.
    M=[5*4**4*5**j*DMAX**10/(1-4*2**j*DMAX**5) for j in range(5)]
    h=[I(0),I(0)]
    J=[[1-r,I(0)],[I(-1),I(0)]]
    for k in range(1,4):
        T=k*(k+1)//2
        for n in (-k,k+1):
            z=t0**n*delta**(T-1)*s0**T
            h[0]+=(n-r)*z;h[1]-=z
            if k>=2:h[1]+=n*(n-1)*t0**n*delta**(T-2)*s0**T
            z=t**n;cc=n*(n-1)
            J[0][0]+=(n-r)*n*t**(n-1)*delta**T*s**T
            J[0][1]+=(n-r)*T*z*delta**T*s**(T-1)
            J[1][0]+=n*t**(n-1)*(cc-delta)*delta**(T-1)*s**T
            J[1][1]+=T*z*(cc-delta)*delta**(T-1)*s**(T-1)
    h=[h[0].inflate(M[1]/DMAX),h[1].inflate(M[2]/DMAX**2+M[0]/DMAX)]
    tails=[[4*M[2],8*M[3]],[4*(M[3]/DMAX+M[1]),8*(M[4]/DMAX+M[2])]]
    J=[[J[ii][jj].inflate(tails[ii][jj]) for jj in range(2)] for ii in range(2)]
    z=[sum(Y[ii][j]*h[j] for j in range(2)) for ii in range(2)]
    A=max(z[0].absmax(),z[1].absmax()/8)
    E=[[int(ii==jj)-sum(Y[ii][k]*J[k][jj] for k in range(2)) for jj in range(2)] for ii in range(2)]
    B=max(E[0][0].absmax()+8*E[0][1].absmax(),E[1][0].absmax()/8+E[1][1].absmax())
    assert A<10 and B<Q(1,16)
    # Compress only the report: exact upward rounding to a dyadic rational.
    def up(x):
        scale=2**48
        return Q((x.numerator*scale+x.denominator-1)//x.denominator,scale)
    aa,bb=up(A),up(B)
    assert A<=aa<10 and B<=bb<Q(1,16)
    return dict(r_lo=str(lo),r_hi=str(hi),A_upper=str(aa),B_upper=str(bb),passes=True)


def main():
    rows=[cell(i) for i in range(256)]
    assert rows[0]['r_lo']=='1/4' and rows[-1]['r_hi']=='3/4'
    assert all(rows[i]['r_hi']==rows[i+1]['r_lo'] for i in range(255))
    result=dict(arithmetic='exact rational endpoints; stdlib fractions.Fraction',
                cells=256,delta_interval=['0',str(DMAX)],pairs=3,
                A_upper=str(max(Q(x['A_upper']) for x in rows)),
                B_upper=str(max(Q(x['B_upper']) for x in rows)),
                all_pass=True,cover=rows)
    Path(__file__).with_name('rational_cover.json').write_text(json.dumps(result,indent=2))
    print(json.dumps({k:v for k,v in result.items() if k!='cover'},indent=2))


if __name__=='__main__':main()
