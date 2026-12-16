"""Application observables with explicit infinite-lattice moment/entropy tails."""
from fractions import Fraction as Q
from flint import arb,ctx

def a(x):return x if isinstance(x,arb) else arb(str(x))
def inflate(x,e):return x+arb(0,a(e).abs_upper())
def dump(x):return x.str(ctx.prec*30103//100000+20,more=True)
def ends(x):return Q(str(x.lower().fmpq())),Q(str(x.upper().fmpq()))
def midq(x):return Q(str(x.mid().fmpq()))
def number(x):return float(x.mid())

def tail_majorants(eps,K):
    k=K+1;T=k*(k+1)//2;u=eps.abs_upper()
    M=[]
    for j in range(5):
        ratio=4*2**j*u**(k+1)
        if not ratio<1:raise ArithmeticError('tail ratio')
        M.append((5*4**k*(k+1)**j*u**T/(1-ratio)).abs_upper())
    return M

def distribution(t,eps,bits=240,fixed_pairs=None):
    t,eps=a(t),a(eps)
    if not(t>a(Q(1,4)) and t<4 and eps>0 and eps<a(Q(1,1000))):raise ValueError('application tail domain')
    K=1 if fixed_pairs is None else fixed_pairs
    if fixed_pairs is None:
        while tail_majorants(eps,K)[4]>a(Q(1,1<<(bits+32))):K+=1
    M=tail_majorants(eps,K);W={0:arb(1),1:t}
    for k in range(1,K+1):
        for n in (-k,k+1):W[n]=t**n*eps**(n*(n-1)//2)
    partial=[sum(n**j*w for n,w in W.items()) for j in range(5)]
    fac=sum(n*(n-1)*w for n,w in W.items())
    S=[inflate(partial[j],M[j]) for j in range(5)]
    Z=S[0];mean=S[1]/Z;gap=inflate(fac,M[2])/Z
    return {'t':t,'eps':eps,'K':K,'tails':M,'weights':W,'partial':partial,
            'Z':Z,'mean':mean,'gap':gap,'second':S[2]/Z,
            'variance':S[2]/Z-mean**2,'p':{n:w/Z for n,w in W.items()}}

def entropy_mixture(dist,r,d,omega):
    """Entropy and moments of (1-omega)*four-state initial + omega*DG.
    Outside the finite support of initial data the mixture is omega*DG,
    so its infinite entropy tail has an explicit polynomial-log majorant.
    """
    r,d,omega=map(a,(r,d,omega))
    initial={-1:d/4,0:1-r-d/4,1:r-d/4,2:d/4}
    if omega==0:
        H=-sum(v*v.log() for v in initial.values())
        return H,[arb(1),r,r+d],d
    f={n:(1-omega)*initial.get(n,arb(0))+omega*p for n,p in dist['p'].items()}
    H=-sum(v*v.log() for v in f.values())
    M=dist['tails'];eta=dist['t'].log();le=dist['eps'].log()
    E=omega*((omega.log().abs_upper()+dist['Z'].log().abs_upper())*M[0]
             +eta.abs_upper()*M[1]+le.abs_upper()*M[2])
    H=inflate(H,E)
    mom=[inflate(sum(n**j*v for n,v in f.items()),omega*M[j]) for j in range(3)]
    gap=inflate(sum(n*(n-1)*v for n,v in f.items()),omega*M[2])
    return H,mom,gap

def finite_four_state(r,d,bits=256):
    """Certified maximum-entropy law on {-1,0,1,2} by exact rational bisection.
    All feasible laws are parameterized by x=p[-1]. The stationarity equation
    is x*p[1]^3 = p[2]*p[0]^3 and its log ratio is strictly increasing.
    This is a different support model, included as a strong small-support baseline.
    """
    r,d=Q(r),Q(d);lo,hi=Q(0),d/2
    for _ in range(bits+24):
        x=(lo+hi)/2;p1=r+3*x-d;p0=1-r+d/2-3*x;b=d/2-x
        value=x*p1**3-b*p0**3
        if value>0:hi=x
        elif value<0:lo=x
        else:lo=hi=x;break
    x=a((lo+hi)/2)+arb(0,a((hi-lo)/2).abs_upper())
    p={-1:x,2:a(d)/2-x,1:a(r)+3*x-a(d),0:1-a(r)+a(d)/2-3*x}
    t=p[1]/p[0];eps=p[-1]*p[1]/p[0]**2
    m=-eps.log()/2;beta=m+t.log()
    H=-sum(v*v.log() for v in p.values())
    return {'p':p,'t':t,'eps':eps,'m':m,'beta':beta,'entropy':H,'iterations':bits+24}
