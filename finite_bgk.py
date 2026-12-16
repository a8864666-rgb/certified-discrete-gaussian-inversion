"""Certified finite-stencil Maxwellian initialized by the infinite-lattice inverse.
Strict Krawczyk inclusion certifies existence independently of the seed enclosure.
No infinite-tail correction is used for this distinct finite-support problem.
"""
from fractions import Fraction as Q
from flint import arb,ctx
from application_common import a,dump,inflate,midq

def solve(r,d,reference,bits=320,K=3):
    r,d=Q(r),Q(d);ctx.prec=max(512,bits+100)
    rr,dd=a(r),a(d)
    point=[arb(reference['enclosures'][key]).mid() for key in ('t','s')]
    radius=a(d*Q(1,1<<32)+Q(1,1<<(bits+10)))
    X=[inflate(z,radius) for z in point]
    def fj(X):
        t,s=X;ep=dd*s
        if not(t>a(Q(1,4)) and t<4 and s>a(Q(1,8)) and s<1):raise ArithmeticError('finite grid guard')
        f=[-rr+(1-rr)*t,-1-t];J=[[1-rr,arb(0)],[arb(-1),arb(0)]]
        for k in range(1,K+1):
            T=k*(k+1)//2
            for n in (-k,k+1):
                tn=t**n;w=tn*ep**T;c=n*(n-1)
                f[0]+=(n-rr)*w;f[1]+=c*tn*s*ep**(T-1)-w
                J[0][0]+=(n-rr)*n*t**(n-1)*ep**T
                J[0][1]+=(n-rr)*T*tn*dd*ep**(T-1)
                J[1][0]+=n*t**(n-1)*(c*s*ep**(T-1)-ep**T)
                J[1][1]+=T*tn*(c-dd)*ep**(T-1)
        return f,J
    strict=False;witness=None
    for iteration in range(1,21):
        x=[z.mid() for z in X];f,j=fj(x);_,J=fj(X)
        aa,bb,cc,ee=[j[i][k].mid() for i,k in ((0,0),(0,1),(1,0),(1,1))]
        det=aa*ee-bb*cc
        if det.contains(0):raise ArithmeticError('finite preconditioner')
        Y=[[(ee/det).mid(),(-bb/det).mid()],[(-cc/det).mid(),(aa/det).mid()]]
        if (Y[0][0]*Y[1][1]-Y[0][1]*Y[1][0]).contains(0):raise ArithmeticError('singular finite preconditioner')
        B=[[arb(int(i==k))-sum(Y[i][j]*J[j][k] for j in range(2)) for k in range(2)] for i in range(2)]
        image=[x[i]-sum(Y[i][j]*f[j] for j in range(2))+sum(B[i][j]*(X[j]-x[j]) for j in range(2)) for i in range(2)]
        inside=all(X[i].contains_interior(image[i]) for i in range(2))
        if inside:witness=[dump(z) for z in X]
        strict|=inside
        if not strict:raise ArithmeticError('finite-root existence not certified')
        X=[X[i].intersection(image[i]) for i in range(2)]
        t,s=X;eta=t.log();m=-(dd*s).log()/2
        if all(z.rad()<a(Q(1,1<<bits)) for z in (t,s,eta,m,m+eta)):break
    else:raise ArithmeticError('finite refinement target')
    W={n:t**n*(dd*s)**(n*(n-1)//2) for n in range(-K,K+2)}
    Z=sum(W.values());pop={n:w/Z for n,w in W.items()}
    trajectories=[];last=None
    f0={-1:dd/4,0:1-rr-dd/4,1:rr-dd/4,2:dd/4}
    for omega in (Q(0),Q(1,2),Q(3,4),Q(7,8),Q(1)):
        om=a(omega);p={n:(1-om)*f0.get(n,arb(0))+om*pop[n] for n in pop}
        H=-sum(v*v.log() for v in p.values() if v!=0)
        mom=[sum(n**j*v for n,v in p.items()) for j in range(3)]
        gap=sum(n*(n-1)*v for n,v in p.items())
        assert all(z>0 or z==0 for z in p.values())
        assert (mom[0]-1).contains(0) and (mom[1]-rr).contains(0)
        assert (mom[2]-rr-dd).contains(0) and (gap-dd).contains(0)
        if last is not None:assert H>last
        last=H
        trajectories.append({'omega':str(omega),'entropy':dump(H),
            'mean_defect_bound':dump((mom[1]-rr).abs_upper()),
            'gap_relative_defect_bound':dump(((gap-dd)/dd).abs_upper())})
    return {'stencil':[-K,K+1],'certified_strict_inclusion':strict,'iterations':iteration,
        'existence_witness_box':witness,'t':dump(t),'s':dump(s),
        'm':dump(m),'beta':dump(m+eta),'m_minus_infinite':dump(m-arb(reference['enclosures']['m'])),
        'trajectories':trajectories}
