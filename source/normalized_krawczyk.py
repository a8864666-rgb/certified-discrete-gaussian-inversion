"""Quadratically refining Krawczyk implementation in normalized coordinates.
Existence starts from the original uniform cover. No general speed claim.
"""
from fractions import Fraction as Q
from flint import arb,ctx
from original_solver import a,seed,DMAX

def solve(r,d,bits,p):
    r,d=Q(r),Q(d)
    if not(Q(1,4)<=r<=Q(3,4) and 0<d<=DMAX):raise ValueError('domain')
    ctx.prec=p;rr,dd=a(r),a(d);t0,s0,_=seed(r)
    target=a(Q(1,1<<bits));K=2
    while True:
        k=K+1;T=k*(k+1)//2
        M=[5*4**k*(k+1)**j*DMAX**T/(1-4*2**j*DMAX**(k+1)) for j in range(5)]
        if 100*(M[4]/DMAX**2+M[2]/DMAX)<Q(1,1<<(bits+40)):break
        K+=1
    B=[M[1]/DMAX,M[2]/DMAX**2+M[0]/DMAX]
    JB=[[4*M[2],8*M[3]],[4*(M[3]/DMAX+M[1]),8*(M[4]/DMAX+M[2])]]
    def inflate(x,e):return x+arb(0,a(e).abs_upper())
    def HJ(X):
        u,v=X;t=a(t0)+dd*u;s=a(s0)+dd*v
        if not(t>a(Q(1,4)) and t<4 and s>a(Q(1,8)) and s<1):raise ArithmeticError('guard')
        H=[(1-rr)*u,u*(2*a(s0)*(-1/(t*a(t0))+t+a(t0))-1)+v*2*(1/t+t*t)]
        J=[[1-rr,arb(0)],[arb(-1),arb(0)]]
        for k in range(1,K+1):
            T=k*(k+1)//2
            for n in (-k,k+1):
                tn=t**n;c=n*(n-1);z=tn*dd**(T-1)*s**T
                H[0]+=(n-rr)*z;H[1]-=z
                if k>=2:H[1]+=c*tn*dd**(T-2)*s**T
                J[0][0]+=(n-rr)*n*t**(n-1)*dd**T*s**T
                J[0][1]+=(n-rr)*T*tn*dd**T*s**(T-1)
                J[1][0]+=n*t**(n-1)*(c-dd)*dd**(T-1)*s**T
                J[1][1]+=T*tn*(c-dd)*dd**(T-1)*s**(T-1)
        return [inflate(H[i],B[i]) for i in range(2)],[[inflate(J[i][j],JB[i][j]) for j in range(2)] for i in range(2)]
    def output(X):
        t=a(t0)+dd*X[0];s=a(s0)+dd*X[1]
        eta=t.log();m=-(dd*s).log()/2
        vals={'t':t,'s':s,'eta':eta,'m':m,'beta':m+eta}
        digits=p*30103//100000+20
        out={k:v.str(digits,more=True) for k,v in vals.items()}
        if all(arb(out[k]).contains(v) and arb(out[k]).rad()<=target for k,v in vals.items()):return out
    X=[arb(0,32),arb(0,256)]
    out=output(X)
    if out:return out,0
    for it in range(1,21):
        x=[v.mid() for v in X];f,j=HJ(x);_,J=HJ(X)
        aa,bb,cc,ddj=j[0][0].mid(),j[0][1].mid(),j[1][0].mid(),j[1][1].mid()
        det=aa*ddj-bb*cc
        if det.contains(0):raise ArithmeticError('singular midpoint')
        Y=[[(ddj/det).mid(),(-bb/det).mid()],[(-cc/det).mid(),(aa/det).mid()]]
        Mx=[[arb(int(i==j))-sum(Y[i][k]*J[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
        image=[x[i]-sum(Y[i][j]*f[j] for j in range(2))+sum(Mx[i][j]*(X[j]-x[j]) for j in range(2)) for i in range(2)]
        X=[X[i].intersection(image[i]) for i in range(2)]
        out=output(X)
        if out:return out,it
    raise ArithmeticError('normalized Krawczyk budget exhausted')
