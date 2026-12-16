"""Nine exact-rational endpoint root enclosures and scaled forward checks."""
from fractions import Fraction as Q
from pathlib import Path
import json
from original_cover import I
from precision_graph import rounded
from endpoint_cover import evaluate,RHO,LMAX

def enclose(alpha,lam):
    alpha,lam=Q(alpha),Q(lam);a,l=I(alpha),I(lam)
    t0=(1+alpha)/2;s0=(1+alpha)/4
    Y=[[Q(1),(1-alpha)/2],[Q(1,2),Q(1,2)]]
    X=[I(t0-RHO,t0+RHO),I(s0-RHO/2,s0+RHO/2)]
    for it in range(1,100):
        mid=[I((x.lo+x.hi)/2) for x in X]
        F,_=evaluate(a,l,*mid);_,J=evaluate(a,l,*X)
        E=[[int(i==j)-sum(Y[i][k]*J[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
        image=[mid[i]-sum(Y[i][j]*F[j] for j in range(2))+sum(E[i][j]*(X[j]-mid[j]) for j in range(2)) for i in range(2)]
        image=[rounded(x,160) for x in image]
        X=[I(max(X[i].lo,image[i].lo),min(X[i].hi,image[i].hi)) for i in range(2)]
        if max(X[0].hi-X[0].lo,2*(X[1].hi-X[1].lo))<Q(1,1<<100):break
    else:raise ArithmeticError('endpoint refinement failed')
    F,_=evaluate(a,l,*X)
    assert all(f.lo<=0<=f.hi for f in F)
    # Independent forward identities on normalized raw weights. Avoid asking an
    # ordinary rounded variance to resolve delta; all arithmetic here is rational.
    t,s=X;z=1-alpha;r=lam*alpha;d=lam*z
    Z=I(1);mean=I(0);factorial=I(0)
    for n in range(-3,5):
        if n==0:continue
        T=n*(n-1)//2
        w=I(lam)**(n*n)*z**T*t**n*s**T
        Z+=w;mean+=n*w;factorial+=n*(n-1)*w
    # Pair k=4 is omitted only on its negative side; bound the whole pair.
    k=4
    M=[5*4**k*(k+1)**j*LMAX**(k*k)/(1-4*2**j*LMAX**(2*k+1)) for j in range(3)]
    Z=Z.inflate(M[0]);mean=mean.inflate(M[1]);factorial=factorial.inflate(M[2])
    mr=mean/Z;fr=factorial/Z
    assert mr.lo<=r<=mr.hi and fr.lo<=d<=fr.hi
    return {'alpha':str(alpha),'lambda':str(lam),'mean':str(r),'gap':str(d),'iterations':it,
            'T':[str(X[0].lo),str(X[0].hi)],'S':[str(X[1].lo),str(X[1].hi)],
            'scaled_residual_contains_zero':True,'forward_mean_contains_target':True,
            'forward_factorial_moment_contains_target':True}

def main():
    rows=[enclose(a,Q(1,1<<h)) for a in (Q(0),Q(1,2),1-Q(1,1<<20)) for h in (13,128,1024)]
    (Path(__file__).resolve().parents[1]/'results/endpoint_validation.json').write_text(json.dumps(rows,indent=2))
    print('Endpoint enclosures and forward checks:',len(rows),flush=True)
if __name__=='__main__':main()
