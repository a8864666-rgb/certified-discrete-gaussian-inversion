"""New near-integer two-scale existence certificate (exact rational arithmetic).
lambda=r+delta, alpha=r/lambda, zeta=delta/lambda; t=lambda*T,s=lambda*S.
"""
from fractions import Fraction as Q
from pathlib import Path
import json
from original_cover import I

LMAX=Q(1,8192);RHO=Q(1,128)

def evaluate(alpha,lam,t,s,K=3):
    zeta=1-alpha;r=lam*alpha
    F=[(1-r)*t-alpha,-1-lam*t]
    J=[[1-r,I(0)],[-lam,I(0)]]
    for k in range(1,K+1):
        for n in (-k,k+1):
            T=n*(n-1)//2;c=n*(n-1)
            z=lam**(n*n-1)*zeta**T*s**T
            g=c*lam**(n*n-1)*zeta**(T-1)-lam**(n*n)*zeta**T
            F[0]+=(n-r)*t**n*z
            F[1]+=t**n*s**T*g
            J[0][0]+=(n-r)*n*t**(n-1)*z
            J[0][1]+=(n-r)*T*t**n*lam**(n*n-1)*zeta**T*s**(T-1)
            J[1][0]+=n*t**(n-1)*s**T*g
            J[1][1]+=T*t**n*s**(T-1)*g
    k=K+1
    M=[5*4**k*(k+1)**j*LMAX**(k*k)/(1-4*2**j*LMAX**(2*k+1)) for j in range(5)]
    F=[F[0].inflate(M[1]/LMAX),F[1].inflate(M[2]/LMAX+M[0])]
    tails=[[4*M[2]/LMAX,8*M[3]/LMAX],[4*(M[3]/LMAX+M[1]),8*(M[4]/LMAX+M[2])]]
    J=[[J[i][j].inflate(tails[i][j]) for j in range(2)] for i in range(2)]
    return F,J

def cell(index,N=256):
    a=I(Q(index,N),Q(index+1,N));lam=I(0,LMAX);z=1-a
    t0=(1+a)/2;s0=(1+a)/4
    # Exact inverse at lambda=0; simplifying avoids alpha dependency inflation.
    Y=[[I(1),z/2],[I(Q(1,2)),I(Q(1,2))]]
    t=t0+I(-RHO,RHO);s=s0+I(-RHO/2,RHO/2)
    assert t.lo>Q(1,4) and t.hi<2 and s.lo>Q(1,8) and s.hi<1
    F=[-lam*a,-lam]
    for k in range(1,4):
        for n in (-k,k+1):
            if n==-1:continue
            T=n*(n-1)//2;c=n*(n-1)
            F[0]+=(n-lam*a)*t0**n*lam**(n*n-1)*z**T*s0**T
            F[1]+=t0**n*s0**T*(c*lam**(n*n-1)*z**(T-1)-lam**(n*n)*z**T)
    k=4
    MM=[5*4**k*(k+1)**j*LMAX**(k*k)/(1-4*2**j*LMAX**(2*k+1)) for j in range(3)]
    F=[F[0].inflate(MM[1]/LMAX),F[1].inflate(MM[2]/LMAX+MM[0])]
    _,J=evaluate(a,lam,t,s)
    residual=[sum(Y[i][j]*F[j] for j in range(2)) for i in range(2)]
    A=max(residual[0].absmax(),2*residual[1].absmax())
    E=[[int(i==j)-sum(Y[i][k]*J[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
    B=max(E[0][0].absmax()+E[0][1].absmax()/2,2*E[1][0].absmax()+E[1][1].absmax())
    assert B<Q(1,2),(index,float(B))
    assert A+B*RHO<RHO,(index,float(A),float(B))
    def up(x):return Q((x*(1<<48)).__ceil__(),1<<48)
    return {'alpha_lo':str(a.lo),'alpha_hi':str(a.hi),'residual_upper':str(up(A)),
            'contraction_upper':str(up(B)),'selfmap_upper':str(up(A+B*RHO))}

def main():
    rows=[cell(i) for i in range(256)]
    out={'domain':{'lambda':['0',str(LMAX)],'alpha':['0','1']},'rho':str(RHO),
         'weighted_norm':'max(abs(T),2*abs(S))',
         'residual_upper':str(max(Q(x['residual_upper']) for x in rows)),
         'contraction_upper':str(max(Q(x['contraction_upper']) for x in rows)),
         'selfmap_upper':str(max(Q(x['selfmap_upper']) for x in rows)),'cells':rows}
    out['global_A_plus_Brho_upper']=str(Q(out['residual_upper'])+Q(out['contraction_upper'])*RHO)
    assert Q(out['global_A_plus_Brho_upper'])<RHO
    (Path(__file__).resolve().parents[1]/'results/endpoint_cover.json').write_text(json.dumps(out,indent=2))
    print(json.dumps({k:v for k,v in out.items() if k!='cells'},indent=2),flush=True)

if __name__=='__main__':main()
