"""Parameter-cover certificate for a standard preconditioned residual method.
No previously proved root box or Picard contraction is assumed.
All parameter cells include the full delta interval [0, 2^-13].
"""
from fractions import Fraction as Q
from flint import arb,ctx
import json,sys

DMAX=Q(1,8192)


def a(x):return arb(str(x))
def interval(lo,hi):return arb(a((lo+hi)/2).mid(),(a((hi-lo)/2)+a((lo+hi)/2).rad()).abs_upper())
def inflate(v,e):return v+arb(0,e.abs_upper())


def majorants(K):
    k=K+1;T=k*(k+1)//2;d=a(DMAX)
    return [5*4**k*(k+1)**j*d**T/(1-4*2**j*d**(k+1)) for j in range(5)]


def seed_data(r):
    t=r/(1-r);C=2*((1-r)**2/r+r*r/(1-r));s=1/C
    D=2*(1/t+t*t);Dp=2*(-1/t**2+2*t);c=s*Dp-1
    Y=[[1/(1-r),arb(0)],[-c/((1-r)*D),1/D]]
    return t,s,Y


def normalized_seed_residual(r,delta,t,s,K,M):
    # F(seed)/delta, evaluated with nonnegative delta powers; valid at delta=0.
    h1=arb(0);h2=arb(0)
    for k in range(1,K+1):
        T=k*(k+1)//2
        for n in (-k,k+1):
            tn=t**n
            h1+=(n-r)*tn*delta**(T-1)*s**T
            h2-=tn*delta**(T-1)*s**T
            if k>=2:h2+=n*(n-1)*tn*delta**(T-2)*s**T
    dm=a(DMAX)
    return [inflate(h1,M[1]/dm),inflate(h2,M[2]/dm**2+M[0]/dm)]


def jacobian(r,delta,t,s,K,M):
    J=[[1-r,arb(0)],[arb(-1),arb(0)]]
    for k in range(1,K+1):
        T=k*(k+1)//2
        for n in (-k,k+1):
            c=n*(n-1);tn=t**n
            J[0][0]+=(n-r)*n*t**(n-1)*delta**T*s**T
            J[0][1]+=(n-r)*T*tn*delta**T*s**(T-1)
            J[1][0]+=n*t**(n-1)*(c-delta)*delta**(T-1)*s**T
            J[1][1]+=T*tn*(c-delta)*delta**(T-1)*s**(T-1)
    dm=a(DMAX)
    tails=[[4*M[2],8*M[3]],[4*(M[3]/dm+M[1]),8*(M[4]/dm+M[2])]]
    return [[inflate(J[i][j],tails[i][j]) for j in range(2)] for i in range(2)]


def cell(lo,hi,K=3):
    r=interval(lo,hi);delta=interval(Q(0),DMAX)
    t0,s0,Y=seed_data(r);M=majorants(K)
    # This is an evaluation region only. Root existence is NOT assumed.
    t=t0+delta*arb(0,32);s=s0+delta*arb(0,256)
    if not (t>a(Q(1,4)) and t<4 and s>a(Q(1,8)) and s<1):
        raise ArithmeticError('evaluation domain failure')
    h=normalized_seed_residual(r,delta,t0,s0,K,M)
    z=[-sum(Y[i][j]*h[j] for j in range(2)) for i in range(2)]
    znorm=max(z[0].abs_upper(),z[1].abs_upper()/8)
    J=jacobian(r,delta,t,s,K,M)
    E=[[arb(int(i==j))-sum(Y[i][k]*J[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
    norm=max(E[0][0].abs_upper()+8*E[0][1].abs_upper(),E[1][0].abs_upper()/8+E[1][1].abs_upper())
    return {'r_lo':str(lo),'r_hi':str(hi),'delta_lo':'0','delta_hi':str(DMAX),
            'normalized_correction_bound':znorm.str(more=True),
            'preconditioned_derivative_bound':norm.str(more=True),
            'passes':bool(znorm<10 and norm<a(Q(1,16)))}


def main(N=256,precision=192,outfile='cover.json'):
    ctx.prec=precision
    rows=[cell(Q(1,4)+Q(i,2*N),Q(1,4)+Q(i+1,2*N)) for i in range(N)]
    assert rows[0]['r_lo']=='1/4' and rows[-1]['r_hi']=='3/4'
    assert all(rows[i]['r_hi']==rows[i+1]['r_lo'] for i in range(N-1))
    out={'precision_bits':ctx.prec,'r_cells':N,'pairs':3,'normalized_radius_max':32,
         'weighted_s_divisor':8,'delta_max':str(DMAX),
         'claimed_normalized_correction_bound':'10',
         'claimed_derivative_bound':'1/16','cells':rows,
         'all_pass':all(x['passes'] for x in rows),
         'python':sys.version}
    assert out['all_pass']
    with open(outfile,'w') as f:json.dump(out,f,indent=2)
    print(json.dumps({'cells':N,'all_pass':out['all_pass'],
                     'max_correction_bound':max(float(arb(x['normalized_correction_bound'])) for x in rows),
                     'max_derivative_bound':max(float(arb(x['preconditioned_derivative_bound'])) for x in rows)}))


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--precision',type=int,default=192)
    p.add_argument('--cells',type=int,default=256);p.add_argument('--output',default='cover.json')
    args=p.parse_args();main(args.cells,args.precision,args.output)
