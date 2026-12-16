"""Certified normalized inversion; exact rational input, absolute output radii.

Depends on the supplied global parameter-cover certificate (q <= 1/16).
Not a speed benchmark. Every accepted step includes tail and rounding error.
"""
from fractions import Fraction as Q
from flint import arb, ctx

DMAX = Q(1, 8192)


def a(x):
    return arb(str(x))


def seed(r):
    t = r / (1-r)
    s = 1 / (2*((1-r)**2/r+r*r/(1-r)))
    D = 2*(1/t+t*t)
    c = s*2*(-1/t**2+2*t)-1
    return t, s, [[1/(1-r), Q(0)], [-c/((1-r)*D), 1/D]]


def tail_bounds(K):
    k = K+1
    T = k*(k+1)//2
    M = [5*4**k*(k+1)**j*DMAX**T /
         (1-4*2**j*DMAX**(k+1)) for j in range(3)]
    return [M[1]/DMAX, M[2]/DMAX**2+M[0]/DMAX]


def plan_tail(Y, tau):
    K = 1
    while True:
        B = tail_bounds(K)
        E = [sum(abs(Y[i][j])*B[j] for j in range(2)) for i in range(2)]
        if max(E[0], E[1]/8) <= tau/4:
            return K, B
        K += 1


def normalized_H(r, delta, u, v, K, B):
    """F(t0+delta*u,s0+delta*v)/delta without divided cancellations."""
    t0, s0, _ = seed(r)
    rr, dd, uu, vv = map(a, (r, delta, u, v))
    tt0, ss0 = a(t0), a(s0)
    t, s = tt0+dd*uu, ss0+dd*vv
    assert t > a(Q(1,4)) and t < 4 and s > a(Q(1,8)) and s < 1
    h1 = (1-rr)*uu
    h2 = uu*(2*ss0*(-1/(t*tt0)+t+tt0)-1)+vv*2*(1/t+t*t)
    for k in range(1, K+1):
        T = k*(k+1)//2
        for n in (-k, k+1):
            z = t**n * dd**(T-1)*s**T
            h1 += (n-rr)*z
            h2 -= z
            if k >= 2:
                h2 += n*(n-1)*t**n*dd**(T-2)*s**T
    return [h1+arb(0,a(B[0]).abs_upper()), h2+arb(0,a(B[1]).abs_upper())]


def step(r, delta, U, Y, K, B, tau, precision):
    retries = 0
    while True:
        ctx.prec = precision
        H = normalized_H(r, delta, *U, K, B)
        V = [a(U[i])-sum(a(Y[i][j])*H[j] for j in range(2)) for i in range(2)]
        if V[0].rad() <= a(tau) and V[1].rad() <= a(8*tau):
            mid = [Q(str(x.mid().fmpq())) for x in V]
            # Exact rational projection; nonexpansive in the weighted max norm.
            return [max(-Q(32),min(Q(32),mid[0])),
                    max(-Q(256),min(Q(256),mid[1]))], precision, retries
        precision *= 2
        retries += 1


def output_ball(r, delta, U, e, bits, precision):
    target = Q(1, 2**bits)
    retries = 0
    while True:
        ctx.prec = precision
        t0, s0, _ = seed(r)
        t = a(t0)+a(delta)*(a(U[0])+arb(0,a(e).abs_upper()))
        s = a(s0)+a(delta)*(a(U[1])+arb(0,a(8*e).abs_upper()))
        assert t > a(Q(1,4)) and s > a(Q(1,8))
        eta = t.log()
        m = -(a(delta)*s).log()/2
        values = dict(t=t,s=s,eta=eta,m=m,beta=m+eta)
        digits = (precision*30103)//100000+15
        strings = {k:v.str(digits,more=True) for k,v in values.items()}
        # Reparse exported strings: exported enclosures must meet the target too.
        if all(arb(v).contains(values[k]) and arb(v).rad() <= a(target)
               for k,v in strings.items()):
            return strings, precision, retries
        precision *= 2
        retries += 1


def solve(r, delta, bits):
    r, delta = Q(r), Q(delta)
    if not (Q(1,4) <= r <= Q(3,4) and 0 < delta <= DMAX):
        raise ValueError('requires 1/4 <= r <= 3/4, 0 < delta <= 2^-13')
    if not isinstance(bits,int) or bits < 1:
        raise ValueError('bits must be a positive integer')
    _, _, Y = seed(r)
    tau = Q(1,2**(bits+12))
    target = Q(1,2**bits)
    K, B = plan_tail(Y,tau)
    U, e = [Q(0),Q(0)], Q(32)
    k, retries, precision = 0, 0, 64
    cap = (bits+11)//4  # ceil((bits+8)/4)
    while 144*delta*e > target:
        assert k < cap, 'accepted-step theorem violated'
        U, precision, extra = step(r,delta,U,Y,K,B,tau,precision)
        retries += extra
        e = e/16+tau
        k += 1
    values, precision, extra = output_ball(r,delta,U,e,bits,max(precision,bits+32))
    return dict(success=True,r=str(r),delta=str(delta),bits=bits,
                accepted_steps=k,step_cap=cap,pairs=K,working_bits=precision,
                map_precision_doublings=retries,output_precision_doublings=extra,
                normalized_error_bound=str(e),normalized_point=list(map(str,U)),
                enclosures=values)


if __name__ == '__main__':
    import argparse,json
    p=argparse.ArgumentParser()
    p.add_argument('--r',default='1/3')
    p.add_argument('--delta',default='1/8192')
    p.add_argument('--bits',type=int,default=160)
    args=p.parse_args()
    print(json.dumps(solve(args.r,args.delta,args.bits),indent=2))
