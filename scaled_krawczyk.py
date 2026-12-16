"""Near-boundary discrete Gaussian inversion with Arb Krawczyk enclosures.
Inputs r, delta are exact rational strings. No nonrigorous root is used.
"""
from flint import arb, ctx
from fractions import Fraction
import json, time


def ball(x):
    return arb(str(x))


def inflate(x, error):
    return x + arb(0, error.abs_upper())


def evaluate(t, s, r, delta, pairs, cancelled=True):
    """Enclose F and all first derivatives, including infinite tails."""
    assert t > arb('1/4') and t < 4 and s > arb('1/8') and s < 1
    eps = delta*s
    F = [-r+(1-r)*t, -1-t]
    J = [[1-r, arb(0)], [arb(-1), arb(0)]]
    for k in range(1, pairs+1):
        T = k*(k+1)//2
        for n in (-k, k+1):
            tn = t**n
            w = tn*eps**T
            v = tn*s*eps**(T-1)  # w/delta, without dividing a tiny number
            a = n*(n-1)
            F[0] += (n-r)*w
            F[1] += a*v-w
            if cancelled:
                J[0][0] += (n-r)*n*t**(n-1)*eps**T
                J[0][1] += (n-r)*T*tn*delta*eps**(T-1)
                J[1][0] += n*t**(n-1)*(a*s*eps**(T-1)-eps**T)
                J[1][1] += T*tn*(a-delta)*eps**(T-1)
            else:
                J[0][0] += (n-r)*n*w/t
                J[0][1] += (n-r)*T*w/s
                J[1][0] += n*(a*v-w)/t
                J[1][1] += T*(a*v-w)/s
    k = pairs+1
    T = k*(k+1)//2
    u = eps.abs_upper()
    M = []
    for d in range(5):
        ratio = 4*2**d*u**(k+1)
        assert ratio < 1
        M.append(5*4**k*(k+1)**d*u**T/(1-ratio))
    tails = [M[1], M[2]/delta+M[0]]
    dtails = [[4*M[2], 8*M[3]],
              [4*(M[3]/delta+M[1]), 8*(M[4]/delta+M[2])]]
    return ([inflate(F[i], tails[i]) for i in range(2)],
            [[inflate(J[i][j], dtails[i][j]) for j in range(2)] for i in range(2)])


def solve(r_text, delta_text, bits=160, max_iter=40, cancelled=True):
    r_q, d_q = Fraction(r_text), Fraction(delta_text)
    if not (Fraction(1,4) <= r_q <= Fraction(3,4) and 0 < d_q <= Fraction(1,8192)):
        raise ValueError('Input outside proved initial-box domain')
    if bits < 16:
        raise ValueError('bits must be at least 16')
    ctx.prec = bits+80
    r, delta = ball(r_q), ball(d_q)
    t0 = r_q/(1-r_q)
    C = 2*((1-r_q)**2/r_q+r_q**2/(1-r_q))
    padding = arb((1, -bits-20))
    X = [arb(ball(t0).mid(), (ball(t0).rad()+200*delta+padding).abs_upper()),
         arb(ball(1/C).mid(), (ball(1/C).rad()+640*delta+padding).abs_upper())]
    # The rounded box contains the analytic box. Check evaluator domain again.
    pairs = 2
    while True:
        k = pairs+1
        u = delta.abs_upper()  # s < 1
        ratio = 64*u**(k+1)
        B = 5*4**k*(k+1)**4*u**(k*(k+1)//2)/(1-ratio)
        if 64*B/delta < arb((1, -bits-40)):
            break
        pairs += 1
    target = arb((1, -bits))
    trace = []
    start = time.perf_counter()
    for iteration in range(1, max_iter+1):
        x = [v.mid() for v in X]
        f, j = evaluate(*x, r, delta, pairs, cancelled)
        _, J = evaluate(*X, r, delta, pairs, cancelled)
        a,b,c,d = j[0][0].mid(),j[0][1].mid(),j[1][0].mid(),j[1][1].mid()
        det = a*d-b*c
        if det.contains(0):
            raise ArithmeticError('Midpoint preconditioner singular')
        Y = [[(d/det).mid(),(-b/det).mid()],
             [(-c/det).mid(),(a/det).mid()]]
        Q = [[arb(int(i==j))-sum(Y[i][k]*J[k][j] for k in range(2))
              for j in range(2)] for i in range(2)]
        K = [x[i]-sum(Y[i][j]*f[j] for j in range(2))+
             sum(Q[i][j]*(X[j]-x[j]) for j in range(2)) for i in range(2)]
        interior = all(X[i].contains_interior(K[i]) for i in range(2))
        X = [X[i].intersection(K[i]) for i in range(2)]
        eta = X[0].log()
        m = -(delta*X[1]).log()/2
        beta = m+eta
        trace.append({'iteration': iteration, 'strict_krawczyk_inclusion': interior,
                      'radius_t': str(X[0].rad()), 'radius_s': str(X[1].rad()),
                      'radius_m': str(m.rad()), 'radius_beta': str(beta.rad())})
        if all(v.rad() < target for v in (*X, eta, m, beta)):
            # Decimal strings are reparsed and tested, so delivered balls retain
            # inclusion and the advertised precision after serialization.
            vals = {'t':X[0], 's':X[1], 'eta':eta, 'm':m, 'beta':beta}
            out = {key:v.str(more=True) for key,v in vals.items()}
            assert all(arb(out[key]).contains(v) for key,v in vals.items())
            assert all(arb(v).rad() < target for v in out.values())
            return {'r': str(r_q), 'delta': str(d_q), 'target_radius_bits': bits,
                    'working_bits':ctx.prec, 'pairs':pairs, 'iterations':iteration,
                    'strict_inclusion_count':sum(z['strict_krawczyk_inclusion'] for z in trace),
                    'seconds':time.perf_counter()-start, 'enclosures':out, 'trace':trace}
    raise ArithmeticError('Precision target not reached; no success certificate: '+str(trace[-3:]))


if __name__ == '__main__':
    results = []
    for bits in (80,160,256):
        for r in ('1/4','1/3','1/2','3/4'):
            for h in (13,32,128,512,2048):
                results.append(solve(r, Fraction(1,2**h), bits))
    # Rejected inputs must stay rejected; no extension beyond the theorem.
    rejected = 0
    for r,d in [('0','1/8192'),('1/2','0'),('1/2','1/4096')]:
        try:
            solve(r,d)
        except ValueError:
            rejected += 1
        else:
            raise AssertionError('invalid input accepted')
    payload = {'method':'Arb Krawczyk with analytic infinite-tail bounds',
               'flint_context':str(ctx), 'rejected_domain_tests':rejected, 'results':results}
    try:
        solve('1/4','1/8192',80,max_iter=12,cancelled=False)
    except ArithmeticError as e:
        payload['uncancelled_derivative_ablation'] = {'status':'target_not_reached',
                                                     'diagnostic':str(e)}
    else:
        payload['uncancelled_derivative_ablation'] = {'status':'target_reached'}
    with open('results.json','w') as f:
        json.dump(payload,f,indent=2)
    print(json.dumps({'cases':len(results), 'max_iterations':max(x['iterations'] for x in results),
                      'max_pairs':max(x['pairs'] for x in results),
                      'all_have_strict_inclusion':all(x['strict_inclusion_count'] for x in results),
                      'rejected_inputs':rejected}))
