"""Paired certification comparison. Raw-variance arm isolates cancellation.
All certified arms use the same exact inputs, analytic seed/root prior, five
output parameters, infinite-tail bounds and serialized-radius acceptance test.
No published implementation is claimed to be reproduced.
"""
from fractions import Fraction as Q
from pathlib import Path
import json,time,statistics,sys,platform
from flint import arb,ctx
from baselines import Problem,a,err
from original_solver import solve as normalized_solve
from normalized_krawczyk import solve as fast_solve

class KrawProblem(Problem):
    def __init__(self,r,d,b,p,raw=False):
        super().__init__(r,d,b)
        self.prec=p;ctx.prec=p;self.r,self.delta=a(self.rq),a(self.dq);self.raw=raw
    def theoretical_box(self):
        t,s=self.seed()
        return [err(a(t),32*self.delta),err(a(s),256*self.delta)]
    def plan(self):
        if not self.raw:return super().plan()
        if self.K is not None:return
        h=self.dq.denominator.bit_length()
        self.K=2
        while True:
            k=self.K+1;u=self.dq
            M4=5*4**k*(k+1)**4*u**(k*(k+1)//2)/(1-64*u**(k+1))
            if 64*M4/u<Q(1,2**(self.bits+h+60)):return
            self.K+=1
    def fj(self,X,box=False):
        if not self.raw:return super().fj(X,box)
        self.plan();self.count['raw_point_or_box_fj']+=1
        t,s=X;ep=self.delta*s
        S=[arb(0) for _ in range(5)]
        for n in (0,1):
            w=t**n
            for j in range(5):S[j]+=n**j*w
        for k in range(1,self.K+1):
            T=k*(k+1)//2
            for n in (-k,k+1):
                w=t**n*ep**T
                for j in range(5):S[j]+=n**j*w
        tails=self.tails(t,s)
        S=[err(S[j],tails[j]) for j in range(5)]
        mean=S[1]/S[0];e2=S[2]/S[0]
        # Deliberately direct ordinary-variance expression, with honest intervals.
        f=[mean-self.r,e2-mean*mean-a(self.rq*(1-self.rq)+self.dq)]
        j=[];Dm=[];De2=[]
        for variable in (0,1):
            if variable==0:
                Zp=S[1]/t;M1p=S[2]/t;M2p=S[3]/t
            else:
                Zp=(S[2]-S[1])/(2*s)
                M1p=(S[3]-S[2])/(2*s)
                M2p=(S[4]-S[3])/(2*s)
            Dm.append((M1p*S[0]-S[1]*Zp)/S[0]**2)
            De2.append((M2p*S[0]-S[2]*Zp)/S[0]**2)
        return f,[Dm,[De2[i]-2*mean*Dm[i] for i in range(2)]]
    def run_box(self):
        X=self.theoretical_box();out=self.output(X)
        if out:return out,0
        if self.raw:
            point=list(map(a,self.seed()))
            rho=a(self.dq*Q(1,1<<(self.bits+10)))
            for it in range(1,21):
                f,j=self.fj(point);Y=self.inverse(j)
                point=[(point[i]-sum(Y[i][k]*f[k] for k in range(2))).mid() for i in range(2)]
                box=[err(x,rho) for x in point]
                K,inside=self.kraw(box)
                if inside:
                    out=self.output(K)
                    if out:return out,it
            raise ArithmeticError('raw Newton + strict posthoc Krawczyk budget exhausted')
        # Existence in this prior follows from the rechecked original cover;
        # each Krawczyk image retains the root. Strict inclusion is also tracked.
        for it in range(1,81):
            K,inside=self.kraw(X)
            X=[X[i].intersection(K[i]) for i in range(2)]
            out=self.output(X)
            if out:return out,it
        raise ArithmeticError('80 refinement steps exhausted')

def once(r,h,b,arm,p):
    start=time.perf_counter_ns()
    try:
        if arm=='normalized_adaptive':
            x=normalized_solve(r,Q(1,1<<h),b)
            vals=x['enclosures'];precision=x['working_bits'];iterations=x['accepted_steps']
        elif arm=='normalized_krawczyk':
            vals,iterations=fast_solve(r,Q(1,1<<h),b,p);precision=p
        else:
            obj=KrawProblem(r,Q(1,1<<h),b,p,raw=arm=='raw_variance_krawczyk')
            vals,iterations=obj.run_box();precision=p
        ctx.prec=max(precision,b+80)
        assert all(arb(v).rad()<=a(Q(1,1<<b)) for v in vals.values())
        result={'success':True,'enclosures':vals,'iterations':iterations,'working_bits':precision}
    except (ArithmeticError,ValueError,AssertionError,ZeroDivisionError) as e:
        result={'success':False,'reason':str(e)[:240],'working_bits':p}
    result.update(r=str(r),h=h,bits=b,arm=arm,attempted_precision=p,
                  elapsed_ns=time.perf_counter_ns()-start)
    return result

def main():
    rows=[]
    cases=[(r,h,b) for r in ('1/4','1/3','1/2','3/4') for h in (13,32,64,128,256,1024) for b in (80,160)]
    arms=('normalized_adaptive','normalized_krawczyk','scaled_krawczyk','raw_variance_krawczyk')
    # Single-pass results first, paired repeated timings separately below.
    for index,(r,h,b) in enumerate(cases):
        accepted=[]
        for arm in arms:
            attempts=[]
            ps=[b+48] if arm!='raw_variance_krawczyk' else [b+48,b+2*h+96]
            for p in ps:
                row=once(r,h,b,arm,p);attempts.append(row);rows.append(row)
                if row['success']:accepted.append(row);break
        if len(accepted)==len(arms):
            ctx.prec=b+h+128
            for key in ('t','s','eta','m','beta'):
                assert all(arb(accepted[0]['enclosures'][key]).overlaps(arb(x['enclosures'][key])) for x in accepted[1:])
        if index%8==7:print('completed configurations',index+1,flush=True)
    timings=[]
    for r,h,b in [('1/3',13,160),('1/3',64,160),('1/3',128,160)]:
        samples={arm:[] for arm in arms}
        for rep in range(5):
            offset=rep%len(arms)
            for arm in arms[offset:]+arms[:offset]:
                p=b+2*h+96 if arm=='raw_variance_krawczyk' else b+48
                row=once(r,h,b,arm,p);assert row['success'];samples[arm].append(row['elapsed_ns'])
        for arm,ss in samples.items():
            timings.append({'r':r,'h':h,'bits':b,'arm':arm,'samples_ns':ss,'median_ns':statistics.median(ss)})
    summary={arm:{'initial_successes':sum(x['success'] for x in rows if x['arm']==arm and x['attempted_precision']==x['bits']+48),
                  'configurations':len(cases),'total_attempts':sum(x['arm']==arm for x in rows),
                  'total_successes':sum(x['arm']==arm and x['success'] for x in rows)} for arm in arms}
    payload={'protocol':{'configurations':len(cases),'common_output':'five serialized balls, radius <=2^-b',
             'initial_precision':'b+48; original normalized solver retains its own adaptive policy',
             'raw_retry_precision':'b+2h+96; sufficient only empirically on this grid; tiny posthoc box',
             'root_prior':'same original continuous-domain existence theorem for Krawczyk arms',
             'timing':'5 cyclically ordered repeats on three selected cases; includes setup; no universal speed claim'},
             'environment':{'python':sys.version,'platform':platform.platform()},'summary':summary,'rows':rows,'timings':timings}
    path=Path(__file__).resolve().parents[1]/'results/benchmark.json'
    path.write_text(json.dumps(payload,indent=2));print(json.dumps(summary,indent=2),flush=True)

if __name__=='__main__':main()
