"""Separate initial enclosure and iteration-map ablations.
Research benchmark, not a reproduction of a published solver implementation.
All four arms share scaled equations, analytic tails, precision and output test.
"""
from fractions import Fraction as Q
from flint import arb,ctx
from collections import Counter
import json,time,statistics,platform,sys

ARMS=('newton_fixed_posthoc','newton_seed_posthoc','kraw_adaptive_seed_box','krawczyk_box','picard_posteriori')


def a(q):return arb(str(q))
def midq(x):return Q(str(x.mid().fmpq()))
def err(x,e):return x+arb(0,e.abs_upper())


class Problem:
    def __init__(self,r,d,b):
        self.rq,self.dq,self.bits=Q(r),Q(d),b
        assert Q(1,4)<=self.rq<=Q(3,4) and 0<self.dq<=Q(1,8192)
        self.prec=b+100;ctx.prec=self.prec
        self.r,self.delta=a(self.rq),a(self.dq)
        self.count=Counter();self.K=None

    def plan(self):
        if self.K is not None:return
        self.count['tail_plans']+=1
        self.K=2
        while True:
            k=self.K+1;u=self.dq
            M4=5*4**k*(k+1)**4*u**(k*(k+1)//2)/(1-64*u**(k+1))
            if 64*M4/u<Q(1,2**(self.bits+40)):break
            self.K+=1

    def seed(self):
        # Leading Bernoulli asymptotics, shared as a point seed only.
        r=self.rq
        return [r/(1-r),1/(2*((1-r)**2/r+r*r/(1-r)))]

    def theoretical_box(self):
        self.count['theorem_box_calls']+=1
        x=self.seed();d=self.delta
        return [err(a(x[0]),200*d+a(Q(1,2**(self.bits+20)))),
                err(a(x[1]),640*d+a(Q(1,2**(self.bits+20))))]

    def domain(self,X):
        return X[0]>a(Q(1,4)) and X[0]<4 and X[1]>a(Q(1,8)) and X[1]<1

    def tails(self,t,s):
        if not self.domain([t,s]):raise ArithmeticError('evaluation guard exceeded')
        k=self.K+1;T=k*(k+1)//2;u=(self.delta*s).abs_upper()
        return [5*4**k*(k+1)**j*u**T/(1-4*2**j*u**(k+1)) for j in range(5)]

    def fj(self,X,box=False):
        self.plan()
        self.count['box_fj' if box else 'point_fj']+=1
        self.count['term_pairs_fj']+=self.K
        t,s=X;r,d=self.r,self.delta;ep=d*s
        F=[-r+(1-r)*t,-1-t]
        J=[[1-r,arb(0)],[arb(-1),arb(0)]]
        for k in range(1,self.K+1):
            T=k*(k+1)//2
            for n in (-k,k+1):
                tn=t**n;w=tn*ep**T;v=tn*s*ep**(T-1);c=n*(n-1)
                F[0]+=(n-r)*w;F[1]+=c*v-w
                J[0][0]+=(n-r)*n*t**(n-1)*ep**T
                J[0][1]+=(n-r)*T*tn*d*ep**(T-1)
                J[1][0]+=n*t**(n-1)*(c*s*ep**(T-1)-ep**T)
                J[1][1]+=T*tn*(c-d)*ep**(T-1)
        M=self.tails(t,s)
        R=[M[1],M[2]/d+M[0]]
        JR=[[4*M[2],8*M[3]],[4*(M[3]/d+M[1]),8*(M[4]/d+M[2])]]
        return [err(F[i],R[i]) for i in range(2)],[[err(J[i][j],JR[i][j]) for j in range(2)] for i in range(2)]

    def phi(self,point):
        self.plan()
        self.count['point_phi']+=1;self.count['term_pairs_phi']+=self.K
        t,s=map(a,point);r,d=self.r,self.delta;ep=d*s
        Rz=arb(0);Rm=arb(0);Rd=arb(0)
        for k in range(1,self.K+1):
            T=k*(k+1)//2
            for n in (-k,k+1):
                tn=t**n;w=tn*ep**T
                Rz+=w;Rm+=(n-r)*w
                if k>=2:Rd+=n*(n-1)*tn*ep**(T-1)
        M=self.tails(t,s)
        Rz=err(Rz,M[0]);Rm=err(Rm,M[1]);Rd=err(Rd,M[2]/ep)
        return [a(self.seed()[0])-Rm/(1-r),(1+t+Rz)/(2*(1/t+t*t)+Rd)]

    def inverse(self,j):
        x,y,z,w=j[0][0].mid(),j[0][1].mid(),j[1][0].mid(),j[1][1].mid()
        det=x*w-y*z
        if det.contains(0):raise ArithmeticError('singular midpoint inverse')
        return [[(w/det).mid(),(-y/det).mid()],[(-z/det).mid(),(x/det).mid()]]

    def kraw(self,X):
        self.count['krawczyk_calls']+=1
        x=[v.mid() for v in X]
        f,j=self.fj(x);_,J=self.fj(X,box=True);Y=self.inverse(j)
        M=[[arb(int(i==j))-sum(Y[i][k]*J[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
        K=[x[i]-sum(Y[i][j]*f[j] for j in range(2))+sum(M[i][j]*(X[j]-x[j]) for j in range(2)) for i in range(2)]
        inside=all(X[i].contains_interior(K[i]) for i in range(2))
        return K,inside

    def output(self,X):
        self.count['output_checks']+=1
        if not self.domain(X):return None
        eta=X[0].log();m=-(self.delta*X[1]).log()/2
        vals={'t':X[0],'s':X[1],'eta':eta,'m':m,'beta':m+eta}
        out={k:v.str(more=True) for k,v in vals.items()}
        target=a(Q(1,2**self.bits))
        if all(arb(out[k]).contains(v) and arb(out[k]).rad()<target for k,v in vals.items()):return out
        return None

    def newton(self,seed):
        point=seed;updates=0
        for _ in range(64):
            f,j=self.fj(list(map(a,point)))
            norm=max(v.abs_upper() for v in f)
            if norm<a(Q(1,2**(self.bits+20))):
                # This radius is an attempted certificate, not an assumed enclosure.
                # Only strict Krawczyk inclusion authorizes success.
                for mult in (1,16,256):
                    self.count['posthoc_attempts']+=1
                    rho=a(Q(mult,2**(self.bits+10)))
                    X=[err(a(point[0]),rho),err(a(point[1]),8*rho)]
                    K,inside=self.kraw(X)
                    if inside:
                        out=self.output(K)
                        if out:return out,updates,'strict_Krawczyk_posthoc'
            Y=self.inverse(j)
            step=[sum(Y[i][k]*f[k] for k in range(2)) for i in range(2)]
            accepted=False
            for h in range(32):
                self.count['line_search_trials']+=1
                trial=[midq(a(point[i])-step[i]/2**h) for i in range(2)]
                X=list(map(a,trial))
                if not self.domain(X):continue
                g,_=self.fj(X)
                if max(v.abs_upper() for v in g)<norm:
                    point=trial;accepted=True;updates+=1;break
            if not accepted:raise ArithmeticError('Newton line search did not reduce certified residual')
        raise ArithmeticError('Newton update budget exhausted')

    def run(self,arm):
        initial_X=None
        if arm in ('krawczyk_box','picard_posteriori'):
            initial_X=self.theoretical_box()
            out=self.output(initial_X)
            if out:return out,0,'analytic_initial_box_only'
        if arm=='newton_fixed_posthoc':return self.newton([Q(1),Q(1,3)])
        if arm=='newton_seed_posthoc':return self.newton(self.seed())
        if arm in ('krawczyk_box','kraw_adaptive_seed_box'):
            certified=False
            if arm=='krawczyk_box':
                X=initial_X
            else:
                # Try delta-scaled radii with no assumed root inclusion.
                # A failed trial is discarded; success requires strict inclusion.
                seed=self.seed()
                padding=a(Q(1,2**(self.bits+20)))
                for c in (1,4,16,64,256,1024):
                    self.count['adaptive_box_attempts']+=1
                    rho=c*self.delta+padding
                    X=[err(a(seed[i]),rho) for i in range(2)]
                    if not self.domain(X):continue
                    K,inside=self.kraw(X)
                    if inside:
                        certified=True
                        X=[X[i].intersection(K[i]) for i in range(2)]
                        out=self.output(X)
                        if out:return out,0,'strict_Krawczyk_adaptive_box'
                        break
                if not certified:raise ArithmeticError('adaptive box trial budget exhausted')
            for n in range(1,41):
                K,inside=self.kraw(X)
                certified=certified or inside
                X=[X[i].intersection(K[i]) for i in range(2)]
                if certified:
                    out=self.output(X)
                    if out:return out,n,'strict_Krawczyk_once_then_inclusion_preserving_refinement'
            raise ArithmeticError('Krawczyk refinement budget exhausted')
        if arm=='picard_posteriori':
            point=self.seed();seed=point[:]
            B=[(seed[0]-200*self.dq,seed[0]+200*self.dq),(seed[1]-640*self.dq,seed[1]+640*self.dq)]
            for n in range(513):
                P=self.phi(point)
                residual=max((P[0]-a(point[0])).abs_upper(),(P[1]-a(point[1])).abs_upper()/8)
                # q < 1/2 implies ||x-x*||_w <= 2 ||Phi(x)-x||_w.
                e=2*residual
                if e<a(Q(1,72*2**self.bits)):
                    X=[err(a(point[0]),e),err(a(point[1]),8*e)]
                    out=self.output(X)
                    if out:return out,n,'Banach_posteriori_from_theorem_box'
                guess=list(map(midq,P))
                point=[min(max(guess[i],B[i][0]),B[i][1]) for i in range(2)]
            raise ArithmeticError('Picard update budget exhausted')
        raise ValueError(arm)


def once(r,h,b,arm):
    start=time.perf_counter_ns()
    p=Problem(r,Q(1,2**h),b)
    try:
        out,n,certificate=p.run(arm)
        result={'success':True,'updates':n,'certificate':certificate,'enclosures':out}
    except (ArithmeticError,ValueError,AssertionError) as e:
        result={'success':False,'reason':str(e)}
    result.update({'r':str(Q(r)),'h':h,'bits':b,'arm':arm,'working_bits':p.prec,
                   'pairs':p.K or 0,'counters':dict(p.count),'elapsed_ns':time.perf_counter_ns()-start})
    if arm.startswith('newton_') or arm=='kraw_adaptive_seed_box':assert p.count['theorem_box_calls']==0
    return result


def main(repeats=5):
    means=['1/4','5/16','1/3','2/5','1/2','3/5','2/3','11/16','3/4']
    cases=[(r,h,b) for b in (80,160,256) for r in means for h in (13,14,20,32,64,128,512,2048)]
    rows=[]
    # Rotate arm ordering to reduce systematic warm-up / order bias.
    for index,(r,h,b) in enumerate(cases):
        samples={arm:[] for arm in ARMS}
        for rep in range(repeats):
            offset=(index+rep)%len(ARMS)
            for arm in ARMS[offset:]+ARMS[:offset]:samples[arm].append(once(r,h,b,arm))
        for arm,vals in samples.items():
            row=vals[0]
            assert all(v['success']==row['success'] for v in vals)
            row['median_ns']=statistics.median(v['elapsed_ns'] for v in vals)
            row['timing_samples_ns']=[v['elapsed_ns'] for v in vals]
            rows.append(row)
    payload={'protocol':{'cases':len(cases),'repeats':repeats,'arms':ARMS,
                          'common_working_precision':'b+100','common_tail_budget':'64 M4 / delta < 2^(-b-40)',
                          'newton_seed_box_access':False,'model':'exact rational r, delta; scaled stable equations'},
             'environment':{'python':sys.version,'platform':platform.platform()},'results':rows}
    with open('results.json','w') as f:json.dump(payload,f,indent=2)
    print(json.dumps({arm:{'success':sum(x['success'] for x in rows if x['arm']==arm),
                          'total':sum(x['arm']==arm for x in rows)} for arm in ARMS}))


if __name__=='__main__':main()
