"""Full independent dyadic solver with a priori fractional precision.
For 1<=b<=1024. Exact rational preprocessing and input encoding costs excluded.
Logs use finite atanh series, directed rational-to-dyadic rounding, rigorous tails.
No Arb, no floating-point logarithms, no precision retries.
"""
from fractions import Fraction as Q
from pathlib import Path
import json
from original_cover import I,DMAX
from exact_problem import seed,tail_bounds
from precision_graph import Node,rounded,fixed_eval,ceilq
from rational_io import rational_parse,rational_text

MAP_C=20037  # re-established by precision_graph.certify(1024), K=12, 256 cells

def log2floor(x):
    assert x>0
    k=x.numerator.bit_length()-x.denominator.bit_length()
    if x<Q(2)**k:k-=1
    assert Q(2)**k<=x<Q(2)**(k+1)
    return k

def log_series(z,N):
    w=(z-1)/(z+1);w2=w*w;power=w;out=0*w
    for j in range(N):
        out+=2*power/(2*j+1)
        if j+1<N:power=power*w2
    return out

def tail(N):return Q(9,4*(2*N+1)*3**(2*N+1))

def plan(d,b):
    E=abs(log2floor(d))+5
    N=1
    while 2*E*tail(N)>Q(1,1<<(b+5)):N+=1
    ref=log_series(Node.inp(I(1,2)),N)
    C=ref.k
    map_p=max(64,b+12+(MAP_C-1).bit_length())
    log_p=max(64,b+5+(E*C-1).bit_length())
    p=max(map_p,log_p)
    assert E*(Q(C,1<<p)+2*tail(N))<=Q(1,1<<(b+4))
    return {'fractional_bits':p,'map_bits_sufficient':map_p,'log_bits_sufficient':log_p,
            'log_terms':N,'log_width_coefficient':C,'scale_coefficient':E,'map_pairs':12}

def grid_class(p):
    class G:
        def __init__(self,x):self.x=rounded(I.cast(x),p)
        @classmethod
        def cast(cls,x):return x if isinstance(x,cls) else cls(x)
        def __add__(self,y):return G(self.x+self.cast(y).x)
        __radd__=__add__
        def __neg__(self):return G(-self.x)
        def __sub__(self,y):return self+-self.cast(y)
        def __rsub__(self,y):return self.cast(y)+-self
        def __mul__(self,y):return G(self.x*self.cast(y).x)
        __rmul__=__mul__
        def __truediv__(self,y):return G(self.x/self.cast(y).x)
        def __rtruediv__(self,y):return self.cast(y)/self
    return G

def logpoint(x,spec):
    k=log2floor(x);z=x/Q(2)**k;p=spec['fractional_bits'];N=spec['log_terms']
    assert abs(k)+1<=spec['scale_coefficient']
    G=grid_class(p)
    lz=log_series(G(z),N).x.inflate(tail(N))
    l2=log_series(G(2),N).x.inflate(tail(N))
    value=lz+k*l2
    assert value.hi-value.lo<=Q(1,1<<(spec['bits']+4))
    return value

def solve(r,d,b):
    r,d=rational_parse(r),rational_parse(d)
    if not(isinstance(b,int) and not isinstance(b,bool) and Q(1,4)<=r<=Q(3,4) and 0<d<=DMAX and 1<=b<=1024):raise ValueError('domain')
    spec=plan(d,b);spec['bits']=b;p=spec['fractional_bits'];tau=Q(1,1<<(b+12))
    t0,s0,Y=seed(r);B=tail_bounds(12)
    err=[sum(abs(Y[i][j])*B[j] for j in range(2)) for i in range(2)]
    U=[Q(0),Q(0)];e=Q(32);steps=0;target=Q(1,1<<b)
    while 144*d*e>target:
        out=fixed_eval(r,d,*U,12,p)
        assert max((out[0].hi-out[0].lo)/2+err[0],((out[1].hi-out[1].lo)/2+err[1])/8)<=tau
        U=[(x.lo+x.hi)/2 for x in out]
        U=[max(Q(-32),min(Q(32),U[0])),max(Q(-256),min(Q(256),U[1]))]
        e=e/16+tau;steps+=1
        assert steps<=(b+11)//4
    t=I(t0+d*(U[0]-e),t0+d*(U[0]+e))
    s=I(s0+d*(U[1]-8*e),s0+d*(U[1]+8*e))
    assert t.lo>Q(1,4) and t.hi<4 and s.lo>Q(1,8) and s.hi<1
    eta=I(logpoint(t.lo,spec).lo,logpoint(t.hi,spec).hi)
    m=I(-logpoint(d*s.hi,spec).hi/2,-logpoint(d*s.lo,spec).lo/2)
    vals={'t':t,'s':s,'eta':eta,'m':m,'beta':m+eta}
    assert all(x.hi-x.lo<=2*target for x in vals.values())
    return {'r':rational_text(r),'delta':rational_text(d),'bits':b,'accepted_steps':steps,'precision_retries':0,
            'plan':spec,'enclosures':{k:[rational_text(x.lo),rational_text(x.hi)] for k,x in vals.items()}}

def main():
    rows=[]
    for r in ('1/4','1/3','1/2','3/4'):
        for h in (13,64,256,2048):
            for b in (64,128):
                rows.append(solve(r,Q(1,1<<h),b))
        print('preset solver completed mean',r,flush=True)
    # Large precision boundary and non-dyadic exact input.
    rows.append(solve('1/3',Q(1,8192),1024))
    rows.append(solve('2/5',Q(1000002,8192*1000003),128))
    # Cross-backend overlap consistency check; no containment or independent
    # analytical proof is claimed by this test.
    from original_solver import solve as reference
    from flint import arb,ctx
    for row in rows:
        ref=reference(row['r'],row['delta'],row['bits']+24)
        ctx.prec=max(ref['working_bits'],row['plan']['fractional_bits']+80)
        for name,(lo,hi) in row['enclosures'].items():
            center=(Q(lo)+Q(hi))/2;radius=(Q(hi)-Q(lo))/2
            interval=arb(str(center))+arb(0,arb(str(radius)).abs_upper())
            assert interval.overlaps(arb(ref['enclosures'][name]))
        row['independent_original_arb_overlap']=True
    out=Path(__file__).resolve().parents[1]/'results/preset_solver.json'
    out.write_text(json.dumps(rows,indent=2))
    print(json.dumps({'cases':len(rows),'max_fractional_bits':max(r['plan']['fractional_bits'] for r in rows),'precision_retries':0}),flush=True)

if __name__=='__main__':main()
