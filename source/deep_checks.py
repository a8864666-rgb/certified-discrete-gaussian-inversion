"""Separate algebraic identities, endpoint AD certificate, and exact log references."""
from fractions import Fraction as Q
from pathlib import Path
import json,sys
from independent_math_audit import R,AD
from exact_problem import seed
from precision_graph import graph
from preset_solver import plan,logpoint,log2floor,tail,solve
from rational_io import rational_parse,rational_text

ROOT=Path(__file__).resolve().parents[1]

def map_identities():
    count=0
    for r in (Q(1,4),Q(1,3),Q(1,2),Q(3,4)):
        t0,s0,Y=seed(r)
        for h in (13,31,129):
            d=Q(1,1<<h)
            for u,v in ((Q(0),Q(0)),(Q(-32),Q(256)),(Q(32),Q(-256))):
                t=t0+d*u;s=s0+d*v
                for K in (1,3,6,12):
                    f=[-r+(1-r)*t,-1-t]
                    for k in range(1,K+1):
                        for n in (-k,k+1):
                            T=n*(n-1)//2;w=t**n*(d*s)**T
                            f[0]+=(n-r)*w;f[1]+=n*(n-1)*w/d-w
                    direct=[(u,v)[i]-sum(Y[i][j]*f[j]/d for j in range(2)) for i in range(2)]
                    assert direct==graph(r,d,u,v,t0,s0,Y,K);count+=1
    return count

def endpoint_ad():
    lm=Q(1,8192);rho=Q(1,128);rows=[]
    for i in range(256):
        a=R(Q(i,256),Q(i+1,256));l=R(0,lm);z=1-a;r=l*a
        t0=(1+a)/2;s0=(1+a)/4
        t=AD.variable(t0+R(-rho,rho),0);s=AD.variable(s0+R(-rho/2,rho/2),1)
        f=[(1-r)*t-a,-1-l*t]
        atseed=[-l*a,-l]
        for k in range(1,4):
            for n in (-k,k+1):
                T=n*(n-1)//2;c=n*(n-1)
                f[0]+=(n-r)*t**n*l**(n*n-1)*z**T*s**T
                f[1]+=t**n*s**T*(c*l**(n*n-1)*z**(T-1)-l**(n*n)*z**T)
                if n!=-1:
                    atseed[0]+=(n-r)*t0**n*l**(n*n-1)*z**T*s0**T
                    atseed[1]+=t0**n*s0**T*(c*l**(n*n-1)*z**(T-1)-l**(n*n)*z**T)
        M=[5*4**4*5**j*lm**16/(1-4*2**j*lm**9) for j in range(5)]
        jt=[[4*M[2]/lm,8*M[3]/lm],[4*(M[3]/lm+M[1]),8*(M[4]/lm+M[2])]]
        J=[[f[ii].g[j].inflate(jt[ii][j]) for j in range(2)] for ii in range(2)]
        atseed=[atseed[0].inflate(M[1]/lm),atseed[1].inflate(M[2]/lm+M[0])]
        Y=[[R(1),z/2],[R(Q(1,2)),R(Q(1,2))]]
        res=[sum(Y[ii][j]*atseed[j] for j in range(2)) for ii in range(2)]
        aa=max(res[0].norm(),2*res[1].norm())
        E=[[int(ii==j)-sum(Y[ii][k]*J[k][j] for k in range(2)) for j in range(2)] for ii in range(2)]
        bb=max(E[0][0].norm()+E[0][1].norm()/2,2*E[1][0].norm()+E[1][1].norm())
        assert bb<Q(1,2) and aa+bb*rho<rho
        rows.append({'cell':i,'A':str(aa),'B':str(bb)})
    return {'cells':256,'all_selfmaps_and_contractions_confirmed':True,
            'max_B':str(max(Q(x['B']) for x in rows))}

def endpoint_identities():
    count=0
    for a in (Q(0),Q(1,3),Q(1,2),1-Q(1,1<<40)):
        for l in (Q(1,8192),Q(1,1<<40)):
            for T,S in ((Q(1,2),Q(1,4)),(Q(7,8),Q(3,8))):
                r=l*a;d=l*(1-a);t=l*T;s=l*S
                orig=[-r+(1-r)*t,-1-t];gg=[(1-r)*T-a,-1-l*T]
                for k in range(1,4):
                    for n in (-k,k+1):
                        e=n*(n-1)//2;c=n*(n-1);w=t**n*(d*s)**e
                        orig[0]+=(n-r)*w;orig[1]+=c*w/d-w
                        gg[0]+=(n-r)*T**n*l**(n*n-1)*(1-a)**e*S**e
                        gg[1]+=T**n*S**e*(c*l**(n*n-1)*(1-a)**(e-1)-l**(n*n)*(1-a)**e)
                assert gg==[orig[0]/l,orig[1]];count+=1
    # Limit Jacobian inverse exact identities at rational alpha points.
    for a in (Q(0),Q(1,3),Q(1,2),Q(1)):
        t=(1+a)/2;s=(1+a)/4;z=1-a
        J=[[1+z*s/t**2,-z/t],[-2*s/t**2,2/t]]
        Y=[[Q(1),z/2],[Q(1,2),Q(1,2)]]
        assert all(sum(Y[i][k]*J[k][j] for k in range(2))==int(i==j) for i in range(2) for j in range(2))
    return count

def log_references():
    count=0
    for b in (1,64,128,512):
        for h in (13,2048):
            spec=plan(Q(1,1<<h),b);spec['bits']=b
            for x in (Q(1),Q(2),Q(1,4),Q(4),Q(2,3),Q(3,7*(1<<h)),Q((1<<91)-1,1<<90)):
                out=logpoint(x,spec);k=log2floor(x);z=x/Q(2)**k;N=spec['log_terms']+40
                def ref(y):
                    w=(y-1)/(y+1)
                    partial=2*sum(w**(2*j+1)/Q(2*j+1) for j in range(N))
                    return R(partial,partial+tail(N))
                tight=ref(z)+k*ref(Q(2))
                assert out.lo<=tight.a<=tight.b<=out.hi
                assert out.hi-out.lo<=Q(1,1<<(b+4));count+=1
    return count

def serialization():
    before=sys.get_int_max_str_digits()
    d=Q(1,1<<16384);out=solve(Q(1,3),d,64)
    assert rational_parse(out['delta'])==d
    assert rational_parse(rational_text(-d))==-d
    assert all(rational_parse(hi)-rational_parse(lo)<=Q(2,1<<64) for lo,hi in out['enclosures'].values())
    text=rational_text(d)
    assert solve('1/3',text,64)['delta']==text
    assert sys.get_int_max_str_digits()==before
    return {'gap_exponent':16384,'target_bits':64,'fractional_bits':out['plan']['fractional_bits'],
            'default_global_digit_limit_unchanged':True,'round_trip':True}

def main():
    out={'finite_map_identity_cases':map_identities(),'endpoint_finite_identity_cases':endpoint_identities(),
         'endpoint_independent_AD':endpoint_ad(),'log_exact_reference_cases':log_references(),
         'serialization_regression':serialization()}
    (ROOT/'audit_results/deep_checks.json').write_text(json.dumps(out,indent=2))
    print(json.dumps(out,indent=2),flush=True)
if __name__=='__main__':main()
