"""Exact rational uniform derivative certificate, conditional on original root theorem.
No finite differences, floating point interval bounds, or sampled roots.
"""
from fractions import Fraction as Q
from pathlib import Path
import json
from original_cover import I, DMAX, cell

def upper(x, bits=40):
    x=Q(x); s=1<<bits
    return Q((x.numerator*s+x.denominator-1)//x.denominator,s)

def derivative_cell(index, N=256):
    # First recheck the original full-domain contraction proof.
    original=cell(index,N)
    r=I(Q(1,4)+Q(index,2*N),Q(1,4)+Q(index+1,2*N))
    d=I(0,DMAX)
    t0=r/(1-r); s0=1/(2*((1-r)**2/r+r*r/(1-r)))
    t=t0+I(-32*DMAX,32*DMAX);s=s0+I(-256*DMAX,256*DMAX)
    J=[[1-r,I(0)],[I(-1),I(0)]]
    fd=[I(0),I(0)];Z=1+t
    for k in range(1,4):
        T=k*(k+1)//2
        for n in (-k,k+1):
            tn=t**n;c=n*(n-1)
            Z+=tn*d**T*s**T
            J[0][0]+=(n-r)*n*t**(n-1)*d**T*s**T
            J[0][1]+=(n-r)*T*tn*d**T*s**(T-1)
            J[1][0]+=n*t**(n-1)*(c-d)*d**(T-1)*s**T
            J[1][1]+=T*tn*(c-d)*d**(T-1)*s**(T-1)
            fd[0]+=(n-r)*T*tn*d**(T-1)*s**T
            fd[1]-=T*tn*d**(T-1)*s**T
            if T>=2:
                fd[1]+=c*(T-1)*tn*d**(T-2)*s**T
    M=[5*4**4*5**j*DMAX**10/(1-4*2**j*DMAX**5) for j in range(5)]
    tails=[[4*M[2],8*M[3]],[4*(M[3]/DMAX+M[1]),8*(M[4]/DMAX+M[2])]]
    J=[[J[i][j].inflate(tails[i][j]) for j in range(2)] for i in range(2)]
    Z=Z.inflate(M[0]);fd=[fd[0].inflate(M[3]/DMAX),fd[1].inflate(M[4]/DMAX**2+M[2]/DMAX)]
    det=J[0][0]*J[1][1]-J[0][1]*J[1][0]
    assert det.lo>0
    inv=[[J[1][1]/det,-J[0][1]/det],[-J[1][0]/det,J[0][0]/det]]
    td,sd=[-sum(inv[i][j]*fd[j] for j in range(2)) for i in range(2)]
    tr,sr=inv[0][0]*Z,inv[1][0]*Z
    # These are derivatives of bounded regular remainders, not of the log(delta) term.
    bounds={'t_delta':td.absmax(),'s_delta':sd.absmax(),
            'eta_delta':(td/t).absmax(),'m_delta_remainder':(sd/(2*s)).absmax(),
            'beta_delta_remainder':(-sd/(2*s)+td/t).absmax(),
            't_r':tr.absmax(),'s_r':sr.absmax(),
            'eta_r':(tr/t).absmax(),'m_r':(sr/(2*s)).absmax(),
            'beta_r':(-sr/(2*s)+tr/t).absmax()}
    return {'r_lo':str(r.lo),'r_hi':str(r.hi),'det_lower':str(det.lo),
            'original':original,'bounds':{k:str(upper(v)) for k,v in bounds.items()}}

def main():
    rows=[derivative_cell(i) for i in range(256)]
    maxima={k:max(Q(row['bounds'][k]) for row in rows) for k in rows[0]['bounds']}
    integers={k:(v.numerator+v.denominator-1)//v.denominator for k,v in maxima.items()}
    assert integers['m_delta_remainder']*DMAX<Q(1,2)
    payload={'status':'exact rational continuous-domain derivative certificate',
             'domain':{'r':['1/4','3/4'],'delta':['0','1/8192']},
             'maxima':{k:str(v) for k,v in maxima.items()},'integer_bounds':integers,'cells':rows}
    out=Path(__file__).resolve().parents[1]/'results/sensitivity.json'
    out.write_text(json.dumps(payload,indent=2))
    print(json.dumps({'integer_bounds':integers,'cells':len(rows)},indent=2),flush=True)

if __name__=='__main__':main()
