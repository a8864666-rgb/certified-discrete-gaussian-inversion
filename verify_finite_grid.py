"""Independent finite-grid posterior checker, with a deliberate wrong-box test.
Rebuilds equations by summing each finite state; does not import finite_bgk.
"""
from fractions import Fraction as Q
from pathlib import Path
import json
from flint import arb,ctx

def verify(row,shift=False):
    ctx.prec=640
    r,d=arb(row['r']),arb(row['delta']);rec=row['finite_grid_certificate']
    assert rec['stencil']==[-3,4]
    X=[arb(z) for z in rec['existence_witness_box']]
    if shift:X[0]+=arb('0.01')
    def evaluate(X):
        t,s=X;ep=d*s
        assert t>arb('0.25') and t<4 and s>arb('0.125') and s<1
        f=[arb(0),arb(0)];J=[[arb(0),arb(0)],[arb(0),arb(0)]]
        for n in range(-3,5):
            T=n*(n-1)//2;w=t**n*ep**T
            g=-w if T==0 else n*(n-1)*t**n*s*ep**(T-1)-w
            f[0]+=(n-r)*w;f[1]+=g
            J[0][0]+=n*(n-r)*w/t;J[0][1]+=T*(n-r)*w/s
            J[1][0]+=n*g/t;J[1][1]+=T*g/s
        return f,J
    x=[z.mid() for z in X];f,j=evaluate(x);_,J=evaluate(X)
    aa,bb,cc,ee=[j[i][k].mid() for i,k in ((0,0),(0,1),(1,0),(1,1))]
    det=aa*ee-bb*cc
    assert not det.contains(0)
    Y=[[(ee/det).mid(),(-bb/det).mid()],[(-cc/det).mid(),(aa/det).mid()]]
    assert not(Y[0][0]*Y[1][1]-Y[0][1]*Y[1][0]).contains(0)
    E=[[arb(int(i==k))-sum(Y[i][j]*J[j][k] for j in range(2)) for k in range(2)] for i in range(2)]
    image=[x[i]-sum(Y[i][j]*f[j] for j in range(2))+sum(E[i][j]*(X[j]-x[j]) for j in range(2)) for i in range(2)]
    if not all(X[i].contains_interior(image[i]) for i in range(2)):raise ValueError('strict finite inclusion failed')
    return True

def main():
    root=Path(__file__).resolve().parents[1];rows=json.loads((root/'results/kinetic.json').read_text())['cases']
    assert all(verify(row) for row in rows)
    try:verify(rows[0],shift=True)
    except ValueError as e:assert str(e)=='strict finite inclusion failed'
    else:raise AssertionError('shifted wrong-root box accepted')
    (root/'results/finite_grid_checks.json').write_text(json.dumps({'certificates_checked':len(rows),
        'arithmetic_bits':640,'shifted_wrong_box_rejected':True,'model':'finite uniform stencil [-3,4]; no infinite-tail approximation'},indent=2))
    print('Independent finite-grid checks:',len(rows),'wrong-box rejected',flush=True)
if __name__=='__main__':main()
