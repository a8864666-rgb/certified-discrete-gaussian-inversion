"""Recompute the cover, reject targeted certificate mutations, check graph inclusion."""
from fractions import Fraction as Q
from pathlib import Path
from copy import deepcopy
import json
from original_cover import cell
from original_solver import seed,tail_bounds
from precision_graph import fixed_eval,graph

ROOT=Path(__file__).resolve().parents[1]

def verify_saved_cover(data, canonical):
    if len(data['cover'])!=256:raise ValueError('cover size')
    if data['pairs']!=3:raise ValueError('graph pair count')
    if data['delta_interval']!=['0','1/8192']:raise ValueError('input domain')
    for row,true in zip(data['cover'],canonical):
        if (row['r_lo'],row['r_hi'])!=(true['r_lo'],true['r_hi']):raise ValueError('cover endpoints')
        if not(Q(true['A_upper'])<=Q(row['A_upper'])<10):raise ValueError('residual bound')
        if not(Q(true['B_upper'])<=Q(row['B_upper'])<Q(1,16)):raise ValueError('contraction bound')
    if Q(data['A_upper'])<max(Q(row['A_upper']) for row in data['cover']):raise ValueError('output summary')
    if Q(data['B_upper'])<max(Q(row['B_upper']) for row in data['cover']):raise ValueError('output summary')
    if not(Q(data['A_upper'])<10 and Q(data['B_upper'])<Q(1,16)):raise ValueError('global threshold')
    return True

def main():
    canonical=[cell(i) for i in range(256)]
    data={'cover':canonical,'pairs':3,'delta_interval':['0','1/8192'],
          'A_upper':str(max(Q(x['A_upper']) for x in canonical)),
          'B_upper':str(max(Q(x['B_upper']) for x in canonical))}
    assert verify_saved_cover(data,canonical)
    (ROOT/'results/recomputed_cover.json').write_text(json.dumps(data,indent=2))
    mutations=[]
    def check(name,mutate,expected):
        bad=deepcopy(data);mutate(bad)
        try:verify_saved_cover(bad,canonical)
        except ValueError as exc:
            assert str(exc)==expected
            mutations.append({'name':name,'rejected':True,'diagnostic':str(exc)})
        else:raise AssertionError('invalid certificate accepted: '+name)
    check('understate contraction',lambda x:x['cover'][0].update(B_upper='0'),'contraction bound')
    check('delete cell',lambda x:x['cover'].pop(),'cover size')
    check('gap in cover',lambda x:x['cover'][10].update(r_lo='1/2'),'cover endpoints')
    check('wrong finite graph',lambda x:x.update(pairs=2),'graph pair count')
    check('understate global output',lambda x:x.update(A_upper='0'),'output summary')
    precision=json.loads((ROOT/'results/map_precision.json').read_text())['results']
    probes=[]
    for cert in precision:
        b=cert['bits'];K=cert['pairs'];p=cert['map_working_bits'];C=cert['weighted_width_coefficient']
        for r in (Q(1,4),Q(1,3),Q(1,2),Q(3,4)):
            for h in (13,64,2048):
                d=Q(1,1<<h);t,s,Y=seed(r)
                for u,v in ((Q(0),Q(0)),(Q(-32),Q(256)),(Q(32),Q(-256)),(Q(1,3),Q(-2,7))):
                    out=fixed_eval(r,d,u,v,K,p)
                    exact=graph(r,d,u,v,t,s,Y,K)
                    assert all(x.lo<=z<=x.hi for x,z in zip(out,exact))
                    assert max(out[0].hi-out[0].lo,(out[1].hi-out[1].lo)/8)<=Q(C,1<<p)
                    B=tail_bounds(K);tail=[sum(abs(Y[i][j])*B[j] for j in range(2)) for i in range(2)]
                    tau=Q(1,1<<(b+12))
                    assert max((out[0].hi-out[0].lo)/2+tail[0],((out[1].hi-out[1].lo)/2+tail[1])/8)<=tau
                    probes.append({'b':b,'r':str(r),'h':h,'u':str(u),'v':str(v),'contains_exact_finite_map':True,'accepts_with_tail':True})
    payload={'original_cover_recomputed':True,'mutation_tests':mutations,'exact_graph_probes':probes,
             'mutation_scope':'five schema/bound mutations; not adversarial completeness or formal verification',
             'checker_scope':'recomputes original rational graph; does not trust saved bounds as premises'}
    (ROOT/'results/audit.json').write_text(json.dumps(payload,indent=2))
    print(json.dumps({'mutations_rejected':len(mutations),'exact_graph_probes':len(probes)}),flush=True)

if __name__=='__main__':main()
