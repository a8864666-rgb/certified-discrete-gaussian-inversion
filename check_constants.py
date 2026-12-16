from fractions import Fraction as Q
import json

d=Q(1,8192)
checks=[('tail_Rd',480/(1-8*d**3),Q(481)),
        ('nonzero_residual',-Q(2,3)+481*d,Q(0)),
        ('self_map_fraction',Q(1,2)+Q(1,16),Q(1)),
        ('t_domain',Q(1,4),Q(1,3)-32*d),
        ('s_domain',Q(1,8),Q(3,14)-256*d),
        ('upper_t_domain',3+32*d,Q(4)),
        ('upper_s_domain',Q(1,2)+256*d,Q(1))]
out=[]
for name,lhs,rhs in checks:
    assert lhs<rhs
    out.append({'name':name,'lhs':str(lhs),'rhs':str(rhs),'strict':True})
json.dump(out,open('constant_certificate.json','w'),indent=2)
print('Exact constant checks:',len(out))
