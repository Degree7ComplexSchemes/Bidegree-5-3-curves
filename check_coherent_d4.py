"""Exact polynomial certificate for the audited coherent D4 smoothing.

The real spectral argument and gluing of complex halves are proofs in
the manuscript. These polynomial identities do not replace those proofs.
"""
from itertools import permutations
from pathlib import Path
import json


def add(a,b):
    c=a.copy()
    for k,x in b.items():c[k]=c.get(k,0)+x
    return {k:x for k,x in c.items() if x}
def scale(a,n):return {k:n*x for k,x in a.items() if n*x}
def mul(a,b):
    c={}
    for k,x in a.items():
        for l,y in b.items():
            m=tuple(p+q for p,q in zip(k,l));c[m]=c.get(m,0)+x*y
    return {k:x for k,x in c.items() if x}
def diff(a,i):
    c={}
    for k,x in a.items():
        if k[i]:
            l=list(k);l[i]-=1;c[tuple(l)]=x*k[i]
    return c
u={(1,0,0):1};v={(0,1,0):1};t={(0,0,1):1};one={(0,0,0):1}
f=add(mul(add(v,scale(t,-1)),add(mul(v,v),scale(mul(u,u),-1))),
      scale(mul(mul(t,t),v),-2))
M=[[add(v,u),scale(t,-1),{}],
   [scale(t,-1),add(v,scale(t,-1)),scale(t,-1)],
   [{},scale(t,-1),add(v,scale(u,-1))]]
det={}
for p in permutations(range(3)):
    term=one
    for i in range(3):term=mul(term,M[i][p[i]])
    inv=sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))
    det=add(det,scale(term,(-1)**inv))
assert det==f
assert diff(f,0)==scale(mul(u,add(v,scale(t,-1))),-2)
f_u0={k:x for k,x in f.items() if not k[0]}
assert f_u0==mul(v,mul(add(v,scale(t,-2)),add(v,t)))
f_vt={}
for (i,j,k),c in f.items(): f_vt=add(f_vt,{(i,0,j+k):c})
assert f_vt=={(0,0,3):-2}

leading={k:c for k,c in f.items() if k[2]==0}
def ev(a,U,V,T):return sum(c*U**i*V**j*T**k for (i,j,k),c in a.items())
for U,V in ((1,0),(1,1),(1,-1)):
    assert ev(leading,U,V,0)==0
    assert (ev(diff(leading,0),U,V,0),ev(diff(leading,1),U,V,0))!=(0,0)
answer=dict(status='EXACT COHERENT D4 POLYNOMIAL CHECKS PASSED',
 determinant_identity=True,complex_smoothness_cases=['u=0: v=0,2t,-t are simple',
 'v=t: polynomial is -2t^3'],three_smooth_infinity_points=True,
 geometric_arguments='Simple real Jacobi spectrum; maximum-principle half-gluing; two-jet versality, all proved in manuscript.',
 scope='Audits the three-oval sign proof. Does not prove other contact graph cycles.')
Path(__file__).with_name('coherent_d4_checks.json').write_text(json.dumps(answer,indent=2))
print(json.dumps(answer,indent=2))
