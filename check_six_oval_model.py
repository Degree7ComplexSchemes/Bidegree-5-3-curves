"""Exact rational polynomial certificate for a six-oval zero-white model.

The geometric interpretation is proved in the manuscript. No loop or global
component count is inferred from these identities.
"""
from fractions import Fraction as F
from pathlib import Path
import json

def trim(a):
    a=list(a)
    while len(a)>1 and a[-1]==0:a.pop()
    return a
def add(a,b):return trim([(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))])
def scale(a,c):return trim([x*c for x in a])
def mul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return trim(c)
def power(a,n):
    out=[F(1)]
    for _ in range(n):out=mul(out,a)
    return out
def ev(a,x):
    out=F(0)
    for c in reversed(a):out=out*x+c
    return out
def sign(x):return (x>0)-(x<0)

kappa=F(99,100);e=1-kappa*kappa
k=F(3,2)*e-F(13,256)*e**3;l=F(3,8)*e**2
p=[kappa*kappa,2*e]
w=[kappa**3,2*k-4*l,4*l]
disc=add(power(p,3),scale(power(w,2),-1))
assert disc[0]==0 and len(disc)==5
Q=disc[1:]
tests=[(-1000,1),(0,-1),(F(9,16),-1),(F(11,16),1),
       (F(3,4),1),(F(13,16),1),(F(15,16),-1),(1,-1)]
assert len(Q)==4 and Q[-1]<0
assert all(sign(ev(Q,F(x)))==expected for x,expected in tests)

intervals=[(-1000,0),(F(9,16),F(11,16)),(F(13,16),F(15,16))]
assert all(ev(Q,F(a))*ev(Q,F(b))<0 for a,b in intervals)
assert all(c>0 for c in p+w)
d0=(4*k-8*l-6*kappa*e)/27;d1=8*l/27
assert d0>0 and d1>0

a=[0,F(1)];b=[kappa];c=[0,-F(2,3)*e];d=[d0,0,d1]
rd=[F(0)]
for term in [mul(power(b,2),power(c,2)),scale(mul(a,power(c,3)),-4),
             scale(mul(power(b,3),d),-4),scale(mul(power(a,2),power(d,2)),-27),
             scale(mul(mul(a,b),mul(c,d)),18)]:rd=add(rd,term)
expected=[F(0)]*7
for i,v in enumerate(Q):expected[2*i]=F(4,27)*v
assert trim(rd)==trim(expected)


z=F(3,4);m=e/(3*kappa)
value=m**3*z*z+kappa*m*m*z-F(2,3)*e*m*z+d0+d1*z
assert value<0 and e/(3*kappa)<kappa/3

assert add(power([F(1),0,F(-3)],2),power([0,F(3),0,F(-1)],2))==power([F(1),0,F(1)],3)
out=dict(status='EXACT IDENTITIES AND ROOT ISOLATION PASSED',
         kappa=str(kappa),epsilon=str(e),k=str(k),l=str(l),
         d0=str(d0),d1=str(d1),Q_coefficients=[str(x) for x in Q],
         Q_root_intervals=[[str(a),str(b)] for a,b in intervals],
         sign_tests=[dict(z=str(x),sign=sgn) for x,sgn in tests],
         proper_nodes=3,real_simple_branch_values_of_normalization=12,
         nonreal_simple_branch_values_of_normalization=6,
         normalization_genus=7,normalization_ovals=6,
         real_white_vertices=0,real_black_vertices=0,
         limitation='This is a starting model and topology certificate, not a reflection path or a wall upper bound.')
Path(__file__).with_name('six_oval_model.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
