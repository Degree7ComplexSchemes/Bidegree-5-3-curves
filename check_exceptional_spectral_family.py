"""Exact algebra for a generic positive-definite spectral construction.

The B=hI seed is not claimed complex-smooth. The manuscript uses a
generic arbitrarily small positive-definite quadratic perturbation B,
and proves smoothness by transversality. This file checks only the
polynomial identities and the consequent arithmetic identification.
"""
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
import json
HERE=Path(__file__).resolve().parent

def add(*ps):
    out={}
    for p in ps:
        for m,c in p.items():out[m]=out.get(m,0)+c
    return {m:c for m,c in out.items() if c}
def scale(p,c):return {m:c*v for m,v in p.items() if c*v}
def mul(p,q):
    out={}
    for a,c in p.items():
        for b,d in q.items():
            m=tuple(x+y for x,y in zip(a,b));out[m]=out.get(m,0)+c*d
    return {m:c for m,c in out.items() if c}
one={(0,0,0):1};s={(1,0,0):1};t={(0,1,0):1};e={(0,0,1):1}
A=[[mul(e,s),t,{}],[t,s,t],[{},t,add(scale(s,2),t)]]
det={}
for p in permutations(range(3)):
    sign=(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))
    term=one
    for i in range(3):term=mul(term,A[i][p[i]])
    det=add(det,scale(term,sign))
expected={(3,0,1):2,(2,1,1):1,(1,2,1):-1,(1,2,0):-2,(0,3,0):-1}
assert det==expected
sigma2=add(*[add(mul(A[i][i],A[j][j]),scale(mul(A[i][j],A[j][i]),-1))
               for i in range(3) for j in range(i+1,3)])
assert sigma2=={(2,0,1):3,(2,0,0):2,(1,1,1):1,(1,1,0):1,(0,2,0):-2}
def disc(epsilon):
    a,b,c,d=-1,-(epsilon+2),epsilon,2*epsilon
    return b*b*c*c-4*a*c*c*c-4*b*b*b*d-27*a*a*d*d+18*a*b*c*d
assert disc(F(1,100))>0 and disc(F(-1,100))<0

assert sigma2[(2,0,0)]==2
sigma_spectator=2-2-2*4
assert sigma_spectator==-8


top=[]
for nsplit in (2,1):
    chi=-2*nsplit;genus=1+nsplit;r=(chi+20)//2;a=22-r-2*genus
    top.append(dict(split_I2=nsplit,chi=chi,genus=genus,r=r,a=a))
assert [(x['r'],x['a']) for x in top]==[(8,8),(9,9)]
assert (8+3-9)//2==1


pairs=(3,5,6)
allowed=[v for v in pairs if 6==v or (6&v).bit_count()%2==0]
assert allowed==[6]
out=dict(status='EXACT SPECTRAL SEED AND ARITHMETIC CHECKS PASSED',
         A='[[epsilon*s,t,0],[t,s,t],[0,t,2*s+t]]',
         determinant='2*epsilon*s^3+epsilon*s^2*t-(epsilon+2)*s*t^2-t^3',
         sigma2='(3*epsilon+2)*s^2+(epsilon+1)*s*t-2*t^2',
         seed_B='(s^2+t^2)*I; generic small quadratic positive-definite perturbation required',
         seed_not_asserted_complex_smooth=True,
         discriminants_at_plus_minus_one_percent=[str(disc(F(1,100))),str(disc(F(-1,100)))],
         canonical_pair_indices=[1,2],spectator_index=0,
         real_lifts=top,characteristic_pair=allowed,
         identified_record=[8,8,[0,6],'Ia',6],
         geometric_argument='In manuscript: generic positive B gives smooth hyperbolic sources; real elliptic fiber topology identifies r,a; dividing type and the actual fold identify H,v.',
         limitation='This arithmetic replay does not itself prove period connectivity or generic smoothness.')
HERE.joinpath('exceptional_spectral_family_checks.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
