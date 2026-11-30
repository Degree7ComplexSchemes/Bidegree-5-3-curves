"""Exact arithmetic inputs for the hyperbolic marked-sector upper bound.

The geometric input is the existing parent realization/connectedness,
period-facet reconstruction, and free23. This verifies the new applications
to the TWO hyperbolic transverse parents; it does not infer paths from an
abstract finite quadratic-form symmetry.
"""
from pathlib import Path
from itertools import permutations, combinations
import sys, json

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
GLUING = RESEARCH/'bidegree53_marked_gluing_20261020'
DATA = RESEARCH/'bidegree53_lower_bound_audit_20261019'
sys.path.insert(0, str(GLUING))
import enumerate_oval_orientation as O

def key(r): return r[0],r[1],tuple(r[2]),r[3],r[4]
def bits(x,p): return sum(((x>>i)&1)<<p[i] for i in range(3))
def perm(r,p):
    r,a,h,t,v=key(r)
    return r,a,tuple(sorted(bits(x,p) for x in h)),t,bits(v,p) if v>=0 else v
def mv(A,v): return [sum(a*b for a,b in zip(row,v)) for row in A]
def dot(G,u,v): return sum(a*b for a,b in zip(u,mv(G,v)))
def add(u,v,k=1): return [a+k*b for a,b in zip(u,v)]

screen=json.loads((DATA/'closed_sources_screen.json').read_text())['all_models']
two_dividing=[x for x in screen if x['first']['n']==2 and x['first']['record'][3]!='Ib']
A=(7,7,(0,7),'Ia',7)
B_unlabelled=(8,8,(0,3),'Ia',3)
one_oval=(8,8,(0,1,2,3),'Ia',3)
assert {key(x['key']) for x in two_dividing}=={A,B_unlabelled,one_oval}
hyperbolic=[x for x in two_dividing if key(x['key']) in (A,B_unlabelled)]
assert all(x['first']['spheres']==x['second']['spheres']==0 for x in hyperbolic)
excluded=next(x for x in two_dividing if key(x['key'])==one_oval)
assert excluded['second']['spheres']==1



a_row=next(x for x in hyperbolic if key(x['key'])==A)
assert all(perm(a_row['key'],p)==A for p in permutations(range(3)))
bank={key(x['row']):x for x in json.loads((DATA/'unmarked_matrix_bank.json').read_text())['records']}
witness={key(x['row']):x for x in json.loads((DATA/'nonclosed_root_witnesses.json').read_text())['witnesses']}
b,w=bank[A],witness[A]
assert w['matching_root_found'] and w['eigenspace']=='M'
G,phi,tau,S=[b[t] for t in ('gram','phi','tau','S_columns')]
mu=w['mu'];i,j=w['pair'];delta=add(S[i+2],S[j+2],-1)
assert dot(G,mu,mu)==dot(G,delta,delta)==-4 and dot(G,mu,delta)==0
assert all((x+y)%2==0 for x,y in zip(delta,mu))
alpha=[(x+y)//2 for x,y in zip(delta,mu)]
beta=[(-x+y)//2 for x,y in zip(delta,mu)]
assert dot(G,alpha,alpha)==dot(G,beta,beta)==-2 and dot(G,alpha,beta)==0
def reflection(v,r): return add(v,r,dot(G,v,r))
def lift(v): return reflection(reflection(v,beta),alpha)
for k,s in enumerate(S):
    assert lift(s)==(S[j+2] if k==i+2 else S[i+2] if k==j+2 else s)
for k in range(22):
    e=[int(k==l) for l in range(22)]
    assert lift(lift(e))==e
    assert lift(mv(phi,e))==mv(phi,lift(e))
    assert lift(mv(tau,e))==mv(tau,lift(e))
assert all((set(range(3))-{i}) | (set(range(3))-{j})==set(range(3))
           for i,j in combinations(range(3),2))




row=dict(first=[8,8,[0,6],'Ia',6],second=[9,9,[0,1,6,7],'Ia',1],
         type='hyperbolic',ovals=0,spectator=1,matching_factor='BOTH')
assert any(perm(B_unlabelled,p)==key(row['first']) for p in permutations(range(3)))
O.set_delta(row)
certificate=O.case(20,row)
assert certificate['orientation_components']==1
assert certificate['H_images']==[255]
assert (2*(1-7))%16==4 and (-4)%16==12
assert certificate['endpoint_exchange_witness']['P']==tuple(1<<i for i in range(8))
tail=json.loads((GLUING/'diagonal_tail_orientation_checks.json').read_text())['cases'][1]
assert tail['black_root_system']=='E8' and tail['black_roots']==240
assert tail['all_value_one_classes_covered'] and tail['roots_per_class']==2
assert tail['central_discriminant_action']=='identity' and tail['matching_root_fixed']
deck=dict(row,first=row['second'],second=row['first'])
O.set_delta(deck)
deck_certificate=O.case(20,deck)
assert deck_certificate['orientation_components']==1

signs=json.loads((GLUING/'three_oval_sign_calibration.json').read_text())
ovals=json.loads((GLUING/'oval_orientation_enumeration.json').read_text())
longs=json.loads((GLUING/'orientation_stabilizer_enumeration.json').read_text())
assert signs['dividing_three_oval_cycle_rank']==1
assert sum(x['incidence'] for x in ovals['table'])==61
assert sum(x['orientation_components'] for x in longs['cases'])==46
oval_upper=10+61-1
u_upper=12+46+oval_upper+3
w_upper=2*u_upper-6
assert (oval_upper,u_upper,w_upper)==(70,131,256)

out=dict(status='HYPERBOLIC SECTOR INPUT CHECKS PASSED',
         conditional_inputs=['geometric identifications of A and B as hyperbolic',
                             'parent realization and fixed-scroll chamber reconstruction',
                             'free23 hyperbolic unpointed connectedness',
                             'facet-label generation and ordinary-contact realization'],
         exhaustive_dividing_two_component_records=[x['key'] for x in two_dividing],
         excluded_nonhyperbolic_one_oval_record=list(one_oval),
         hyperbolic_transverse_parents=[x['key'] for x in hyperbolic],
         A=dict(record=a_row['key'],deck=a_row['second']['record'],
                all_S3_permutations_preserve_record=True,matching_root=w,
                integral_endpoint_reflection_checked=True,
                two_distinct_dying_arcs_cover_all_persistent_marks=True),
         B=dict(first=certificate,deck=deck_certificate,
                P_matching_class=255,P_matching_root_absent_mod16=True,
                M_matching_root_class_supported_by_E8_certificate=True,
                fixed_scroll_parent_components=1),
         geometric_argument='Degree-one marks escape A using two different contact facets and join via the three-arc excursion argument. B degree-one marks escape via its degree-two contact. Every degree-two mark with no canonical puncture reaches the persistent side at the first degree-two-pair birth along an unpointed path to B; B has at most two punctured-circle pieces.',
         conditional_U_degree_one=1,conditional_U_degree_two=2,
         conditional_U_hyperbolic=3,conditional_W_hyperbolic=6,
         conditional_global_enclosure=dict(U=[83,u_upper],W=[160,w_upper],
            additional_inputs='61 oval incidence edges, ten connected unpunctured oval rows, the one three-oval cycle, exact 58 long families, six distinct odd-framing loops'),
         limitation='The marked paths are proved geometrically in the manuscript, not certified by these arithmetic checks alone.')
(HERE/'hyperbolic_sector_checks.json').write_text(json.dumps(out,indent=2))
print(json.dumps({k:v for k,v in out.items() if k not in ('A','B')},indent=2))
