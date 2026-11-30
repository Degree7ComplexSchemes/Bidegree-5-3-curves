"""Independent replay of the exported elliptic seven-cycle; no constructor used."""
from pathlib import Path
from fractions import Fraction as F
from math import gcd
import json
import dividing_oval_atlas_probe as D
from finite_lattices import dot,mv,integer_kernel
from fold_models import determinant
from inventory_root_negations import inv,rank
from check_equivariant_A3 import product
HERE=Path(__file__).resolve().parent

def lin(b,x):return [sum(x[j]*b[j][i] for j in range(len(b))) for i in range(len(b[0]))]
def coord(b,x):
    ids=[];rows=[]
    for i in range(len(x)):
        row=[v[i] for v in b]
        if rank(rows+[row])>len(rows):rows.append(row);ids.append(i)
        if len(rows)==len(b):break
    ans=mv(inv(rows),[x[i] for i in ids]);assert lin(b,ans)==x;return ans
def compare_primitive(b,c):
    t=[coord(b,x) for x in c]
    assert len(b)==len(c) and all(v.denominator==1 for row in t for v in row) and abs(determinant(t))==1

def main():
    a=json.loads((HERE/'five_oval_dividing_seven_elliptic_lattice.json').read_text())
    p=json.loads((HERE/'dividing_seven_exterior_partial_h8_20261119.json').read_text())
    m,phi,delta=D.model(7,0);eta=product(m.tau,phi)
    B=a['P_basis'];G=a['P_gram'];TP=a['translation_P_matrix'];T=a['translation_full22_matrix']
    fresh=integer_kernel([[eta[i][j]-int(i==j) for j in range(22)] for i in range(22)])
    compare_primitive(fresh,B)
    assert G==[[dot(m.GL,x,y) for y in B] for x in B] and abs(determinant(G))==8
    f=a['F'];de=a['delta'];o=a['zero_section'];q=a['u_section'];C=a['I14_roots']
    assert lin(B,f)==a['F_full22'] and lin(B,de)==delta==a['delta_full22']
    assert gcd(*(int(z) for z in mv(G,f)))==1
    assert dot(G,f,f)==0 and dot(G,o,o)==dot(G,q,q)==-2 and dot(G,f,o)==dot(G,f,q)==1
    assert [sum(c[i] for c in C) for i in range(17)]==f
    assert all(dot(G,de,c)==0 for c in C)
    assert [dot(G,o,c) for c in C]==[1]+[0]*13
    hit=[dot(G,q,c) for c in C];assert hit==[int(i==a['u_component_index']) for i in range(14)]
    assert a['u_component_index']==6
    assert all(coord(B,lin(p['basis'],p['roots'][j]['vector']))==c for j,c in zip(a['I14_root_ids'],C))
    N=integer_kernel([mv(G,f),mv(G,o)]);compare_primitive(N,a['frame_basis'])
    W=integer_kernel([mv(G,x) for x in [f,o]+C[1:]]);compare_primitive(W,a['narrow_MW_basis'])
    assert abs(determinant([[dot(G,x,y) for y in N] for x in N]))==8
    assert abs(determinant([[dot(G,x,y) for y in C[1:]] for x in C[1:]]))==14
    assert abs(determinant([[-dot(G,x,y) for y in W] for x in W]))==28
    assert abs(determinant([f,[x+y for x,y in zip(o,f)]]+C[1:]+W))==7
    red=a['narrow_reduced_basis'];assert [[-dot(G,x,y) for y in red] for x in red]==[[4,2],[2,8]]
    u=list(map(F,a['u_Shioda']));assert -dot(G,u,u)==F(4,7) and dot(G,u,de)==0
    assert all(u[i]==F(red[0][i]-2*red[1][i],7) for i in range(17))
    assert determinant(T)==determinant(TP)==1 and all(type(x)==int for row in T for x in row)
    assert [[dot(m.GL,x,y) for y in zip(*T)] for x in zip(*T)]==m.GL
    assert [[dot(G,x,y) for y in zip(*TP)] for x in zip(*TP)]==G
    assert product(T,m.tau)==product(m.tau,T) and product(T,phi)==product(phi,T)
    assert all(mv(T,s)==s for s in m.Scols)
    assert mv(TP,f)==f and mv(TP,de)==de and mv(TP,o)==q
    assert all(mv(TP,c)==C[(i+6)%14] for i,c in enumerate(C))
    assert all(mv(TP,w)==[w[i]-dot(G,w,u)*f[i] for i in range(17)] for w in W)
    assert all(mv(T,b)==lin(B,mv(TP,[int(i==j) for i in range(17)])) for j,b in enumerate(B))
    Teta=integer_kernel([[eta[i][j]+int(i==j) for j in range(22)] for i in range(22)])
    assert len(Teta)==5 and all(mv(T,x)==x for x in Teta)
    ss=p['partial_branch_recovery']['candidates'][0]['sphere_facets'];mapping={}
    for i in ss:
        image=mv(T,lin(p['basis'],p['roots'][i]['vector']))
        match=[j for j in ss if image==lin(p['basis'],p['roots'][j]['vector'])];assert len(match)==1
        mapping[i]=match[0]
    orbit=[];z=ss[0]
    while z not in orbit:orbit.append(z);z=mapping[z]
    assert len(orbit)==7 and z==orbit[0] and mapping=={int(k):v for k,v in a['sphere_translation'].items()}
    out=dict(status='INDEPENDENT FULL22 ELLIPTIC TRANSLATION REPLAY PASSED',P_primitive=True,P_rank=17,P_det=8,
             F_divisibility=1,root_frame='A13',frame_det=8,narrow_height_gram=[[4,2],[2,8]],narrow_index=7,
             section_component=6,u_height='4/7',u_delta_pair=0,translation_integral=True,translation_det=1,
             full_GL_isometry=True,fixes_S_pointwise=True,commutes_tau_phi=True,fixes_transcendental_eta_pointwise=True,
             sphere_permutation=mapping,sphere_seven_cycle=orbit,
             scope='Arithmetic replay of the raw exported translation, independent of its construction. Actual I14 effectivity/nefness and the source period loop are justified in the companion geometric report.')
    (HERE/'dividing_seven_translation_independent.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
if __name__=='__main__':main()
