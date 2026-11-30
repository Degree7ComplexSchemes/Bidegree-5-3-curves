"""Positive-only full-chamber witnesses for 111 parents.

Matching factors stabilize an exact A2 positive system, using Schreier
generators and adjusted full-diagram automorphisms. Nonmatching factors
use the W2 chamber stabilizer. Root lists and period reconstruction remain
inherited inputs; negative classifications are deliberately not asserted.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import deque
import sys,json
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'bidegree53_marked_gluing_20261020'))
import enumerate_oval_orientation as O
from enumerate_orientation_stabilizers import lin,inverse,embedding_H,span2,QForm,isometry

def full_autos(r,a):
    roots,basis,dot,ib,q,ambient,cls=O.getmodel(r,a)
    chosen=[]
    for key,x in roots.items():
        if O.rank([roots[k] for k in chosen]+[x])>len(chosen):chosen.append(key)
        if len(chosen)==r:break
    assert len(chosen)==r
    ir=O.inv([[roots[t][i] for t in chosen] for i in range(r)])
    out={}
    for auto in O.graph_autos(roots,dot):
        def d(x):
            co=O.mv(ir,x)
            return tuple(sum(co[j]*roots[auto[t]][i] for j,t in enumerate(chosen)) for i in range(r))
        if not all(all(t.denominator==1 for t in O.mv(ib,d(b))) for b in basis):continue
        assert all(d(x)==roots[auto[k]] for k,x in roots.items())
        positive=(F(1),F(1))+(F(0),)*(r-2) if r!=a else (F(1),)+(F(0),)*(r-1)
        if dot(positive,d(positive))<=0:continue
        images=tuple(cls(d(ambient(tuple(F(t,2) for t in O.bits(rad,r))))) for rad in q.rad)
        out[images]=auto
    return out

def a2_stabilizer(r,a,classes):
    roots,basis,dot,ib,q,ambient,cls=O.getmodel(r,a)
    black=[x for x in roots.values() if dot(x,x)==-4]
    def reflect(x,t):return tuple(v+dot(x,t)/2*w for v,w in zip(x,t))
    def trans(c):return tuple((1<<j)^c if q.b(1<<j,c) else 1<<j for j in range(q.n))
    ident=tuple(1<<j for j in range(q.n))
    blackmaps=[trans(cls(tuple(t/2 for t in x))) for x in black]
    allroots=set(black);todo=list(black)
    while todo:
        x=todo.pop()
        for b in black:
            y=reflect(x,b)
            if y not in allroots:allroots.add(y);todo.append(y)
    matched=[x for x in allroots if cls(tuple(t/2 for t in x)) in classes]
    assert len(matched)==6
    ig=O.inv([[dot(x,y) for y in black] for x in black])
    positive=tuple(sorted(x for x in matched if all(c>=0 for c in O.mv(ig,[dot(x,b) for b in black]))))
    assert len(positive)==3
    orbit={positive:ident};todo=deque([positive])
    while todo:
        x=todo.popleft()
        for b,g in zip(black,blackmaps):
            y=tuple(sorted(reflect(t,b) for t in x))
            if y not in orbit:orbit[y]=O.comp(g,orbit[x]);todo.append(y)
    gens=[]
    for x,tx in orbit.items():
        for b,g in zip(black,blackmaps):
            y=tuple(sorted(reflect(t,b) for t in x))
            gens.append(O.comp(inverse(orbit[y]),O.comp(g,tx)))
    chosen=[]
    for name,x in roots.items():
        if O.rank([roots[t] for t in chosen]+[x])>len(chosen):chosen.append(name)
        if len(chosen)==r:break
    ir=O.inv([[roots[t][i] for t in chosen] for i in range(r)])
    adjusted=0
    for g,auto in full_autos(r,a).items():
        def d(x):
            co=O.mv(ir,x)
            return tuple(sum(co[j]*roots[auto[t]][i] for j,t in enumerate(chosen)) for i in range(r))
        image=tuple(sorted(d(x) for x in positive))
        if image in orbit:
            gens.append(O.comp(inverse(orbit[image]),g));adjusted+=1
    group=O.closure(gens,q.n)
    assert all({lin(c,g) for c in classes}==set(classes) for g in group)
    detail=dict(kind='exact A2 positive-system Schreier stabilizer',signed_black_roots=len(allroots),
                positive_matching_roots=[[str(t) for t in x] for x in positive],
                positive_system_orbit=len(orbit),schreier_generators=len(gens),
                adjusted_full_diagrams=adjusted,finite_image_order=len(group))
    return {g:detail for g in group}

def case(A,B):
    O.set_delta(dict(first=A,second=B))
    r,a,H,typ,v=A
    def getq(r,a):
        if a==0:return QForm([0])
        if a==1:return QForm([0,1 if (2-r)%8==1 else 3])
        return O.getq(r,a)
    qp=getq(r,a);qm=getq(B[0],B[1])
    hb,images,embed=embedding_H(H,typ,v,qp)
    glues=[h|(embed[h]<<3) for h in hb];G=span2(glues)
    def qtot(x):return (-(x&7).bit_count()+qp.q[x>>3])%4
    def bil(x,y):return ((qtot(x^y)-qtot(x)-qtot(y))%4)//2
    orth=[x for x in range(1<<(3+a)) if all(not bil(x,g) for g in glues)]
    span=set(G);tb=[]
    for x in orth:
        if x not in span:
            tb.append(x);span|={z^x for z in list(span)}
    coords={}
    for x in range(1<<len(tb)):
        for g in G:coords[lin(x,tb)^g]=x
    qt=QForm([(-qtot(lin(x,tb)))%4 for x in range(1<<len(tb))])
    iso=tuple(isometry(qt,qm));ii=inverse(iso)
    hp=[h for h in H if h and h.bit_count()==2]
    hq=[h for h in (3,5,6) if all((h&z).bit_count()%2==0 for z in H)]
    assert sorted([len(hp),len(hq)])==[0,3]
    cp=[embed[h] for h in hp];cm=[lin(coords[h],iso) for h in hq]
    def group(r,a,q,c):
        if c:return a2_stabilizer(r,a,c)
        if a<=1:return {tuple(1<<j for j in range(a)):{'kind':'identity; entire discriminant group trivial'}}
        if (r,a)==(2,2) and q.char==0:
            maps={(i,j):{'kind':'U(2) identity or hyperbolic-basis exchange'}
                  for i in (1,2,3) for j in (1,2,3) if i!=j
                  and all(q.q[lin(x,(i,j))]==q.q[x] for x in range(4))}
            assert len(maps)==2
            return maps
        return {g:{} for g in O.factor_group(r,a)[0]}
    gp=group(r,a,qp,cp);gm=group(B[0],B[1],qm,cm)
    witnesses=[]
    for swapped in (3,5,6):
        ends=[1<<i for i in range(3) if swapped>>i&1]
        def s(x):return x^swapped if bool(x&ends[0])!=bool(x&ends[1]) else x
        for p,pa in gp.items():
            if any(lin(embed[h],p)!=embed[s(h)] for h in H):continue
            ans=[]
            for j in range(qm.n):
                x=lin(ii[j],tb);y=s(x&7)|(lin(x>>3,p)<<3)
                ans.append(lin(coords[y],iso))
            m=tuple(ans)
            if m not in gm:continue
            assert set(lin(c,p) for c in cp)==set(cp)
            assert set(lin(c,m) for c in cm)==set(cm)
            for x in orth:
                y=s(x&7)|(lin(x>>3,p)<<3)
                assert lin(lin(coords[x],iso),m)==lin(coords[y],iso)
            witnesses.append(dict(swapped=swapped,P=p,M=m,P_stabilizer_certificate=pa,M_stabilizer_certificate=gm[m],
                                  explicit_P_diagram=full_autos(r,a).get(p) if cp else None,
                                  explicit_M_diagram=full_autos(B[0],B[1]).get(m) if cm else None))
            break
    return dict(first=A,second=B,P_matching_classes=cp,M_matching_classes=cm,
                tested_groups=[len(gp),len(gm)],witnesses=witnesses,
                scope='Positive-only use: exact matching-factor A2 positive-system stabilizers; missing witness is not asserted as a geometric split proof.')

rows=[([2,0,[0],'0',0],[15,3,list(range(8)),'Ia',7]),
      ([7,3,[0,7],'Ia',7],[10,4,[0,3,5,6],'0',0]),
      ([6,4,[0,3,5,6],'0',0],[11,3,[0,7],'Ia',7]),
      ([3,1,[0,7],'Ia',7],[14,2,[0,3,5,6],'0',0]),
      ([6,2,[0,3,5,6],'0',0],[11,1,[0,7],'Ia',7]),
      ([7,3,list(range(8)),'Ia',7],[10,0,[0],'0',0]),
      ([2,2,[0],'0',0],[15,5,list(range(8)),'Ia',7]),
      ([4,4,[0,7],'Ib',-1],[13,5,[0,3,5,6],'Ib',-1]),
      ([2,2,[0,7],'Ib',-1],[15,3,[0,3,5,6],'Ib',-1])]
out=[]
for A,B in rows:
    z=case(A,B);out.append(z);print(json.dumps(z),flush=True)
(HERE/'111_odd_loop_probe.json').write_text(json.dumps(out,indent=2))
