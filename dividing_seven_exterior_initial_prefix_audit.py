"""Independent valid Vinberg prefix and actual I14 fibre certificate.

The h8 probe is NOT a valid completed Vinberg list.  We independently
enumerate only through ratio8; missing height6 has ratio>=9, so this prefix
is certified.  The elliptic fibre uses only roots in that certified prefix.
"""
from pathlib import Path
import inspect,json
import five_oval_dividing_independent_audit as I
from finite_lattices import dot,mv
from inventory_root_negations import rank
HERE=Path(__file__).resolve().parent

def main():
    src=inspect.getsource(I.replay)
    replacements={
        "f'dividing_oval_atlas_m5_n{n}_plus.json'":"'dividing_seven_exterior_partial_h8_20261119.json'",
        'D.model(5,n)':'D.model(7,0)',
        'phi[i][j]-int(i==j)':'phi[i][j]+int(i==j)',
        "hmax=data['height_limit'];":"hmax=5;",
        "    for x in possible:\n":"    possible=[x for x in possible if F(x[0]**2,x[1])<=8]\n    for x in possible:\n",
        "saved=[(x['height'],-x['norm'],tuple(x['vector'])) for x in data['roots']]":"saved=[(x['height'],-x['norm'],tuple(x['vector'])) for x in data['roots'] if F(x['height']**2,-x['norm'])<=8]",
        "assert last<cutoff and str(last)==data['last_accepted_ratio'] and str(cutoff)==data['first_possible_missing_ratio']":"assert last==8 and cutoff==9",
    }
    for old,new in replacements.items():assert old in src,old;src=src.replace(old,new)
    src=src[:src.index('    cone=verify(')]+"    return dict(n=0,primitive_basis=True,rank=r,independently_replayed_prefix_roots=len(accepted),last_ratio=str(last),first_possible_missing_ratio=str(cutoff),dominant_vectors=len(dominant))\n"
    namespace=dict(I.__dict__)
    exec(compile(src,__file__,'exec'),namespace)
    prefix=namespace['replay'](0)
    data=json.loads((HERE/'dividing_seven_exterior_partial_h8_20261119.json').read_text());g=data['gram'];r=[x['vector'] for x in data['roots']]
    cand=data['partial_branch_recovery']['candidates'][0];f=cand['core'];ss=set(cand['sphere_facets'])
    fibre=[i for i,x in enumerate(r) if dot(g,f,x)==0]
    assert len(fibre)==14 and all(data['roots'][i]['norm']==-2 and I.F(data['roots'][i]['height']**2,2)<=8 for i in fibre)
    assert f==[sum(r[j][i] for j in fibre) for i in range(len(f))]
    assert dot(g,f,f)==0 and rank([r[j] for j in fibre])==14
    assert all(sorted(dot(g,r[i],r[j]) for j in fibre if i!=j)==[0]*11+[1,1] for i in fibre)
    seen={fibre[0]};todo=list(seen)
    while todo:
        i=todo.pop()
        for j in fibre:
            if j not in seen and dot(g,r[i],r[j])==1:seen.add(j);todo.append(j)
    assert len(seen)==14
    assert len(ss)==7 and all(dot(g,r[i],r[j])==0 for i in ss for j in ss if i!=j)
    colours=[]
    for chosen in (ss,set(fibre)-ss):
        branch=[f[i]+sum(r[j][i] for j in chosen) for i in range(len(f))]
        outside=[(j,dot(g,branch,x)) for j,x in enumerate(r[:prefix['independently_replayed_prefix_roots']]) if j not in fibre and data['roots'][j]['norm']==-2]
        colours.append(dict(spheres=sorted(chosen),outside_white_pairings=outside,all_nonbranch_intersections_two=all(v==2 for j,v in outside)))
    assert [z['all_nonbranch_intersections_two'] for z in colours]==[True,False]
    out=dict(status='VALID INITIAL PREFIX AND I14 FIBRE PASSED INDEPENDENTLY',prefix=prefix,
             fibre_root_indices=fibre,fibre_class=f,fibre_components=14,fibre_component_span_rank=14,fibre_root_rank_modulo_F=13,
             multiplicities=[1]*14,branch_colours=colours,
             delta_vertical=False,
             scope='The certified initial roots give actual white irreducible curves under the existing rotated-nef interpretation. Their I14 sum is nef; no complete finite-volume chamber is asserted.')
    (HERE/'dividing_seven_exterior_initial_prefix_audit.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
if __name__=='__main__':main()
