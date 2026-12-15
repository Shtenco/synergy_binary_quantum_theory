"""V12 exact support proof for the union of two separate infinite half carriers.
Not the Cartesian product of the two half carriers. Uses the unchanged V11
remote E inverse and signed-root covariance, and (for anchor elimination) B.
"""
import itertools as it,json
from pathlib import Path
import frontier as F
import all_root_support as A
from parallel_E import planes,transverse
H=Path(__file__).parent
edges={b:{i for i,(v,w) in enumerate(F.ED) if bool(v&8)==bool(w&8)==bool(b)} for b in (0,1)}
assert len(edges[0])==len(edges[1])==12 and not edges[0]&edges[1]
allidx=set(range(32))
tr={b:edges[b]&transverse for b in (0,1)}
pl={b:[p for p in planes if set(p)<=edges[b]] for b in (0,1)}

def half(s,b):return all(s[k]==1 for k in allidx-edges[b])
def product(s):return all(s[k]==1 for k in transverse) and all(len({s[k] for k in p})==1 for p in planes)
def root_checks(b):
    out=[]
    for v in F.V:
        if bool(v&8)==bool(b):continue
        es,bs=A.ops(v);delta={k:1 for k,_ in es[1,2]};frozen=allidx-edges[b]
        def match(o):
            d=dict(o);return all(delta.get(k,0) in d.get(k,(0,)) for k in frozen)
        assert set(delta)<=frozen
        assert [q for q,o in es.items() if match(o)]==[(1,2)]
        assert not [o for o in bs if match(o)]
        star={F.edge(v^8,w^8) for w in (v^1,v^2,v^4)}
        hit={k for o in es.values() for k,_ in o}&edges[b]
        assert hit==star
        # B has no support beyond union of the same E squares.
        assert {k for o in bs for k,_ in o}&edges[b]==star
        out.append((v,star))
    for k in tr[b]:assert any(k not in st for v,st in out)
    for p in pl[b]:assert any(not set(p)&st for v,st in out)
    return out

def good_roots(z,b,roots):
    assert half(z,b) and not product(z)
    out=[]
    for v,star in roots:
        p_blocked=any(z[k]!=1 for k in tr[b]-star) or any(len({z[k] for k in p if k not in star})>1 for p in pl[b])
        other_blocked=any(z[k]!=1 for k in edges[b]-star)
        if p_blocked and other_blocked:out.append(v)
    assert out
    return out

def main():
    roots={b:root_checks(b) for b in (0,1)}
    j=json.loads((H/'parallel_B_results.json').read_text());s,t=tuple(j['s']),tuple(j['t']);es=set(F.outputs(t,F.EOP.values()));bs=set(F.outputs(t,F.BOP));assert (len(es),len(bs))==(96,2607)
    inside=[(z,b,op) for op,ss in [('E',es),('B',bs)] for z in ss-{s} for b in (0,1) if half(z,b)]
    assert len({z for z,_,_ in inside})==len(inside)
    rows=[]
    for z,b,op in sorted(inside):
        assert not product(z);rr=good_roots(z,b,roots[b]);v=rr[0];e,bops=A.ops(v);tar=list(z)
        for k,_ in e[1,2]:tar[k]=2
        tar=tuple(tar);assert F.dim(tar)
        # Direct reverse-support check without a spin cutoff.
        predE={x for x in F.outputs(tar,e.values()) if product(x) or half(x,0) or half(x,1)}
        predB={x for x in F.outputs(tar,bops) if product(x) or half(x,0) or half(x,1)}
        assert predE=={z} and not predB
        rows.append(dict(sector=F.key(z),half=b,operator=op,root=v,valid_roots=rr))
    # Universal proof: a nonunit transverse edge or a nonuniform plane is
    # outside a chosen opposite root star; this blocks P AND the other half.
    # For a nonuniform plane, at least one of its unchanged labels is nonunit.
    r=dict(scope=__doc__,roots_checked=sum(map(len,roots.values())),structural_pattern_checks=sum(len(tr[b])+len(pl[b]) for b in (0,1)),E_reverse=len(es),B_reverse=len(bs),excluded_E=sum(x['operator']=='E' for x in rows),excluded_B=sum(x['operator']=='B' for x in rows),excluded_total=len(rows),excluded_by_half={str(b):sum(x['half']==b for x in rows) for b in (0,1)},remaining_E=len(es)-sum(x['operator']=='E' for x in rows),remaining_B=len(bs)-1-sum(x['operator']=='B' for x in rows),rows=rows)
    (H/'two_half_results.json').write_text(json.dumps(r,indent=2)+'\n');print({k:v for k,v in r.items() if k!='rows'})
if __name__=='__main__':main()
