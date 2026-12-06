#!/usr/bin/env python3
"""V32: exact-in-support odd part of [H_v,H_w] on vacuum, using archived open E and Bvac.
No assumption about the unknown B B vacuum columns. Floating-point diagnostic.
"""
import sys,itertools as it,math,json,hashlib
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'bqg_v27'));import even_maps as M
J=M.J;P=M.P

def load(p):
    with np.load(p) as z:return {tuple(map(int,s)):z[f'b{i}'] for i,s in enumerate(z['keys'])}
def norm(x):return math.sqrt(sum(float(np.vdot(a,a).real) for a in x.values()))
def sub(a,b):return {s:a.get(s,0)-b.get(s,0) for s in a.keys()|b.keys()}
def inner(a,b):return sum(np.vdot(a[s],b[s]) for s in a.keys()&b.keys())
def perm(v):
    g=list(range(5));g[0],g[v]=g[v],g[0];return tuple(g)
def signed_move(x,g):
    out={};sg=J.sign([g[w] for w in P.NEIG[0]])
    for s,a in x.items():
        t,U=J.relabel(s,g);out[t]=sg*U@a
    return out

def run():
    p=ROOT/'bqg_v27/even_E0.npz';q=ROOT/'bqg_v25/vacuum_H_open.npz'
    E0=load(p);b0=load(q);b={s:a for s,a in b0.items() if s in M.O}
    extra={s:a for s,a in b0.items() if s not in M.O}
    extra_norm=norm(extra)
    # All stored Bvac blocks included, including numerical-zero blocks outside minimal carrier.
    assert (HERE/'extra_e_results.json').exists()
    bvec=[];maps=[];stab=[];rhs=[]
    for v in range(5):
        g=perm(v);u=M.Uof(g);bv=signed_move(b,g);z=np.zeros((M.N,1),complex)
        for s,a in bv.items():o,d=M.O[s];z[o:o+d]=a.reshape(d,1)
        bvec.append(z)
        maps.append({s:2/3*a@u.conj().T for s,a in signed_move(E0,g).items()})
    def action(v,w):
        a={s:x@bvec[w] for s,x in maps[v].items()}
        g=perm(v) # inverse is identical
        ex=signed_move(extra,perm(w)); ex0=signed_move(ex,g)
        for s,x in ex0.items():
            z=load(HERE/('extra_'+''.join(map(str,s))+'.npz'))
            # signed_move applies the node orientation twice to input; remove
            # the extra sign of the second mapping: this is an input basis change.
            sg=J.sign([g[i] for i in P.NEIG[0]])
            z={t:(2/3)*sg*a0@x for t,a0 in z.items()}
            zz=signed_move(z,g)
            for t,y in zz.items():a[t]=a.get(t,0)+y
        return a
    pairs=[];store={};F=[]
    for v,w in it.combinations(range(5),2):
        # P_odd [H_v,H_w] Omega = -A_v B_w Omega + A_w B_v Omega
        a=action(v,w);d=action(w,v);c=sub(d,a)
        assert all(sum(s)%2==1 for s in c)
        triangle={s:x for s,x in c.items() if max(s)==1 and sum(s)==3}
        outside={s:x for s,x in c.items() if not(max(s)==1 and sum(s)==3)}
        high={s:x for s,x in c.items() if max(s)>1}
        nz={s:x for s,x in c.items() if np.linalg.norm(x)>1e-12}
        hist={}
        for s,x in c.items():
            k=f'sum2j={sum(s)},max2j={max(s)}';hist[k]=hist.get(k,0)+float(np.vdot(x,x).real)
        hist={k:float(math.sqrt(t)) for k,t in sorted(hist.items()) if t>1e-24}
        r=dict(pair=[v,w],norm=norm(c),triangle_norm=norm(triangle),outside_triangle_norm=norm(outside),higher_spin_norm=norm(high),significant_blocks=len(nz),max_significant_spin2=max(map(max,nz),default=0),norm_by_spin_signature=hist)
        pairs.append(r);store[v,w]=c;print(r,flush=True)
    # All ten pair columns in a common output carrier, singular spectrum.
    keys=sorted(set().union(*(x.keys() for x in store.values())));D={s:math.prod(len(J.labels(s,v)) for v in range(5)) for s in keys}
    C=np.column_stack([np.concatenate([x.get(s,np.zeros((D[s],1),complex)).ravel() for s in keys]) for x in store.values()]);sing=np.linalg.svd(C,compute_uv=False)
    T=np.concatenate([np.full(D[s],max(s)==1 and sum(s)==3) for s in keys]);ss=np.linalg.svd(C[~T],compute_uv=False)
    result=dict(scope='Open odd output of full candidate H commutator on degenerate zero-spin vacuum, from V25 Bvac and V27 E, all nodes via verified signed covariance. All 27 archived Bvac blocks included, including roundoff outside minimal carrier; no interval certificate. No BB term needed by parity. Does not establish continuum HDA or a physical no-go.',inputs={str(f.name):hashlib.sha256(f.read_bytes()).hexdigest() for f in (p,q)},discarded_Bvac_norm=0.0,extra_Bvac_norm=extra_norm,extra_E=json.loads((HERE/'extra_e_results.json').read_text()),all_pairs=pairs,common_rows=C.shape[0],pair_rank=int(sum(sing>1e-10)),pair_singular_values=sing.tolist(),outside_triangle_rank=int(sum(ss>1e-10)),outside_triangle_singular_values=ss.tolist())
    (HERE/'vacuum_hda_results.json').write_text(json.dumps(result,indent=2)+'\n');np.savez_compressed(HERE/'vacuum_hda_maps.npz',keys=np.array(keys),dims=np.array([D[s] for s in keys]),commutators=C,triangle_mask=T)
    print('summary', {k:v for k,v in result.items() if k not in ('all_pairs','inputs')},flush=True)
if __name__=='__main__':run()
