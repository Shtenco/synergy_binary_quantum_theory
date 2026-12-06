#!/usr/bin/env python3
"""V26: relabel open V25 maps with explicit Peter-Weyl edge-reversal phase.
Direct E comparisons on triangle inputs. No full B on odd carrier.
"""
import sys,itertools as it,json,math,functools as ft,concurrent.futures as cf
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent
for v in (6,15):sys.path.insert(0,str(ROOT/(f'bqg_v{v}' if (ROOT/f'bqg_v{v}').exists() else f'v{v}')))
from mixed_spin import PW,calc,projected,sectors
from volume_extension_audit import symapply
P=PW;P.apply_volume_tensor_oriented=symapply;projected.cache_clear()
odd=[(s,d) for s,l,o,d in sectors()[0] if sum(s)%2];offsets={};n=0
for s,d in odd:offsets[s]=n;n+=d
tri=[s for s,d in odd if sum(s)==3];ti=[offsets[s] for s in tri]
def sign(p):return (-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])
def move(s,g):
    t=[0]*10
    for e,a in zip(P.EDGES,s):t[P.EIDX[tuple(sorted(g[v] for v in e))]]=a
    return tuple(t)
@ft.lru_cache(None)
def labels(s,v):return P.allowed_k2_t(*P.local_spins(s,v))
@ft.lru_cache(None)
def relabel(s,g,edgephase=True):
    t=move(s,g);ig=np.argsort(g);ds=[len(labels(s,v)) for v in P.VERT];D=math.prod(ds)
    M=np.eye(D).reshape(ds+[D]).transpose(tuple(ig)+(5,)).reshape(D,D);loc=[None]*5
    for v in P.VERT:
        ls=P.local_spins(s,v);lt=P.local_spins(t,g[v]);p=tuple(P.NEIG[v].index(int(ig[w])) for w in P.NEIG[g[v]])
        A=np.stack([P.intertwiner_tensor_cached(ls,k).transpose(p).ravel() for k in labels(s,v)],axis=1)
        B=np.stack([P.intertwiner_tensor_cached(lt,k).ravel() for k in labels(t,g[v])],axis=1)
        loc[g[v]]=B.conj().T@A;assert np.linalg.norm(A-B@loc[g[v]])<1e-10
    K=np.ones((1,1))
    for x in loc:K=np.kron(K,x)
    phase=(-1)**sum(a for (v,w),a in zip(P.EDGES,s) if g[v]>g[w]) if edgephase else 1
    return t,phase*K@M

def read0():
    blocks={}
    for k in range(4):
        with np.load(ROOT/'bqg_v25'/f'odd_part{k}.npz') as z:
            for i,t in enumerate(z['keys']):
                t=tuple(map(int,t));blocks[t]=blocks.get(t,0)+z[f'b{i}']
    with np.load(ROOT/'bqg_v25'/'vacuum_H_open.npz') as z:y={tuple(map(int,t)):z[f'b{i}'].reshape(-1,1) for i,t in enumerate(z['keys'])}
    return blocks,y

def Uof(g,edgephase=True):
    U=np.zeros((62,62),complex)
    for s,d in odd:
        t,M=relabel(s,g,edgephase);U[offsets[t]:offsets[t]+d,offsets[s]:offsets[s]+d]=M
    assert np.linalg.norm(U.conj().T@U-np.eye(62))<1e-10
    return U

def mapped(blocks,y,g,edgephase=True):
    U=Uof(g,edgephase);sg=sign([g[w] for w in P.NEIG[0]]);out={};b={}
    for s,E in blocks.items():
        t,M=relabel(s,g,edgephase);out[t]=sg*M@E@U.conj().T
    for s,z in y.items():
        t,M=relabel(s,g,edgephase);b[t]=sg*M@z
    return out,b,U

def direct(v):
    rows={};paths=0
    for i,s in enumerate(tri):
        a,n=calc(s,v,3);paths+=n
        for t,x in a.items():
            if t not in rows:rows[t]=np.zeros((x.shape[0],10),complex)
            rows[t][:,i:i+1]=x
    keys=sorted(rows);np.savez_compressed(HERE/f'direct_tri{v}.npz',keys=np.array(keys),paths=paths,**{f'b{i}':rows[t] for i,t in enumerate(keys)})
    print('direct node',v,'paths',paths,flush=True);return v

def diff(a,b):return math.sqrt(sum(float(np.linalg.norm(a.get(t,0)-b.get(t,0))**2) for t in a.keys()|b.keys()))
def flatten(A,b):
    aa=[];bb=[]
    for t in sorted(A.keys()|b.keys()):
        d=A[t].shape[0] if t in A else b[t].shape[0];aa.append(A.get(t,np.zeros((d,62),complex)));bb.append(b.get(t,np.zeros((d,1),complex)))
    return np.concatenate(aa),np.concatenate(bb).ravel()
def solve(A,b):
    x,_,r,s=np.linalg.lstsq(A,b,rcond=1e-12);err=np.linalg.norm(A@x-b)
    return dict(rank=int(r),residual=float(err),coefficient_norm=float(np.linalg.norm(x)),min_positive_singular=float(s[r-1]),nullity=int(A.shape[1]-r),coefficients=[[float(t.real),float(t.imag)] for t in x]),x

def run(require_direct=True):
    B,y=read0();tests=[];Es=[];ys=[]
    for v in P.VERT:
        g=list(P.VERT);g[0],g[v]=g[v],g[0];g=tuple(g);a,b,U=mapped(B,y,g);aa,bb=flatten(a,b);Es.append(aa);ys.append(bb)
        if require_direct:
            with np.load(HERE/f'direct_tri{v}.npz') as z:d={tuple(map(int,t)):z[f'b{i}'] for i,t in enumerate(z['keys'])};paths=int(z['paths'])
            e=diff(d,{t:x[:,ti] for t,x in a.items()});a0,b0,_=mapped(B,y,g,False);e0=diff(d,{t:x[:,ti] for t,x in a0.items()});tests.append(dict(node=v,direct_triangle_paths=paths,edge_phase_error=e,no_edge_phase_error=e0,vacuum_norm=float(np.linalg.norm(bb))))
            assert e<1e-9,(v,e,e0)
    stab=[]
    for p in it.permutations(range(1,5)):
        g=(0,)+p;a,b,U=mapped(B,y,g);stab.append((diff(B,a),diff(y,b)))
    print('stabilizer errors',np.max(stab,axis=0),flush=True)
    assert max(max(x) for x in stab)<1e-9,stab
    A=2/3*np.concatenate(Es);b=np.concatenate(ys);r,x=solve(A,b);rt,xt=solve(A[:,ti],b)
    rows=[]
    for v,(e,yv) in enumerate(zip(Es,ys)):
        l,z=solve(2/3*e[:,ti],yv);rows.append(dict(node=v,local_triangle_residual=l['residual'],joint_residual=float(np.linalg.norm(2/3*e@x-yv))))
    gs=list(it.permutations(range(5)));uu={g:Uof(g) for g in gs};gens=[g for g in gs if sum(i!=a for i,a in enumerate(g))==2]
    law=max(np.linalg.norm(uu[g]@uu[h]-uu[tuple(g[i] for i in h)]) for g in gs for h in gens)
    inv=max(np.linalg.norm(u@x-x) for u in uu.values())
    report=dict(scope='Joint even-output vacuum+odd E equation via signed covariance of symmetric local transcription. B vacuum node0 all terms, other nodes by covariance. Not odd-output B or physical kernel.',direct=tests,stabilizer_max_E=max(x[0] for x in stab),stabilizer_max_Bvac=max(x[1] for x in stab),representation_law_max=float(law),joint_full_odd=r,joint_triangles=rt,per_node=rows,joint_solution_S5_invariance_error=float(inv),vacuum_weight_after_normalization=float(1/(1+np.vdot(x,x).real)),triangles=[list(s) for s in tri])
    np.savez_compressed(HERE/'joint_even_maps.npz',A=A,Bvac=b,solution=x,triangle_indices=ti)
    (HERE/'joint_compensation_results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2),flush=True)
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='fast':run(False)
    elif len(sys.argv)>1 and sys.argv[1]=='assemble':run()
    else:
        with cf.ProcessPoolExecutor(max_workers=5) as pool:list(pool.map(direct,range(5)))
        run()
