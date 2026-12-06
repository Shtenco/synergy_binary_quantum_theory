#!/usr/bin/env python3
"""Finite-output test with all possible even preimages. Numerical, not interval-certified."""
import sys,math,json,time,concurrent.futures as cf,functools as ft
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'bqg_v28'));import second_joint as S
J=S.J;P=S.P
@ft.lru_cache(None)
def outorbit(q):
    orbit={};stab=[]
    for g in S.G4:
        t=J.move(q,g);orbit.setdefault(t,g)
        if t==q:stab.append(g)
    M=sum(J.sign(g)*J.relabel(q,g)[1] for g in stab)/len(stab)
    ev,U=np.linalg.eigh((M+M.conj().T)/2)
    assert np.linalg.norm(M@M-M)<1e-10
    return orbit,U[:,ev>.5]/math.sqrt(len(orbit))
def canon4(q):return min(J.move(q,g) for g in S.G4)
def compute(q):
    orbit,W=outorbit(q);D=W.shape[1];assert D
    st=time.monotonic();A,paths=J.calc(q,0,max(q)+2)
    allowed=set(S.inverse_support(q));assert set(A)<=allowed
    # A0 is self-adjoint. P_S5 E0 on full signed S4 orbit equals |orbit| times P_S5 E0 on representative.
    blocks={}
    for t,M in A.items():
        s=S.canonical(t);orb,V=S.invariant_orbit(s)
        if not V.shape[1]:continue
        U=J.relabel(s,orb[t])[1]
        z=len(orbit)*2/3*V.conj().T@U.conj().T@M@W
        blocks[s]=blocks.get(s,0)+z
    allpre={S.canonical(t) for t in allowed}
    for s in allpre:
        _,V=S.invariant_orbit(s)
        if V.shape[1] and s not in blocks:blocks[s]=np.zeros((V.shape[1],D),complex)
    ks=sorted(blocks);name=''.join(map(str,q));np.savez_compressed(HERE/f'adj_{name}.npz',keys=np.array(ks),W=W,**{f'b{i}':blocks[s] for i,s in enumerate(ks)})
    r=dict(spins2=q,output_orbit=len(orbit),local_dim=S.dim(q),test_dim=D,actual_preimages=len(A),necessary_preimages=len(allowed),necessary_S5_orbits=len(allpre),projected_orbits=len(blocks),paths=paths,seconds=time.monotonic()-st)
    (HERE/f'adj_{name}.json').write_text(json.dumps(r,indent=2)+'\n');print('DONE',name,r,flush=True);return r

def select(mode):
    _,_,b,_=S.base();qs={canon4(q) for q,v in b.items() if np.linalg.norm(v)>1e-12}
    if mode in ('low','extra'):qs|={canon4(q) for q,d in J.odd}
    if mode=='extra':
        for f in S.HERE.glob('orbit_*.npz'):
            with np.load(f) as z:qs|={canon4(tuple(map(int,q))) for q in z['keys'] if sum(q)<=9 and max(q)<=2}
    return sorted(q for q in qs if outorbit(q)[1].shape[1])

def assemble():
    E,EW,b,W0=S.base();cols=[];ys=[];reports=[];dims={};pre=set();counts=0
    for p in sorted(HERE.glob('adj_*.json')):
        d=json.loads(p.read_text());q=tuple(d['spins2']);orbit,W=outorbit(q);name=''.join(map(str,q));z=np.load(HERE/f'adj_{name}.npz');W=z['W'];blocks={tuple(map(int,s)):z[f'b{i}'] for i,s in enumerate(z['keys'])};D=W.shape[1]
        y=sum(J.sign(g)*W.conj().T@J.relabel(q,g)[1].conj().T@b.get(t,np.zeros((S.dim(t),1),complex)) for t,g in orbit.items()).ravel()
        for s,a in blocks.items():dims[s]=a.shape[0]
        pre|={S.canonical(t) for t in S.inverse_support(q)}
        cols.append((D,blocks));ys.append(y);reports.append(d);counts+=d['paths']
    C=np.vstack([np.hstack([z.get(s,np.zeros((dims[s],D),complex)) for D,z in cols]) for s in sorted(dims)])
    y=np.concatenate(ys);A=C.conj().T
    x,_,r,sv=np.linalg.lstsq(A,y,rcond=1e-12);w=y-A@x;wn=float(np.linalg.norm(w));rhs=float(np.linalg.norm(y));g=float(np.linalg.norm(C@w));ov=float(abs(np.vdot(w,y)))
    # Independent adjoint consistency against archived V28 forward invariant columns.
    dd=json.loads((S.HERE/'expanded_results.json').read_text());ref=[];test=[];start=0;segs={}
    for s in sorted(dims):segs[s]=slice(start,start+dims[s]);start+=dims[s]
    for d in dd['rows']:
        s=tuple(d['spins2']);z=S.load(S.HERE/('orbit_'+''.join(map(str,s))+'.npz'));n=d['invariants'];rr=[]
        for row in reports:
            q=tuple(row['spins2']);orb,U=outorbit(q);U=np.load(HERE/('adj_'+''.join(map(str,q))+'.npz'))['W'];rr.append(sum(J.sign(g)*U.conj().T@J.relabel(q,g)[1].conj().T@z.get(t,np.zeros((S.dim(t),n),complex)) for t,g in orb.items()))
        ref.append(np.vstack(rr));test.append(A[:,segs[s]] if s in segs else np.zeros((len(y),n),complex))
    error=float(np.linalg.norm(np.hstack(ref)-np.hstack(test))) if ref else 0;assert error<1e-9,error
    report=dict(scope='Finite output test on all allowed preimage orbits, signed invariant projection, symmetric fixed-K5 local E transcription. No exact interval certification.',output_orbits=len(cols),output_dim=len(y),preimage_orbits=len(pre),invariant_preimage_orbits=len(dims),invariant_preimage_dim=len(C),paths=counts,rank=int(r),left_nullity=int(len(y)-r),min_positive_sv=float(sv[r-1]) if r else None,source_norm=rhs,residual=wn,adjoint_defect=g,witness_overlap=ov,normalized_overlap=ov/wn if wn>1e-12 else None,normalized_adjoint_defect=g/wn if wn>1e-12 else None,forward_adjoint_archive_error=error,rows=reports)
    (HERE/'adjoint_results.json').write_text(json.dumps(report,indent=2)+'\n');np.savez_compressed(HERE/'finite_output_test.npz',C=C,y=y,w=w,sv=sv)
    print(json.dumps({k:v for k,v in report.items() if k!='rows'},indent=2),flush=True)
if __name__=='__main__':
    mode=sys.argv[1] if len(sys.argv)>1 else 'source'
    if mode=='assemble':assemble();sys.exit()
    qs=select(mode);print('selected',mode,len(qs),qs,flush=True)
    todo=[q for q in qs if not (HERE/('adj_'+''.join(map(str,q))+'.json')).exists()]
    if todo:
        with cf.ProcessPoolExecutor(max_workers=min(4,len(todo))) as pool:list(pool.map(compute,todo))
    assemble()
