#!/usr/bin/env python3
"""V11 finite K5 parity audit. No Lorentzian amplitudes are computed.
Requires V6/V7/V10 source results and saved .npy Gram matrices, see README.
"""
import itertools as it,json,math,hashlib
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
EDGES=list(it.combinations(range(5),2)); EI={e:i for i,e in enumerate(EDGES)}
def load_dir(n,alias=None):
    for d in (ROOT/f'bqg_v{n}',ROOT/f'v{alias or n}'):
        if d.is_dir():return d
    raise FileNotFoundError(n)
def mask(s):return sum((int(x)%2)<<k for k,x in enumerate(s))
def cycle(m):return all(sum((m>>k)&1 for k,e in enumerate(EDGES) if v in e)%2==0 for v in range(5))
def triangle(v,a,b):return sum(1<<EI[tuple(sorted(e))] for e in [(v,a),(a,b),(b,v)])
def support(v):
    ts={triangle(v,a,b) for a,b in it.combinations([w for w in range(5) if w!=v],2)}
    ls={a^b for a in ts for b in ts}; mixed={a^b for a in ts for b in ls}
    assert len(ts)==6 and len(ls)==16 and len(mixed)==26
    assert all(x.bit_count()%2==1 for x in ts|mixed) and all(x.bit_count()%2==0 for x in ls)
    return ts,ls,mixed
def q4_square_grade():
    def edge(x,i):return (x&~(1<<i),i)
    def grade(e):
        x,i=e;return (x&((1<<i)-1)).bit_count()%2
    es={edge(x,i) for x in range(16) for i in range(4)};sq=[]
    for i,j in it.combinations(range(4),2):
        for x in range(16):
            if x&((1<<i)|(1<<j)):continue
            sq.append([edge(x,i),edge(x,j),edge(x^(1<<j),i),edge(x^(1<<i),j)])
    assert len(es)==32 and len(sq)==24 and all(sum(map(grade,s))%2==1 for s in sq)
    return {'edges':len(es),'squares':len(sq),'grade_one_edges':sum(map(grade,es)),'odd_grade_squares':sum(sum(map(grade,s))%2 for s in sq)}
def run():
    v6,v7,v10=load_dir(6),load_dir(7),load_dir(9,10)
    a=json.loads((v6/'mixed_results.json').read_text());b=json.loads((v7/'higher_spin_results.json').read_text());c=json.loads((v10/'adaptive_results.json').read_text());cert=json.loads((v10/'certification_results.json').read_text())
    p=v10/'adaptive_gram.npy';G=np.load(p);old=np.load(v7/'extended_gram.npy')
    secs=[(x['spins2'],x['offset'],x['dimension']) for x in a['sectors']+b['sectors']];off=250
    for x in c['selected']:secs.append((x['spins2'],off,x['dim']));off+=x['dim']
    assert off==len(G)==262 and np.max(abs(G[:250,:250]-old))<1e-12
    assert all(cycle(mask(s)) for s,_,_ in secs)
    parity=np.zeros(len(G),int)
    for s,o,n in secs:parity[o:o+n]=mask(s).bit_count()%2
    even=np.flatnonzero(parity==0);odd=np.flatnonzero(parity==1);geo=np.arange(108,140);assert np.all(parity[geo]==0)
    err=float(np.max(abs(G[np.ix_(even,odd)])));assert err<1e-12
    r=np.array([i for i in even if i not in set(geo)]);D=G[np.ix_(r,r)];A=G[np.ix_(geo,geo)];K=G[np.ix_(geo,r)];de,U=np.linalg.eigh(D);assert de[0]>-1e-9;pos=de>1e-9;Dp=(U[:,pos]/de[pos])@U[:,pos].conj().T
    S=A-K@Dp@K.conj().T;lam=float(np.linalg.eigvalsh(S)[0]);assert abs(lam-cert['schur_min'])<1e-10
    eo=np.linalg.eigvalsh(G[np.ix_(odd,odd)]);ee=np.linalg.eigvalsh(G[np.ix_(even,even)])
    nodes=[];gmask=(1<<10)-1;cycs=[m for m in range(1024) if cycle(m)];assert len(cycs)==64
    for v in range(5):
        ts,ls,mix=support(v);eligible=[(s,o,n) for s,o,n in secs if mask(s)^gmask in mix]
        possible={mask(s)^l for s,_,_ in eligible for l in ls};target={gmask^t for t in ts}
        assert target<=possible
        row={'node':v,'E_triangle_masks':len(ts),'L_even_masks_upper_bound':len(ls),'EL_relative_masks_upper_bound':len(mix),'odd_cycle_masks_excluded':32-len(mix),'eligible_odd_input_configurations':len(eligible),'eligible_odd_input_states':sum(n for s,o,n in eligible),'E_target_masks':len(target),'L_target_masks_covered_structurally':len(target&possible)}
        fn=v6/f'node{v}_amplitudes.npz'
        if fn.exists():
            with np.load(fn) as z:
                eweight={}
                for i,k in enumerate(z['keys']):
                    q=mask(k);w=float(np.linalg.norm(z[f'b{i}'][:,geo])**2);eweight[q]=eweight.get(q,0.)+w
                outside=sum(w for q,w in eweight.items() if q not in target);assert outside<1e-20
                row.update(E_geo_frobenius2=sum(eweight.values()),E_geo_weight_outside_triangle_masks=outside,E_geo_weight_with_necessary_L_mask_coverage=sum(w for q,w in eweight.items() if q in possible)/sum(eweight.values()))
        nodes.append(row)
    def bound(w):return (2/3)*math.sqrt(lam*w/(1-w))
    return {'scope':'Analytic fixed-K5 parity and necessary support for declared E, KKV Hermitian completion; numeric E-only archive checks; no Lorentzian amplitudes, no sufficient support, no physical kernel. Q4 square grade conditional on square-loop E.', 'dimensions':{'total':len(G),'even':len(even),'odd':len(odd),'geo_even':len(geo)},'archive_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'E_gram_cross_parity_max':err,'E_even_min':float(ee[0]),'E_even_positive_min':float(ee[ee>1e-9][0]),'E_odd_min':float(eo[0]),'E_geo_schur_min':lam,'necessary_norm_B_odd_to_odd_at_geo_weight':{str(w):bound(w) for w in [.1,.5,.9,.95,.99]},'necessary_norm_S_odd_to_odd_beta_hbar_1_no_route_at_geo_weight':{str(w):bound(w)*9/32 for w in [.1,.5,.9,.95,.99]},'nodes':nodes,'Q4_conditional_square_grading':q4_square_grade()}
if __name__=='__main__':
    d=run();s=json.dumps(d,indent=2)+'\n';Path(__file__).with_name('parity_results.json').write_text(s);print(s)
