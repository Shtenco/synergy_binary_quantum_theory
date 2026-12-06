#!/usr/bin/env python3
"""Open-output Gauss K=[V,E] on archived 262-state K5 input. Not charged C(K) or KKV."""
import functools as ft,itertools as it,json,sys,hashlib
from pathlib import Path
import numpy as np

def run(root,out):
    sys.path.insert(0,str(root/'bqg_v6')); import pw_core as PW
    errors=[]
    @ft.lru_cache(None)
    def dims(s):return tuple(len(PW.allowed_k2_t(*PW.local_spins(s,v))) for v in PW.VERT)
    @ft.lru_cache(None)
    def vol(q):
        ks=PW.allowed_k2_t(*q);B=np.column_stack([PW.intertwiner_tensor_cached(q,k).ravel() for k in ks]);d=int(np.prod([s+1 for s in q[:3]]));mats=[PW.spin_mats_cached(s) for s in q[:3]];Q=np.zeros((d,d),complex)
        for p in it.permutations(range(3)):
            Q+=(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))*np.kron(np.kron(mats[0][p[0]],mats[1][p[1]]),mats[2][p[2]])
        QB=B.conj().T@(Q@B.reshape(d,-1)).reshape(B.shape);a,U=np.linalg.eigh((QB+QB.conj().T)/2);tol=1000*np.finfo(float).eps*d*max(1.,max(abs(a),default=0.));V=(U*np.where(abs(a)>tol,np.sqrt(abs(a)),0.))@U.conj().T
        VB=(PW.volume123_matrix(*q[:3])@B.reshape(d,-1)).reshape(B.shape);Vref=B.conj().T@VB;errors.append([float(np.linalg.norm(V-Vref)),float(np.linalg.norm(VB-B@Vref))]);return V
    def localV(s,v):return vol(tuple(PW.local_spins(s,v)))
    def left(a,s,v):return np.moveaxis(np.tensordot(localV(s,v),a.reshape(dims(s)+(a.shape[1],)),axes=(1,v)),0,v).reshape(a.shape)
    def right(a,s,v):return np.moveaxis(np.tensordot(a.reshape((a.shape[0],)+dims(s)),localV(s,v),axes=(v+1,0)),-1,v+1).reshape(a.shape)
    d6=json.loads((root/'bqg_v6/mixed_results.json').read_text());d7=json.loads((root/'bqg_v7/higher_spin_results.json').read_text());d9=json.loads((root/'bqg_v9/adaptive_results.json').read_text());sectors=[(tuple(s['spins2']),s['offset'],s['dimension']) for s in d6['sectors']+d7['sectors']];off=250
    for s in d9['selected']:sectors.append((tuple(s['spins2']),off,s['dim']));off+=s['dim']
    assert off==262 and len({s for s,o,d in sectors})==len(sectors) and all(np.prod(dims(s))==d for s,o,d in sectors)
    N=off;geo=np.arange(108,140);assert any(s==(1,)*10 and o==108 and d==32 for s,o,d in sectors);parity=np.concatenate([np.full(d,sum(s)%2) for s,o,d in sectors]);even=np.flatnonzero(parity==0);odd=np.flatnonzero(parity==1)
    rows=[];EGram=np.zeros((N,N),complex);KGram=np.zeros_like(EGram);cross=np.zeros_like(EGram);hashes={};secmap={s:(o,d) for s,o,d in sectors}
    for v in range(5):
        blocks={}
        for ver,suffix,lo,hi in [(6,'',0,140),(7,'_new',140,250),(9,'_adaptive',250,262)]:
            fn=root/f'bqg_v{ver}'/f'node{v}{suffix}_amplitudes.npz';hashes[str(fn.relative_to(root))]=hashlib.sha256(fn.read_bytes()).hexdigest()
            with np.load(fn) as z:
                for i,s in enumerate(z['keys']):
                    key=tuple(map(int,s));a=z[f'b{i}'];assert a.shape==(np.prod(dims(key)),hi-lo)
                    if key not in blocks:blocks[key]=np.zeros((a.shape[0],N),complex)
                    blocks[key][:,lo:hi]=a
        Ecomp=np.zeros((N,N),complex);Kcomp=np.zeros_like(Ecomp);kk=np.zeros_like(Ecomp);ee=np.zeros_like(Ecomp);ek=np.zeros_like(Ecomp);max_parity=0.;nodeK={}
        for s,E in blocks.items():
            K=left(E,s,v)
            for t,o,d in sectors:
                if np.any(E[:,o:o+d]):K[:,o:o+d]-=right(E[:,o:o+d],t,v)
            if s in secmap:
                o,d=secmap[s];Ecomp[o:o+d]=E;Kcomp[o:o+d]=K
            same=even if sum(s)%2==0 else odd;max_parity=max(max_parity,float(np.max(abs(K[:,same]),initial=0)));ee+=E.conj().T@E;kk+=K.conj().T@K;ek+=E.conj().T@K;nodeK[s]=K
        EGram+=ee;KGram+=kk;cross+=ek;er=float(np.linalg.norm(Ecomp-Ecomp.conj().T,2));kr=float(np.linalg.norm(Kcomp+Kcomp.conj().T,2));assert max_parity<1e-10 and er<1e-9 and kr<1e-9,(er,kr,max_parity)
        row={'node':v,'output_spin_blocks':len(blocks),'E_compressed_hermiticity_error':er,'K_compressed_antihermiticity_error':kr,'K_parity_violation_max':max_parity,'K_frobenius2_geo':float(np.trace(kk[np.ix_(geo,geo)]).real),'K_operator_norm_geo':float(np.sqrt(np.linalg.eigvalsh(kk[np.ix_(geo,geo)])[-1])),'K_operator_norm_odd':float(np.sqrt(np.linalg.eigvalsh(kk[np.ix_(odd,odd)])[-1])),'K_vacuum_norm2':float(kk[0,0].real)};rows.append(row);print(json.dumps(row),flush=True)
        keys=sorted(nodeK);np.savez_compressed(out/f'node{v}_K_amplitudes.npz',keys=np.array(keys),**{f'b{i}':nodeK[s] for i,s in enumerate(keys)})
    archived=np.load(root/'bqg_v9/adaptive_gram.npy');err=float(np.max(abs(archived-EGram)));assert err<1e-10,err
    ke=np.linalg.eigvalsh(KGram);G=KGram[np.ix_(geo,geo)];ge=np.linalg.eigvalsh(G);ce=np.linalg.eigvalsh(EGram[np.ix_(geo,geo)])
    report={'scope':'K=[V,E] on complete local intertwiners of V10 selected K5 input, open Gauss outputs, archived local Euclidean primitive transcription. Not charged C(K), raw L, Hermitian L or full physical constraint.','input_dim':N,'geo_dim':len(geo),'node_rows':rows,'input_file_sha256':hashes,'E_archive_reconstruction_max_error':err,'local_volume_blocks':len(errors),'local_volume_max_functional_calculus_difference':max(x[0] for x in errors),'local_volume_max_Gauss_leakage':max(x[1] for x in errors),'K_gram_eigenvalues':ke.tolist(),'K_gram_numeric_nullity':int(sum(ke<1e-9)),'K_geo_eigenvalues':ge.tolist(),'E_geo_eigenvalues':ce.tolist(),'K_geo_min':float(ge[0]),'K_geo_max':float(ge[-1]),'K_geo_frobenius2':float(np.trace(G).real),'K_geo_max_singular':float(np.sqrt(ge[-1])),'K_vacuum_residual_norm2':float(KGram[0,0].real),'K_gram_cross_parity_max':float(np.max(abs(KGram[np.ix_(even,odd)]))),'K_full_operator_norm':float(np.sqrt(ke[-1])),'E_K_cross_gram_frobenius':float(np.linalg.norm(cross))}
    np.savez_compressed(out/'K_gram.npz',EGram=EGram,KGram=KGram,EK=cross);(out/'gauss_K_results.json').write_text(json.dumps(report,indent=2)+'\n');return report
if __name__=='__main__':
    import argparse;p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path(__file__).resolve().parent.parent);p.add_argument('--out',type=Path,default=Path(__file__).resolve().parent);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True);print(json.dumps({k:v for k,v in run(a.root,a.out).items() if k not in ('K_gram_eigenvalues','K_geo_eigenvalues','E_geo_eigenvalues','input_file_sha256')},indent=2))
