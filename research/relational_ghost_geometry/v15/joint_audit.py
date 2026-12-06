#!/usr/bin/env python3
"""All-node severe-cutoff K5 diagnostic and open Euclidean comparison."""
import json, hashlib, sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent

def audit(finite,openfile):
    nodes=[];E=[];Hd=[];Hl=[];Sd=[];Sl=[];sour=[]
    for i in range(5):
        f=finite/f'node{i}_finite_matrices.npz';r=json.loads((finite/f'node{i}_finite_results.json').read_text());z=np.load(f);e,l,ll,s,h=[z[k] for k in ('E','L','Lliteral','S','H')];sl=-.5j*(ll-ll.conj().T);hl=-2/3*e-32/9*sl
        assert np.linalg.norm(s+.5j*(l-l.conj().T))<1e-12 and np.linalg.norm(h+2/3*e+32/9*s)<1e-12
        assert len(r['terms'])==len(r['literal_terms'])==24
        omitted=4 if i!=4 else 3
        omitted=max(x['edge'] for x in r['checks'])
        zero_terms=[x['norm'] for x in r['literal_terms'] if x['edges'][2]==omitted]
        assert len(zero_terms)==6 and max(zero_terms)<1e-12
        E.append(e);Hd.append(h);Hl.append(hl);Sd.append(s);Sl.append(sl);sour.append(hashlib.sha256(f.read_bytes()).hexdigest())
        nodes.append({'node':i,'terms_each':24,'E_norm_F':float(np.linalg.norm(e)),'S_delta_norm_F':float(np.linalg.norm(s)),'S_literal_norm_F':float(np.linalg.norm(sl)),'H_difference_F':float(np.linalg.norm(h-hl)),'max_omitted_leg_literal_term_F':max(zero_terms),'H_hermitian_error':float(max(np.linalg.norm(h-h.conj().T),np.linalg.norm(hl-hl.conj().T)))})
    def stats(A):
        a=np.vstack(A);u,d,vh=np.linalg.svd(a,full_matrices=False);Z=vh[d<1e-10].conj().T;geo=Z[108:140,:];ov=np.linalg.norm(geo,ord=2)**2 if Z.shape[1] else 0.
        g=a.conj().T@a;ee=np.linalg.eigvalsh(g);pos=d[d>=1e-10];r=np.arange(1,140);nonvac=np.linalg.svd(a[:,r],compute_uv=False)
        return {'rank_svd':int(len(pos)),'nullity_svd':int(Z.shape[1]),'min_positive_singular':float(pos.min()),'min_positive_master':float(pos.min()**2),'max_singular':float(d.max()),'kernel_geo_max_weight':float(ov),'kernel_geo_trace':float(np.linalg.norm(geo)**2),'kernel_residual_F':float(np.linalg.norm(a@Z)),'vacuum_residual_norm':float(np.linalg.norm(a[:,0])),'nonvac_min_singular':float(nonvac.min()),'nullity_by_singular_threshold':{str(t):int(sum(d<t)) for t in [1e-12,1e-10,1e-8,1e-6,1e-4]},'master_eigenvalues':ee.tolist()}
    result={'scope':'Severe j<=1/2 K5 closed cutoff, 140 inputs, 5 node constraints, 24 raw terms per node per ordering. Not open-output physical H or HDA.','node_rows':nodes,'node_matrix_sha256':sour,'stacked_E':stats(E),'stacked_H_delta':stats(Hd),'stacked_H_literal':stats(Hl),'stacked_H_difference_F':float(np.linalg.norm(np.vstack(Hd)-np.vstack(Hl))),'stacked_H_difference_op':float(np.linalg.norm(np.vstack(Hd)-np.vstack(Hl),ord=2))}
    old=json.loads(openfile.read_text());g=np.array(old['gram_real'])+1j*np.array(old['gram_imag']);a=np.vstack(E);m=a.conj().T@a;diff=g-m
    result['open_E_comparison']={'open_gram_rank':old['rank'],'open_positive_min':old['positive_minimum'],'closed_gram_positive_min':result['stacked_E']['min_positive_master'],'frobenius_difference':float(np.linalg.norm(diff)),'operator_difference':float(np.linalg.norm(diff,ord=2)),'difference_min_eigenvalue':float(np.linalg.eigvalsh(diff)[0]),'trace_geo_open':float(np.trace(g[108:140,108:140]).real),'trace_geo_closed':float(np.trace(m[108:140,108:140]).real)}
    return result
if __name__=='__main__':
    r=audit(HERE.parent/'bqg_v14',HERE.parent/'bqg_v6'/'mixed_results.json');(HERE/'joint_results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps({k:({a:b for a,b in v.items() if a!='master_eigenvalues'} if isinstance(v,dict) else v) for k,v in r.items()},indent=2))
