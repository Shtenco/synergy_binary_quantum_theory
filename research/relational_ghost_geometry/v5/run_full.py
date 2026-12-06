import concurrent.futures as cf, json, pathlib, itertools as it
import numpy as np
from full_columns import full_columns,coherent,SOURCE
HERE=pathlib.Path(__file__).parent

def job(v):
    d,info=full_columns(1,v,3)
    print(json.dumps(info),flush=True)
    return v,d,info

def kron_all(xs):
    v=np.array([1],complex)
    for a in xs:v=np.kron(v,a)
    return v

def norm2(d,u):return sum(float(np.linalg.norm(a@u)**2) for a in d.values())
def gram(d):return sum((a.conj().T@a for a in d.values()),np.zeros((32,32),complex))
def main():
    out={}; rows=[]
    with cf.ProcessPoolExecutor(max_workers=3) as pool:
        for v,d,info in pool.map(job,range(5)):
            out[v]=d; rows.append(info)
    Gs=[gram(out[v]) for v in range(5)];G=sum(Gs)
    e,U=np.linalg.eigh(G); v0=U[:,0]
    co=coherent(1);coall=kron_all([co]*5)
    expected=4.5226210199948245
    co_norms=[norm2(out[v],coall) for v in range(5)]
    assert max(abs(x-expected) for x in co_norms)<1e-9
    mir=co.conj(); assert abs(np.vdot(co,mir))<1e-12
    O=np.column_stack([kron_all([co if s==1 else mir for s in signs]) for signs in it.product([1,-1],repeat=5)])
    assert np.linalg.norm(O.conj().T@O-np.eye(32))<1e-12
    p=np.abs(O.conj().T@v0)**2
    signs=np.array(list(it.product([1,-1],repeat=5)))
    corr=(signs.T*p)@signs
    ground_rank=int(np.sum(abs(e-e[0])<1e-9));Pg=U[:,:ground_rank]@U[:,:ground_rank].conj().T
    oe=np.diag(O.conj().T@G@O).real
    union={}
    for d in out.values():
        for k,a in d.items():
            if k in union:union[k]+=a
            else:union[k]=a.copy()
    sumG=gram(union);sum_e=np.linalg.eigvalsh(sumG)
    r={'scope':'Full 32-dimensional fixed j=1/2 K5 Gauss carrier; unpruned original primitive transcription with open output, Euclidean only; not graph-changing full physical constraint', 'source':SOURCE,'rows':rows,'eigenvalues':e.tolist(),'node_spectra':[np.linalg.eigvalsh(a).tolist() for a in Gs],'min_eigenvalue':float(e[0]),'rank':int(np.sum(e>1e-9)),'min_multiplicity':ground_rank,'gap_above_min':float(e[ground_rank]-e[0]) if ground_rank<32 else None,'max_eigen_residual':float(np.linalg.norm(G@U-U*e,ord=2)),'gram_hermitian_error':float(np.linalg.norm(G-G.conj().T)),'max_imag_G':float(np.max(abs(G.imag))),'coherent_node_norm2':co_norms,'all_same_orientation_energy':float(np.vdot(coall,G@coall).real),'coherent_ground_subspace_overlap':float(np.vdot(coall,Pg@coall).real),'all_orientation_product_energies':oe.tolist(),'min_eigenvector_orientation_probabilities':p.tolist(),'min_eigenvector_orientation_correlations':corr.tolist(),'sum_node_gram_eigenvalues':sum_e.tolist(),'sum_node_rank':int(np.sum(sum_e>1e-9)),'gram_real':G.real.tolist(),'gram_imag':G.imag.tolist()}
    (HERE/'full_results.json').write_text(json.dumps(r,indent=2)+'\n'); print(json.dumps({k:v for k,v in r.items() if k not in ('gram_real','gram_imag','node_spectra','rows')},indent=2),flush=True)
if __name__=='__main__':main()
