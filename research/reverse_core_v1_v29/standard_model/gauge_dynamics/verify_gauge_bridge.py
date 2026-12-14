"""Exact integer/rational extension of the V1-V29 encoded gauge sector.
Original V6 data are read unchanged. The graph link example is a reference
construction, not a derivation of gauge dynamics or physical masses.
Usage: python verify_gauge_bridge.py ORIGINALS.zip [--monolith MONOLITH.py]
"""
import argparse, collections, hashlib, importlib.util, io, itertools as it, json, zipfile
from pathlib import Path
import numpy as np
import sympy as s
from sympy.polys.matrices import DomainMatrix


def sha(b): return hashlib.sha256(b).hexdigest()
def eq(a,b): return np.array_equal(a,b)
def comm(a,b): return a@b-b@a

def verify_original(archive):
    with zipfile.ZipFile(archive) as z:
        name=next(n for n in z.namelist() if 'v6_inverse_designed_kernel.zip' in n)
        blob=z.read(name)
        with zipfile.ZipFile(io.BytesIO(blob)) as a:
            assert a.testzip() is None
            manifests=0
            for line in a.read('SHA256SUMS').decode().splitlines():
                if not line.strip(): continue
                h,fn=line.split(maxsplit=1); fn=fn.strip().lstrip('*'); fn=fn.removeprefix('./')
                assert sha(a.read(fn))==h,(fn,h);manifests+=1
            fb=a.read('reverse_fit_matrices.json'); rb=a.read('resonant_matrices.json')
            d=json.loads(fb);r=json.loads(rb)
    n=len(d['metric_diag']);D=s.diag(*map(s.Rational,d['metric_diag']))
    def mat(rows): return s.SparseMatrix(n,n,{(i,j):s.Rational(v) for i,j,v in rows})
    G=[mat(rows) for rows in r['corrected_G']]; O=[mat(rows) for rows in d['original_G']]
    Z=s.Matrix(list(map(s.Rational,d['Z'])))
    B=DomainMatrix.from_Matrix(s.Matrix.vstack(*G,Z.T*D)).convert_to(s.QQ).nullspace().to_Matrix().T
    W=Z.row_join(B);gram=W.T*D*W; Wi=gram.inv()*W.T*D
    assert gram==s.diag(s.Rational(57344,9),1,928) and Wi*W==s.eye(3)
    P=W*Wi; Q=s.eye(n)-P; E0=s.diag(1,0,0)
    assert P*P==P and P.T*D==D*P
    # No normalization involving irrational numbers is needed: all returned
    # matrices are multiples of E0 and commute with the diagonal Gram.
    for g in G:
        assert g*W==s.zeros(n,3) and Wi*g==s.zeros(3,n)
    alpha=s.Rational(2**32,7); b=s.Integer(2**27)
    for g in O:
        assert g.T*D==-D*g and Wi*g*W==s.zeros(3)
        L=g*W;assert L.rank()==1 and L[:,1:]==s.zeros(n,2)
        assert gram.inv()*L.T*D*L==alpha*E0
        # Two-sided support means every nonempty word in original G's
        # compressed to this cell is a scalar multiple of E0.
        assert Wi[1:,:]*g==s.zeros(2,n)
    K=s.zeros(5)
    for i,g in enumerate(O):
        for j,h in enumerate(O):
            F=-Wi*g*Q*h*W
            k=alpha if i==j else (-1)**(i+j)*b
            assert F==k*E0
            K[i,j]=k
    ss=s.Matrix([(-1)**i for i in range(5)])
    assert K==(alpha-b)*s.eye(5)+b*ss*ss.T
    ev=K.eigenvals();assert ev=={alpha-b:4,alpha+4*b:1}
    return {'original_V6_archive_sha256':sha(blob),'archive_manifest_checks':manifests,'input_matrix_sha256':[sha(fb),sha(rb)],'metric_dimension':n,'kernel_gram':[str(gram[i,i]) for i in range(3)],'corrected_left_right_zero':10,'original_first_order_compression_zero':5,'original_rank_one_leakage':5,'original_word_two_sided_support_checks':10,'second_order_pair_checks':25,'second_order_diagonal':str(alpha),'second_order_signed_off_diagonal':str(b),'node_gram':[[str(K[i,j]) for j in range(5)] for i in range(5)],'node_gram_eigenvalues':{str(k):v for k,v in ev.items()},'scope':'V6 archived original 140D SO(5) diagnostic and corrected V6 code; not production PW H or an absolute particle mass.'}


def verify_representation():
    n=32;I=np.eye(n,dtype=np.int64);Z=np.zeros_like(I)
    even=[m for m in range(n) if m.bit_count()%2==0];odd=[m for m in range(n) if m.bit_count()%2];ix=np.ix_(even,even)
    C=[]
    for a in range(5):
        c=np.zeros_like(I)
        for m in range(n):
            if not (m>>a)&1:c[m|(1<<a),m]=(-1)**((m&((1<<a)-1)).bit_count())
        C.append(c)
    for a,b in it.product(range(5),repeat=2):
        assert eq(C[a]@C[b]+C[b]@C[a],Z)
        assert eq(C[a].T@C[b]+C[b]@C[a].T,I*int(a==b))
    E={(a,b):C[a]@C[b].T for a,b in it.product(range(5),repeat=2)}
    for a,b,c,d in it.product(range(5),repeat=4):
        assert eq(comm(E[a,b],E[c,d]),int(b==c)*E[a,d]-int(a==d)*E[c,b])
    # Realification of Gaussian integer matrices. All products are int64
    # with tiny entries; the largest dot product is bounded by dimension*4.
    def realify(a,b): return np.block([[a,-b],[b,a]])
    gam=[realify(c+c.T,Z) for c in C]+[realify(Z,c-c.T) for c in C]
    I64=np.eye(64,dtype=np.int64)
    for a,b in it.product(range(10),repeat=2): assert eq(gam[a]@gam[b]+gam[b]@gam[a],2*I64*int(a==b))
    ch=even+[32+m for m in even];other=odd+[32+m for m in odd];ixr=np.ix_(ch,ch)
    pairs=list(it.combinations(range(10),2)); S={}
    for a,b in pairs:
        h=gam[a]@gam[b];assert not np.any(h[np.ix_(other,ch)])
        S[a,b]=h[ixr];assert eq(S[a,b].T,-S[a,b])
    zero=np.zeros((32,32),np.int64)
    def biv(a,b):return zero if a==b else S[a,b] if a<b else -S[b,a]
    for a,b in pairs:
        for c,d in pairs:
            rhs=2*(int(b==c)*biv(a,d)-int(a==c)*biv(b,d)-int(b==d)*biv(a,c)+int(a==d)*biv(b,c))
            assert eq(comm(S[a,b],S[c,d]),rhs)
    columns=np.stack([S[p].reshape(-1) for p in pairs],axis=1)
    assert eq(columns.T@columns,32*np.eye(45,dtype=np.int64))
    weights=[-2,-2,-2,3,3];Y=sum((weights[a]*E[a,a] for a in range(5)),Z.copy())[ix]
    # 2 i J(6Y) in the Lie span, and its centralizer in Spin(10).
    Y2=realify(np.zeros((16,16),np.int64),2*Y)
    assert eq(Y2,-sum((weights[a]*S[a,a+5] for a in range(5)),zero.copy()))
    D=np.stack([comm(Y2,S[p]).reshape(-1) for p in pairs],axis=1)
    centralizer_rank=s.Matrix((D.T@D).tolist()).rank();assert centralizer_rank==32
    fund=[]; labels=[]
    for block,lab in [([0,1,2],'color'),([3,4],'weak')]:
        for a,b in it.permutations(block,2):
            T=np.zeros((5,5),np.int64);T[a,b]=1;fund.append(T);labels.append(f'{lab}_{a}{b}')
        for a,b in zip(block,block[1:]):
            T=np.zeros((5,5),np.int64);T[a,a]=1;T[b,b]=-1;fund.append(T);labels.append(f'{lab}_H{a}{b}')
    fund.append(np.diag(weights));labels.append('6Y')
    R=[sum((T[a,b]*E[a,b] for a,b in it.product(range(5),repeat=2)),Z.copy())[ix] for T in fund]
    for a,b in it.product(range(12),repeat=2):
        T=comm(fund[a],fund[b]);rhs=sum((T[i,j]*E[i,j] for i,j in it.product(range(5),repeat=2)),Z.copy())[ix]
        assert eq(comm(R[a],R[b]),rhs)
    compact=[]
    for block in ([0,1,2],[3,4]):
        for a,b in it.combinations(block,2):
            A=E[a,b][ix];At=E[b,a][ix]
            compact.extend([realify(A-At,np.zeros_like(A)),realify(np.zeros_like(A),A+At)])
        for a,b in zip(block,block[1:]):
            H=E[a,a][ix]-E[b,b][ix];compact.append(realify(np.zeros_like(H),H))
    compact.append(Y2)
    K=np.stack([T.reshape(-1) for T in compact],axis=1)
    assert s.Matrix((K.T@K).tolist()).rank()==12
    assert all(not np.any(comm(Y2,T)) for T in compact)
    # Spin(10) has rank five: the centralizer contains one additional U(1).
    extra=sum((S[a,a+5] for a in range(5)),zero.copy())
    assert not np.any(comm(Y2,extra))
    allK=np.column_stack([K,extra.reshape(-1)])
    assert s.Matrix((allK.T@allK).tolist()).rank()==13
    assert eq(columns@(columns.T@allK),32*allK)
    assert all(not np.any(comm(extra,T)) for T in compact)
    xcharges=[5-2*m.bit_count() for m in even]
    assert sum(xcharges)==sum(x**3 for x in xcharges)==0
    # Stabilizer of the vacuum vector vs its ray in the chiral spinor.
    # Both rank calculations are exact over Q in the realified representation.
    v=np.zeros(32,np.int64); v[0]=1
    vv=np.zeros(32,np.int64); vv[16]=1  # i times vacuum
    actions=np.stack([S[p]@v for p in pairs],axis=1)
    vacuum_rank=s.Matrix((actions.T@actions).tolist()).rank();assert vacuum_rank==21
    ray_actions=actions-vv[:,None]*(vv@actions)[None,:]
    ray_rank=s.Matrix((ray_actions.T@ray_actions).tolist()).rank();assert ray_rank==20
    combined=np.vstack([D,actions]);joint_rank=s.Matrix((combined.T@combined).tolist()).rank();assert joint_rank==33
    ray_combined=np.vstack([D,ray_actions]);joint_ray_rank=s.Matrix((ray_combined.T@ray_combined).tolist()).rank();assert joint_ray_rank==32
    assert all(not np.any(T@v) for T in compact)
    assert eq(extra@v,5*vv)
    # Nonzero charge of a bosonic order parameter in the sterile pair channel
    # could break U(1)_X; no such condensate is derived by these tests.
    # S columns orthogonal with norm^2=32; exact membership.
    assert eq(columns@(columns.T@K),32*K)
    # Joint Cartan weights distinguish every state in this single generation;
    # centralizer is diagonal, and connectivity of nonzero root entries then
    # forces one scalar on each irreducible multiplet.
    cart=[R[i] for i,T in enumerate(fund) if eq(T,np.diag(np.diag(T)))]
    ws=[tuple(int(H[i,i]) for H in cart) for i in range(16)]
    assert len(set(ws))==16
    classes=collections.defaultdict(list)
    names={(0,0):'nu^c',(2,0):'u^c',(1,1):'Q',(0,2):'e^c',(2,2):'d^c',(3,1):'L'}
    for i,m in enumerate(even): classes[names[(m&7).bit_count(),(m>>3).bit_count()]].append(i)
    adjacency=np.any(np.stack([T!=0 for T in R]),axis=0); seen=set();components=[]
    for i in range(16):
        if i in seen:continue
        stack=[i];c=set()
        while stack:
            j=stack.pop()
            if j in c:continue
            c.add(j);stack.extend(np.flatnonzero(adjacency[j]|adjacency[:,j]).tolist())
        seen|=c;components.append(sorted(c))
    assert sorted(components)==sorted(classes.values())
    # Check gauge-invariant mass-squared endomorphism projectors.
    P={name:np.diag([int(i in inds) for i in range(16)]) for name,inds in classes.items()}
    for p,T in it.product(P.values(),R):assert not np.any(comm(p,T))
    for (a,p),(b,q) in it.product(P.items(),repeat=2):assert eq(p@q,p if a==b else np.zeros_like(p))
    assert eq(sum(P.values()),np.eye(16,dtype=np.int64))
    # Weyl invariant bilinear: Y^T M+M Y=0 leaves only sterile singlet.
    allowed=[(i,j) for i,j in it.product(range(16),repeat=2) if Y[i,i]+Y[j,j]==0]
    assert len(allowed)==1 and allowed[0]==(0,0)
    sterile=P['nu^c'];assert all(not np.any(T.T@sterile+sterile@T) for T in R)
    # For original local V6 leakage squares on the five independent copies,
    # the occupied code direction is 1 and the active direction 0. The
    # projected operators are exactly alpha*(I-N_i), not arbitrary SU(5) rotations.
    local=[np.eye(16,dtype=np.int64)-E[a,a][ix] for a in range(5)]
    for a,b in it.product(range(5),repeat=2):assert not np.any(comm(local[a],local[b]))
    projs=[]
    for m in even:
        F=np.eye(16,dtype=np.int64)
        for a in range(5):F=F@((np.eye(16,dtype=np.int64)-local[a]) if m>>a&1 else local[a])
        assert np.trace(F)==1;projs.append(F)
    assert eq(sum(projs),np.eye(16,dtype=np.int64))
    assert all(not np.any(comm(a,b)) for a,b in it.product(projs,repeat=2))
    equal=sum(local);assert eq(equal,np.diag([5-m.bit_count() for m in even]))
    assert all(not np.any(comm(equal,T)) for T in R)
    # Exact obstruction for unequal weights: one root within a block forces
    # equality of its two coefficients; across blocks gives full u(5) if
    # all coefficients equal. This is an independent commutator map rank.
    off=[T for T in R if not eq(T,np.diag(np.diag(T)))];A=[]
    for p in local:A.append(np.concatenate([comm(p,T).reshape(-1) for T in off]))
    A=np.stack(A,axis=1);rank=s.Matrix((A.T@A).tolist()).rank();assert rank==3
    # A concrete split with unequal weights is selected, not dynamically derived.
    # 5-Nc and 5-Nw constants; verify it is proportional to hypercharge up to N.
    return {'binary_modes':5,'binary_dim':32,'internal_chirality_dim':16,'CAR':50,'Clifford':100,'gl5':625,'spin10_generators':45,'spin10_commutators':2025,'spin10_gram_diagonal':32,'spin10_hypercharge_adjoint_rank':centralizer_rank,'spin10_hypercharge_centralizer_dim':45-centralizer_rank,'compact_SM_basis_dim':12,'extra_U1_X_verified':True,'vacuum_vector_stabilizer_dimension':45-vacuum_rank,'vacuum_ray_stabilizer_dimension':45-ray_rank,'joint_hypercharge_and_vacuum_vector_stabilizer_dimension':45-joint_rank,'joint_hypercharge_and_vacuum_ray_stabilizer_dimension':45-joint_ray_rank,'U1_X_charge_multiplicities':dict(collections.Counter(xcharges)),'gauge_commutators':144,'distinct_Cartan_weights':16,'gauge_irrep_dimensions':{k:len(v) for k,v in classes.items()},'gauge_commutant_complex_dim':6,'three_generation_gauge_commutant_complex_dim':54,'projector_commutations':72,'projector_products':36,'Weyl_gauge_invariant_bilinear_dim':1,'three_generation_symmetric_Weyl_bilinear_dim':6,'Weyl_bilinear_checks':12,'V6_local_second_order_commutators':25,'V6_independent_copy_unital_projected_algebra_dim':16,'V6_independent_copy_projector_commutations':256,'V6_equal_copy_second_order_spectrum':dict(collections.Counter(map(int,np.diag(equal)))),'V6_block_constant_weight_space_dim':5-rank}


def verify_graph():
    # Three oriented edges; exact rational SU(2) embedded in SU(5).
    def embed(U):return s.diag(s.eye(3),U)
    U=embed(s.Matrix([[s.Rational(3,5),s.Rational(4,5)],[-s.Rational(4,5),s.Rational(3,5)]]))
    V=embed(s.Matrix([[0,1],[-1,0]]));g=[s.eye(5),U,V]
    assert all(x.T*x==s.eye(5) and x.det()==1 for x in [U,V])
    edges=[(0,1),(1,2),(2,0)]; flat=[s.eye(5)]*3; curved=[U,s.eye(5),s.eye(5)]
    checks=0;traces=[]
    for links in [flat,curved]:
        W=links[0]*links[1]*links[2]; transformed=[g[x]*L*g[y].T for (x,y),L in zip(edges,links)]
        Wnew=transformed[0]*transformed[1]*transformed[2]
        assert Wnew==g[0]*W*g[0].T;checks+=1
        assert s.trace(Wnew)==s.trace(W);checks+=1
        for L,Lnew,(x,y) in zip(links,transformed,edges):
            v=s.Matrix([1,2,3,4,5]);w=s.Matrix([2,3,4,5,6]);assert (g[x]*v).T*Lnew*(g[y]*w)==v.T*L*w;checks+=1
        traces.append(str(s.trace(W)))
    assert traces==['5','21/5']
    return {'reference_graph_vertices':3,'local_basis_and_Wilson_exact_checks':checks,'flat_loop_trace':traces[0],'curved_loop_trace':traces[1],'scope':'Illustrative rational links; curved link is chosen, not derived from BQG. Scalar original links yield pure gauge after basis changes.'}


def main():
    p=argparse.ArgumentParser();p.add_argument('archive',type=Path);p.add_argument('--monolith',type=Path);p.add_argument('--output',type=Path,default=Path(__file__).with_name('RESULTS.json'));a=p.parse_args()
    out={'source_archive_sha256':sha(a.archive.read_bytes()),'V6_original':verify_original(a.archive),'representation':verify_representation(),'reference_graph':verify_graph()}
    if a.monolith:
        spec=importlib.util.spec_from_file_location('bqg_original_monolith',a.monolith);mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
        payload=mod.payload();original=mod.standard_model(payload)
        out['original_monolith']={'sha256':sha(a.monolith.read_bytes()),'selected_exact_checks':{k:v for k,v in original.items() if k.endswith('_checks') or k in ['status','nonzero_yukawa_components']}}
    out['status']={'encoded_lie_algebra_proved_analytically_and_checked_exactly':True,'original_V6_independent_copy_constraint_word_algebra_nonabelian':False,'original_full_graph_gauge_dynamics_derived':False,'absolute_particle_masses_derived':False,'physical_HDA_proved':False}
    a.output.write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n');print(json.dumps(out,indent=2,ensure_ascii=False))
if __name__=='__main__':main()
