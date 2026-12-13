"""Exact Reverse V19/V21 current coefficients, using archived V1-V29 sources only."""
import hashlib, importlib.util, itertools as it, json, random, pathlib, subprocess, sys, tempfile
import sympy as sp

def load(path):
    spec=importlib.util.spec_from_file_location('original_bqg',path)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

def verify(path):
    mon=load(path); p=mon.payload()
    names={
        'V19/bqg_pw_hda_v19/verify_currents.py':'64750060a0a49e71ff0e45c1512c99d6b04dcf30a3b80c06faa8dc053b052537',
        'V19/bqg_pw_hda_v19/README.md':'e249b62799ead7b431ea0d603c78a6249f09c2a6a5a3135be820421ecd885ff0',
        'V19/bqg_pw_hda_v19/currents_results.json':'b7b5319d0ccecad7b2bd0dbcb929c1d509f17656d9977eb4c6421472f225a244',
        'V21/bqg_reverse_v21/verify.py':'31372f65b0b2e5cf2735e438b9e2cbea7955591e4fe3c762f4c395e397a72de4',
        'V21/bqg_reverse_v21/README.md':'df347ccb1f5a1f30a25deaae4fb06f2ba2034c87f17be94e60e28b9108488f24',
        'V27/README.md':'e651b30904b1aab2dc695fced71c9bba56b0ea05129c7f08555c3c49dd1733c3',
    }
    for k,h in names.items(): assert hashlib.sha256(mon.original_bytes(p,k)).hexdigest()==h,k
    with tempfile.TemporaryDirectory() as td:
        root=pathlib.Path(td)
        (root/'v19').mkdir();(root/'v21').mkdir()
        for k,dst in [('V19/bqg_pw_hda_v19/verify_currents.py','v19/verify_currents.py'),('V21/bqg_reverse_v21/verify.py','v21/verify.py')]:
            (root/dst).write_bytes(mon.original_bytes(p,k))
            subprocess.run([sys.executable,str(root/dst)],check=True,capture_output=True,text=True)
        curr=json.loads((root/'v19/currents_results.json').read_text())
        v21=json.loads((root/'v21/results.json').read_text())
    assert json.loads(mon.original_bytes(p,'V19/bqg_pw_hda_v19/currents_results.json'))==curr
    E=list(map(tuple,curr['edge_labels']));T=list(map(tuple,curr['pair_labels']));A=curr['twice_current_matrix']
    V=range(16);AX=(1,2,4,8); x={v:[int(bool(v&a)) for a in AX] for v in V}
    D=[[sum(A[i][j] for i,(v,w) in enumerate(E) if v^w==axis) for j in range(len(T))] for axis in AX]
    assert all(D[i][j]==2*(x[w][i]-x[v][i]) for i in range(4) for j,(v,w) in enumerate(T))
    assert sp.Matrix(D).rank()==4
    rng=random.Random(20261213)
    def add(u,v): return [a+b for a,b in zip(u,v)]
    def sub(u,v): return [a-b for a,b in zip(u,v)]
    def mul(u,v): return [sum(u[i]*v[k-i] for i in range(len(u)) if 0<=k-i<len(v)) for k in range(len(u)+len(v)-1)]
    monomials=[I for k in range(1,4) for I in it.combinations_with_replacement(range(4),k)]
    def lapse():
        c=rng.randint(-5,5); co={i:rng.randint(-5,5) for i in monomials}
        val={v:[c]+[sum(co[I] for I in monomials if len(I)==k and all(x[v][i] for i in I)) for k in range(1,4)] for v in V}
        return c,[co[(i,)] for i in range(4)],val
    trials=64;checks=affine=remainder=limit=max_remainder_coeff_l1=0
    for _ in range(trials):
        n0,dn,N=lapse();m0,dm,M=lapse();beta=[n0*dm[i]-m0*dn[i] for i in range(4)]
        omega=lambda v,w:sub(mul(N[v],M[w]),mul(M[v],N[w]))
        om=[omega(*e) for e in E]
        for j,(v,w) in enumerate(T):
            actual=omega(v,w)
            edge2=[sum(A[i][j]*om[i][k] for i in range(len(E))) for k in range(7)]
            assert actual[0]==0
            assert 2*actual[1]==sum(D[i][j]*beta[i] for i in range(4));limit+=1
            r2=sub([2*y for y in actual],edge2)
            if j<len(E):assert r2==[0]*7
            else:
                assert r2[:3]==[0]*3;remainder+=1
                a,b=[a for a in AX if (v^w)&a];u,z=v^a,v^b
                direct=sub(mul(sub(N[v],N[w]),sub(add(M[v],M[w]),add(M[u],M[z]))),mul(sub(M[v],M[w]),sub(add(N[v],N[w]),add(N[u],N[z]))))
                assert r2==direct
                max_remainder_coeff_l1=max(max_remainder_coeff_l1,sum(abs(c) for c in r2[3:]))
            checks+=1
        for v,w in T[len(E):]:
            a,b=[a for a in AX if (v^w)&a];u,z=v^a,v^b
            assert add(N[v],N[w])[:2]==add(N[u],N[z])[:2]
            assert add(M[v],M[w])[:2]==add(M[u],M[z])[:2]
            affine+=1
    S0={(0,0,0)};S1={(1,0,0),(-1,0,0)};S2={(0,1,0),(0,-1,0)}
    target=(1,1,0)
    addset=lambda a,b:{tuple(x+y for x,y in zip(u,v)) for u in a for v in b}
    sectors=[addset(S0,S0),addset(S0,S1),addset(S1,S0),addset(S0,S2),addset(S2,S0)]
    assert all(target not in s for s in sectors) and target in addset(S1,S2)
    C=10**9;bound=2*73*37*C*C*37**15
    return {'scope':'Original V19 words; reference shrinking chart, not continuum graph refinement or identification with V18 K5. No V61 data.', 'source_hashes':names,'historical_V19_reexecution':{k:curr[k] for k in ['basis_coefficient_checks','random_lapse_coefficient_checks','affine_diagonal_zero_checks','automorphism_coefficient_checks']},'historical_V21_reexecution':v21,'directional_current_map_rank':4,'exact_axis_map_checks':4*len(T),'directional_current_map_twice':D,'new_polynomial_pairs':trials,'pair_coefficient_checks':checks,'first_order_limit_checks':limit,'cubic_remainder_checks':remainder,'affine_remainder_checks':affine,'maximum_tested_twice_remainder_coefficient_l1':max_remainder_coeff_l1,'fourier_support_exclusion_checks':len(sectors),'two_word_weighted_norm_bound_without_hbar':str(bound),'fixed_profile_target_mode':target,'physical_identification_proved':False}

if __name__=='__main__':
    r=verify(sys.argv[1]);pathlib.Path(sys.argv[2]).write_text(json.dumps(r,indent=2)+'\n');print(json.dumps({k:v for k,v in r.items() if k not in ('directional_current_map_twice','source_hashes')},indent=2))
