#!/usr/bin/env python3
"""Exact V19/V20/V29 representation reserve and unsigned readout test."""
import hashlib, importlib.util, itertools as it, json, pathlib, sys, math
from fractions import Fraction as F
HASHES={
 'V19/bqg_pw_hda_v19/README.md':'e249b62799ead7b431ea0d603c78a6249f09c2a6a5a3135be820421ecd885ff0',
 'V19/bqg_pw_hda_v19/currents_results.json':'b7b5319d0ccecad7b2bd0dbcb929c1d509f17656d9977eb4c6421472f225a244',
 'V29/bqg_reverse_v29/README.md':'1eb5482fafefa3821bf6ca208b239e2e49ccd27c4a767670ac5cabfacec330be',
 'V29/bqg_reverse_v29/verify.py':'1f4840e6bd4aec00806048e3ab68fe08ee399b2bf0235a32fa645ed5c6c4424c',
 'V29/bqg_reverse_v29/v26_return_results.json':'c4ff5b833961d106f2ac2e9aa62ed7de9e9f1348dc28ffdbb785d577ae951636',
 'V20/bqg_reverse_v20/README.md':'a6d347eee3879abef16c4f4c69db7f1cbde391c414b5ff08c86eb62b8d22c72b',
}
def cycles(p):
    u=set(range(len(p)));out=[]
    while u:
        v=min(u);n=0
        while v in u:u.remove(v);v=p[v];n+=1
        out.append(n)
    return tuple(sorted(out))
def power(p,n):
    q=tuple(range(len(p)))
    for _ in range(n):q=tuple(p[i] for i in q)
    return q
def verify(path):
    spec=importlib.util.spec_from_file_location('bqg_archive',path)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);p=m.payload()
    raw={k:m.original_bytes(p,k) for k in HASHES}
    hashes={k:hashlib.sha256(v).hexdigest() for k,v in raw.items()}
    assert hashes==HASHES
    v26=json.loads(raw['V29/bqg_reverse_v29/v26_return_results.json'])
    assert v26['exact_row_rank']==16*65536 and sorted(v26['target_stabilizer_characters'])==[0,256,256,65536]
    assert F(v26['return_adjoint_singular_lower_squared'])==F(32041,300000000)
    curr=json.loads(raw['V19/bqg_pw_hda_v19/currents_results.json'])
    E=list(map(tuple,curr['edge_labels']));P=list(map(tuple,curr['pair_labels']));C=curr['twice_current_matrix']
    I=range(4);V=range(16);bit=lambda v,i:(v>>i)&1
    W=[[F((-1)**bit(v,i),4) for v in V] for i in I]
    assert all(sum(W[i])==0 for i in I)
    assert all(sum(W[i][v]*W[j][v] for v in V)==int(i==j) for i,j in it.product(I,repeat=2))
    J=[[sum(C[e][k] for e,(v,w) in enumerate(E) if v^w==1<<i) for k in range(len(P))] for i in I]
    assert all(J[i][k]==2*(bit(w,i)-bit(v,i)) for i in I for k,(v,w) in enumerate(P))
    singlet={(1,1,1,1):2,(1,1,2):0,(2,2):2,(1,3):-1,(4,):0}
    sums={name:0 for name in ('A','X','E','Y')};inv={name:0 for name in sums};checks=0
    for t,pi in it.product(V,it.permutations(I)):
        g=tuple(t^sum(bit(v,i)<<pi[i] for i in I) for v in V)
        tr=math.prod(singlet[cycles(power(pi,n))] for n in cycles(g))
        fixed=sum(v==g[v] for v in V)
        sign=(-1)**sum(pi[i]>pi[j] for i,j in it.combinations(I,2))
        trU=sum((-1)**bit(t,i) for i in I if pi[i]==i)
        chars=dict(A=tr,X=tr*sign*fixed,E=tr*(fixed-1),Y=tr*trU)
        for i,v in it.product(I,V):
            assert W[pi[i]][g[v]]==(-1)**bit(t,pi[i])*W[i][v];checks+=1
        for name,c in chars.items():inv[name]+=c
        if t==0 and pi==tuple(I):assert chars==dict(A=65536,X=16*65536,E=15*65536,Y=4*65536)
        else:
            for name,c in chars.items():sums[name]+=abs(c)
    assert sums==dict(A=27776,X=51200,E=53376,Y=12928)
    assert inv['A']==243*384
    T_off=96*(0+256+256);d=65536
    identity=(96-2*16-15-4)*d
    off=T_off+2*sums['X']+sums['E']+sums['Y']
    assert identity>off
    vals=[[4*w for w in W[i] for _ in (0,1)] for i in I]
    assert all(sum(v)==0 for v in vals)
    moments=[[sum(a*b for a,b in zip(vals[i],vals[j]))/32 for j in I] for i in I]
    assert moments==[[F(int(i==j)) for j in I] for i in I]
    dh_sq=12*F(179,10000)**2
    assert dh_sq>F(62,1000)**2
    return dict(scope='V19/V20/V29: exact representation and quadratic-readout construction, not a computed full-current rank or physical HDA.',source_hashes=hashes,group_elements=384,original_current_coefficient_checks=4*len(P),walsh_covariance_checks=checks,anchor_dimension=d,selected_target_dimension=96*d,directional_frame_dimension=4*d,even_reserve_dimension=15*d,off_identity_abs=sums,virtual_identity_dimension=identity,virtual_off_identity_abs_upper=off,strict_character_margin=identity-off,irreducible_multiplicity_lower_factor=str(F(identity-off,384)),quadratic_readout_moments=[[str(x) for x in row] for row in moments],fixed_node_DH_norm_lower_squared=str(dh_sq),fixed_node_DH_norm_lower_approx=math.sqrt(float(dh_sq)),full_current_response_can_vanish=True,full_current_rank_computed=False,physical_HDA_proved=False)
if __name__=='__main__':
    r=verify(sys.argv[1]);out=json.dumps(r,indent=2)+'\n';pathlib.Path(sys.argv[2]).write_text(out);print(out,end='')
