"""Construct an exact hidden C3 coordinate *as a toy extension*, not a derived dimension.
The physical logical translation is an explicit 11-node permutation. Only use
historical V46 orbit data; no changes to the BQG constraint operator.
"""
import itertools as it
import json,math
from pathlib import Path
from collections import defaultdict,Counter
import numpy as np
from access_exact import ALL,V,G,O,owner,rows,sites,perm
A=6015; B=ALL^A
D=rows(B)
assert all(a==b and v[0]==v[4]==v[8] and sum(abs(v[i]) for i in (1,2,3,5,6,7))==0 for (a,b),v in D.items())
GAB=defaultdict(lambda:[[],[],[]])
for s,i in owner.items():GAB[s&B][i].append(s&A)
assert len(GAB)==28
counts=Counter(); mapping={}; phase={}; decode={}
for b,ls in sorted(GAB.items()):
    assert len(ls[0])==len(ls[1])==len(ls[2])
    counts[len(ls[0])]+=1
    for l in ls:l.sort()
    for k in range(len(ls[0])):
        for i in range(3):
            a=ls[i][k];assert a not in mapping
            mapping[a]=ls[(i+1)%3][k];phase[a]=i;decode[a]=(i,b,k)
assert len(mapping)==288 and all(mapping[mapping[mapping[a]]]==a for a in mapping)
assert all(phase[mapping[a]]==(phase[a]+1)%3 for a in mapping)
# Exact reconstruction on every global V46 bitstring: no leakage or missing terms.
for i,o in enumerate(O):
    assert {mapping[s&A]|(s&B) for s in o}==set(O[(i+1)%3])
    assert all(phase[s&A]==i for s in o)
# U and Z act as identity on the remainder of the 11-node computational basis.
assert sum(1 for a in mapping if mapping[a]!=a)==288
# Cyclic coordinate on logical C3: L=2I-U-U^T. Spectrum 0,3,3 exactly.
U=np.roll(np.eye(3,dtype=int),1,axis=0);L=2*np.eye(3,dtype=int)-U-U.T
assert np.array_equal(L@L,3*L) and np.trace(L)==6 and np.array_equal(U@U@U,np.eye(3,dtype=int))
# Natural QFI phase graph from V48, 24G = 6I - A2. Two connected components.
A2=np.array([[(a^b).bit_count()==2 for b in V] for a in V],dtype=int)
Q=6*np.eye(16,dtype=int)-A2
assert np.array_equal(Q@(Q-6*np.eye(16,dtype=int))@(Q-8*np.eye(16,dtype=int)),np.zeros((16,16),dtype=int))
# Trace(Q), trace(Q^2) establish multiplicities 0:2,6:8,8:6 exactly.
assert (np.trace(Q),np.trace(Q@Q))==(96,672)
# Existing historical collective T^2 on the V46 code, not a physical Hamiltonian.
edges=[(1<<a)|(1<<(a^(1<<d))) for a in V for d in range(4) if not a>>d&1]
def apply_T(col):
    out=defaultdict(int)
    for s,v in col.items():
        for e in edges:
            if (s&e).bit_count()==1:out[s^e]+=v
    return dict(out)
cols=[apply_T(dict.fromkeys(o,1)) for o in O]
M=np.array([[sum(cols[i].get(s,0)*v for s,v in cols[j].items())//96 for j in range(3)] for i in range(3)],dtype=int)
assert np.array_equal(M,[[16,8,8],[8,24,0],[8,0,24]])
assert np.array_equal((M-8*np.eye(3,dtype=int))@(M-24*np.eye(3,dtype=int))@(M-32*np.eye(3,dtype=int)),np.zeros((3,3),dtype=int))
C=M@U-U@M
assert int(np.sum(C*C))==384
# A natural all-graph automorphism is trivial on this code.
assert all({perm(s,q)^c for s in o}==set(o) for q,c in G for o in O)
# Spectral-dimension diagnostics: finite C3 and V48 QFI phase graph, no fit.
def ds(t,vals,mults):
    z=sum(m*math.exp(-t*x) for x,m in zip(vals,mults))
    return 2*t*sum(m*x*math.exp(-t*x) for x,m in zip(vals,mults))/z
scan=[{'tau':10**(k/10),'C3_ds':ds(10**(k/10),[0,3],[1,2]),'V48_phase_graph_ds':ds(10**(k/10),[0,6,8],[2,8,6])} for k in range(-30,21)]
# Full U_A and phase operators have exact action only in the chosen kinematic code.
# U_A is one explicit arbitrary reconstruction; it is not obtained from E,K,KKV.
r={'scope':'kinematic logical C3 toy coordinate and exact local recovery, no physical extra dimension', 'accessible_nodes':sites(A),'hidden_nodes':sites(B),'hidden_environment_rank':28,'hidden_probabilities_count_histogram':dict(sorted(counts.items())),'logical_recovery_bitstrings':len(mapping),'three_cycles':len(mapping)//3,'logical_translation_U':U.tolist(),'logical_phase_exponents':[0,1,2],'weyl_relation_on_code':'Z U = exp(2*pi*i/3) U Z','laplacian_C3':L.tolist(),'laplacian_C3_spectrum':[0,3,3],'graph_symmetries_logical_action':'identity','historical_T_squared':M.tolist(),'historical_T_squared_spectrum':[8,24,32],'T_squared_translation_commutator_Frobenius_squared':int(np.sum(C*C)),'historical_QFI_phase_graph_scaled_spectrum':{'0':2,'6':8,'8':6},'spectral_dimension_scan':scan,'decode_and_permutation':[{'a':a,'a_next':mapping[a],'logical':decode[a][0],'environment':decode[a][1],'multiplicity_index':decode[a][2]} for a in sorted(mapping)]}
Path(__file__).with_name('compact_coordinate_results.json').write_text(json.dumps(r,indent=2)+'\n')
print(json.dumps({k:v for k,v in r.items() if k not in ('spectral_dimension_scan','decode_and_permutation')},indent=2))
