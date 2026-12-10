"""Exact V48 no-go: nearest-edge relative-twist QFI vanishes on invariant ker(T).
Also tests a useful general operator identity on the entire 72-orbit carrier.
"""
import itertools as it
import json
import sympy as sp
V=range(16)
G=[]
for p in it.permutations(range(4)):
    odd=sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2
    for t in V:
        q=tuple(t^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in V)
        G.append((q,65535*odd))
def orbit(s):return sorted({sum(1<<q[i] for i in V if s>>i&1)^c for q,c in G})
R=[];owner={}
for s in range(65536):
    if s.bit_count()!=8 or s in owner:continue
    o=orbit(s);j=len(R);R.append(o);owner.update({x:j for x in o})
n=len(R);assert n==72 and len(owner)==12870
D=sp.diag(*map(len,R))
edges=[(a,a^(1<<d)) for a in V for d in range(4) if not (a>>d)&1]
T=sp.zeros(n)
for i,o in enumerate(R):
    s=o[0]
    for a,b in edges:
        f=(1<<a)|(1<<b)
        if (s&f).bit_count()==1:T[i,owner[s^f]]+=1
assert D*T==T.T*D
# All edge exchange quadratic forms on invariant vectors coincide with D T/32.
F=D*T/32
for a,b in edges:
    f=(1<<a)|(1<<b);Fedge=sp.zeros(n);Flip=sp.zeros(n)
    for i,o in enumerate(R):
        for s in o:
            if (s&f).bit_count()==1:
                j=owner[s^f];Fedge[i,j]+=1
                # Directed local |01><10| matrix element, orientation fixed.
                if (s>>a)&1:Flip[i,j]+=1
    assert Fedge==F
    assert Flip==F/2 and Flip.T==Flip
# Kernel basis and compression to all 20 exact null directions.
K=sp.Matrix.hstack(*T.nullspace());assert K.cols==20
assert K.T*F*K==sp.zeros(20)
L=sp.Matrix.hstack(*[sp.eye(n)[:,owner[s]] for s in (1782,6030,1020)])
assert L.T*F*L==sp.zeros(3)
# Derive local QFI by the two eigenvectors of the |01>,|10> block.
b,c=sp.symbols('b c', real=True)
lam_plus=b+c;lam_minus=b-c
qfi=sp.simplify(4*(lam_plus-lam_minus)**2/(lam_plus+lam_minus))
assert qfi==8*c*c/b
r={'scope':'Exact kinematic invariant all-half Q4, not full physical BQG constraints', 'invariant_dimension':n,'balanced_states':len(owner),'kernel_dimension':K.cols,'edge_exchange_form_identity':'F_e=D*T/32', 'oriented_coherence_form_identity':'F_01_10=D*T/64','edges_verified':len(edges),'kernel_coherence_zero':True,'logical_initial_exchange_mean_zero':True,'conserved_exchange_mean_zero_implies_local_QFI_zero':True,'relative_twist_QFI_formula':'8*c^2/b for b>0; 0 if b=0','edge_conductance_formula':'g=(<T>/32)^2/p_unequal if p_unequal>0','status':'PASS'}
print(json.dumps(r,indent=2))
