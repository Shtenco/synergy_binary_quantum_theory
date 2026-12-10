"""Intersection of the V46 collective exchange kernel and V48 inferred star constraints.
The star constraints are diagnostics derived from the code, NOT physical BQG dynamics.
"""
import contextlib,io,json
import sympy as sp
with contextlib.redirect_stdout(io.StringIO()):
    import verify_kernel_qfi as q
V,R,T,D,L=q.V,q.R,q.T,q.D,q.L
stars=[sum(1<<(v^(1<<d)) for d in range(4)) for v in V]
parity=sum(1<<v for v in V if v.bit_count()%2==0)
selected=[]; balanced=[]
for i,o in enumerate(R):
    tests=[all((s&m) not in (0,m) for m in stars) for s in o]
    assert len(set(tests))==1
    if tests[0]:
        selected.append(i)
        if all((s&parity).bit_count()==4 for s in o):balanced.append(i)
assert all(i in selected for i in [q.owner[s] for s in (1782,6030,1020)])
res={}
for name,indices in [('star_balanced',selected),('star_parity_balanced',balanced)]:
    B=sp.eye(len(R))[:,indices]; A=T*B
    K=A.nullspace(); U=B*sp.Matrix.hstack(*K) if K else sp.zeros(len(R),0)
    assert T*U==sp.zeros(len(R),len(K))
    if K:
        P=U*(U.T*D*U).inv()*U.T*D
        gram=L.T*D*P*L/96
    else:gram=sp.zeros(3)
    res[name]={'selected_orbits':len(indices),'joint_kernel_dimension':len(K),'projected_code_rank':gram.rank(),'projected_code_gram':[[str(x) for x in row] for row in gram.tolist()]}
print(json.dumps({'scope':'Kinematic inferred star constraints plus historical collective exchange only', 'results':res,'status':'PASS'},indent=2))
