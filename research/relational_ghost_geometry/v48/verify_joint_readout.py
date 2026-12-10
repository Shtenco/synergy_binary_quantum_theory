"""Exact local distinguishability after V48 joint-kernel projection."""
import contextlib,io,itertools as it,json
import sympy as sp
with contextlib.redirect_stdout(io.StringIO()):
    import verify_joint_kernel as q
V,R,T,D,L=q.V,q.R,q.T,q.D,q.L
# Recover common kernel in the parity-balanced supported invariant sector.
B=sp.eye(len(R))[:,q.balanced]
U=B*sp.Matrix.hstack(*(T*B).nullspace())
H=U.T*D*U
assert H.det()>0
owner={s:i for i,o in enumerate(R) for s in o}
# Work with a real exact kernel basis, not an orthonormalized approximate basis.
# Same scalar test in nonorthonormal coordinates: U^dag E U = c H.
def form(f,z):
    A=sp.zeros(len(R))
    for i,o in enumerate(R):
        for s in o:
            j=owner.get(s^f)
            if j is not None:A[j,i]+=(-1)**((s&z).bit_count()%2)
    return U.T*A*U

def scalar(M):
    return M==H*(M[0,0]/H[0,0])
report={}
for sites in [(0,),(0,1),(0,3),(0,7),(0,15)]:
    fail=[];total=0;w=None
    for labels in it.product('XYZ',repeat=len(sites)):
        f=sum(1<<i for i,l in zip(sites,labels) if l in 'XY')
        z=sum(1<<i for i,l in zip(sites,labels) if l in 'YZ')
        M=form(f,z);total+=1
        if not scalar(M):
            fail.append(''.join(labels))
            if w is None:w={'operator':fail[-1],'matrix':str(M),'gram':str(H),'generalized_spectrum':{str(k):v for k,v in (H.inv()*M).eigenvals().items()}}
    report[str(sites)]={'operators':total,'non_scalar':fail,'first_witness':w}
assert not report['(0,)']['non_scalar']
assert any(report[str((0,j))]['non_scalar'] for j in (1,3,7,15))
print(json.dumps({'scope':'Exact V48 candidate joint kernel; symmetry representatives, not physical BQG','basis_gram':str(H),'local_readout':report,'code_distance_after_projection':2,'status':'PASS'},indent=2))
