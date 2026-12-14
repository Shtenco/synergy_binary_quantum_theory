"""Exact Schur elimination on the original V18 140D graph-changing-mask reference.
P is the archive's 32 fully active states, NOT a proven IR spectral projector.
H = 2 sqrt(2) A in the orthonormal representation. A=D^{-1}(raw+raw^T)
in the unnormalized Gauss coordinates. All reported energies use A units.
"""
import argparse,hashlib,io,itertools as it,json,zipfile
from pathlib import Path
import numpy as np
import sympy as s
from sympy.polys.matrices import DomainMatrix

def sha(b):return hashlib.sha256(b).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('archive');p.add_argument('--output',default='V18_RESULTS.json');a=p.parse_args()
 with zipfile.ZipFile(a.archive) as z:
  b=z.read(next(n for n in z.namelist() if 'v18_microscopic_hda.zip' in n))
 archive_sha=sha(b);zz=zipfile.ZipFile(io.BytesIO(b));assert zz.testzip() is None
 prefix='bqg_reverse_v18/';count=0
 for line in zz.read(prefix+'SHA256SUMS').decode().splitlines():
  if not line.strip():continue
  h,n=line.split(maxsplit=1);n=n.strip().lstrip('*').removeprefix('./');assert sha(zz.read(prefix+n))==h;count+=1
 bb=zz.read(prefix+'micro_matrices.npz');data=np.load(io.BytesIO(bb));raw=data['raw_integer'];g=list(map(int,data['gram_diagonal']));D=s.diag(*g);DQ=D[:108,:108];DP=D[108:,108:];invDP=DP.inv();invDQ=DQ.inv();n=140
 assert raw.shape==(5,140,140) and min(g)>0
 R=[s.MutableSparseMatrix((v+v.T).tolist()) for v in raw];A=[D.inv()*r for r in R]
 assert all(D*x==x.T*D and x[108:,108:]==s.zeros(32) for x in A)
 assert all(np.max(np.abs(2*np.sqrt(2)*(v+v.T)/np.sqrt(np.outer(g,g))-h))<1e-11 for v,h in zip(raw,data['H']))
 # a single exact z for all five, guaranteed outside spectra of all Q blocks
 bound=max(sum(abs(x[i,j]) for j in range(108)) for x in A for i in range(108));z0=int(s.ceiling(bound))+1
 # include the full uniform sum, independently of a physical lapse choice
 U=sum(R,s.zeros(n));rlist=R+[U];Aall=A+[D.inv()*U];bound=max(sum(abs(x[i,j]) for j in range(140)) for x in Aall for i in range(140));z0=int(s.ceiling(bound))+1
 res=[];F=[];M=[]
 for label,r,x in zip([f'node_{i}' for i in range(5)]+['uniform'],rlist,Aall):
  q=x[:108,:108];b=r[:108,108:];c=invDP*r[108:,:108];m=c*x[:108,108:];M.append(m)
  qr=DomainMatrix.from_Matrix(q).convert_to(s.QQ).rank();br=DomainMatrix.from_Matrix(b).convert_to(s.QQ).rank(); B=x[:108,108:];zero_overlap=DomainMatrix.from_Matrix(q.row_join(B)).convert_to(s.QQ).rank()-qr; annih=(q*B==s.zeros(108,32))
  if label.startswith("node_"): assert annih and zero_overlap==br
  # solve at z0 using rational fraction-free elimination
  L=z0*DQ-r[:108,:108];dm=DomainMatrix.from_Matrix(L).convert_to(s.ZZ);bm=DomainMatrix.from_Matrix(b).convert_to(s.ZZ);num,den=dm.solve_den(bm);X=num.to_Matrix()/s.Integer(den)
  assert L*X==b;f=c*X;assert DP*f==f.T*DP;F.append(f)
  # Independent full-H resolvent identity on P, by reconstructing 140x32 columns.
  inv=(z0*s.eye(32)-f).inv();V=s.Matrix.vstack(X*inv,inv);rhs=s.Matrix.vstack(s.zeros(108,32),s.eye(32));assert (z0*s.eye(n)-x)*V==rhs
  # Eigenspaces of Q at zero not generally high energy; report exact nullity.
  res.append({'name':label,'Q_rank':qr,'Q_zero_nullity':108-qr,'coupling_rank':br,'coupling_to_zero_modes_rank':zero_overlap,'QHQ_QHP_zero':annih,'second_order_rank':DomainMatrix.from_Matrix(m).convert_to(s.QQ).rank(),'schur_rank':DomainMatrix.from_Matrix(f).convert_to(s.QQ).rank(),'schur_nonzero_entries':len(f.todok()),'schur_matrix_sparse':[[i,j,str(v)] for (i,j),v in sorted(f.todok().items())],'second_order_matrix_sparse':[[i,j,str(v)] for (i,j),v in sorted(m.todok().items())]})
 def comms(mats):
  out=[]
  for i,j in it.combinations(range(5),2):
   C=mats[i]*mats[j]-mats[j]*mats[i];entries=sorted(C.todok().items());out.append({'pair':[i,j],'nonzero_entries':len(entries),'first_exact_witness':([*entries[0][0],str(entries[0][1])] if entries else None)})
  return out
 result={'source_archive_sha256':archive_sha,'archive_manifest_checks':count,'matrix_npz_sha256':sha(bb),'scaled_A_units':'H=2 sqrt(2) A after orthonormalization','P_dim':32,'Q_dim':108,'z_exact':z0,'max_full_row_sum':str(bound),'exact_full_resolvent_checks':6,'blocks':res,'second_order_commutators':comms(M),'exact_schur_commutators':comms(F),'scope':'Original V18 finite SO(5) K5 Gauss reference, not physical Lorentzian PW H or SM. Fully active P is not a proved IR band; evaluations at z above spectrum are exact resolvent diagnostics, not low-energy pole or connection derivations.'}
 Path(a.output).write_text(json.dumps(result,indent=2)+'\n');print('V18',count,'checks; z',z0,'Q nullities',[(v['name'],v['Q_zero_nullity'],v['coupling_rank']) for v in res],flush=True);print('noncommuting second-order pairs',sum(x['nonzero_entries']>0 for x in result['second_order_commutators']),'noncommuting exact Schur pairs',sum(x['nonzero_entries']>0 for x in result['exact_schur_commutators']),flush=True);print('PASS all exact full resolvent checks',flush=True)
if __name__=='__main__':main()
