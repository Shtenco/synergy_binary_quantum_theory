"""Resolve the V18 uniform-sum zero-mode obstruction without discarding zero modes.
Exact weighted Q nullspace, inverse on its complement and a rational gap bound.
This is a new finite reference partition, not a physical continuum IR theorem.
"""
import argparse,io,json,zipfile,hashlib
from pathlib import Path
import numpy as np
import sympy as s
from sympy.polys.matrices import DomainMatrix

def dm(A):return DomainMatrix.from_Matrix(A).convert_to(s.QQ)
def main():
 p=argparse.ArgumentParser();p.add_argument('archive');p.add_argument('--output',default='ZERO_RESULTS.json');a=p.parse_args()
 with zipfile.ZipFile(a.archive) as z:b=z.read(next(n for n in z.namelist() if 'v18_microscopic_hda.zip' in n))
 with zipfile.ZipFile(io.BytesIO(b)) as z:blob=z.read('bqg_reverse_v18/micro_matrices.npz')
 ar=np.load(io.BytesIO(blob));g=list(map(int,ar['gram_diagonal']));D=s.diag(*g);DQ=D[:108,:108];DP=D[108:,108:];raw=ar['raw_integer'];T=sum((s.SparseMatrix((v+v.T).tolist()) for v in raw),s.zeros(140));A=D.inv()*T;Q=A[:108,:108];B=A[:108,108:];C=A[108:,:108]
 N=dm(Q).nullspace().to_Matrix().T;assert N.cols==20 and Q*N==s.zeros(108,20)
 K=N*(N.T*DQ*N).inv()*N.T*DQ;I=s.eye(108);R=I-K;assert K*K==K and K.T*DQ==DQ*K and Q*K==K*Q==s.zeros(108)
 B0=K*B;assert dm(B0).rank()==15;res=C*B0;assert dm(res).rank()==15 and DP*res==res.T*DP
 # Padded inverse on the complementary range; exact fraction-free inversion.
 d=dm(Q+K);num,den=d.inv_den();S=num.to_Matrix()/s.Rational(den)-K
 assert S*Q==Q*S==R and S*K==K*S==s.zeros(108) and DQ*S==S.T*DQ
 bound=max(sum(abs(x) for x in S.row(i)) for i in range(108));gap=1/bound;assert gap>0
 F0=-C*S*B;assert DP*F0==F0.T*DP;rank=dm(F0).rank();assert rank==0
 # Feshbach at z=0 for P extended: only the P <-> ker(Q) coupling.
 W0=(N.T*DQ*N).inv()*N.T*DQ;E=s.zeros(52);E[:32,32:]=C*N;E[32:,:32]=W0*B
 assert dm(E).rank()==30;assert dm(A).rank()==118
 F1=-C*S*S*B;assert DP*F1==F1.T*DP
 # PSD of -F1 follows exactly from C=B^* in weighted metric and self-adjoint S.
 assert -DP*F1==(S*B).T*DQ*(S*B)
 derivative_rank=dm(F1).rank();assert derivative_rank==dm(S*B).rank()
 out={'source_npz_sha256':hashlib.sha256(blob).hexdigest(),'P_old':32,'Q_zero':20,'P_extended':52,'Q_nonzero':88,'zero_mode_coupling_rank':15,'zero_pole_residue_rank':15,'complement_inverse_row_norm':str(bound),'strict_nonzero_Q_gap_lower':str(gap),'gap_lower_numeric':str(gap.evalf(16)),'regular_self_energy_at_zero_rank':rank,'regular_self_energy_derivative_rank':derivative_rank,'extended_P_zero_energy_effective_rank':30,'full_uniform_H_kernel_dim':22,'zero_energy_derivative_negative_semidefinite_gram_identity':True,'regular_self_energy_at_zero_sparse':[[i,j,str(v)] for (i,j),v in sorted(F0.todok().items())],'zero_pole_residue_sparse':[[i,j,str(v)] for (i,j),v in sorted(res.todok().items())],'scope':'Uniform lapse finite V18 diagnostic, scaled A units. Exact D-orthogonal splitting of Q into 20 zero modes and 88 nonzero modes. F(z)=res/z + regular part; keep zero modes in P extended. Gap is for Q complement around zero, not a proof that all extended P modes are slow, nor a physical gauge or RG derivation.'}
 Path(a.output).write_text(json.dumps(out,indent=2)+'\n');print('PASS zero modes',N.cols,'coupling rank',dm(B0).rank(),'Q gap lower',gap.evalf(16),'regular rank',rank,'derivative rank',derivative_rank,'full kernel',22,flush=True)
if __name__=='__main__':main()
