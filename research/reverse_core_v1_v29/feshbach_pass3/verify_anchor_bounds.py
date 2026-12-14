#!/usr/bin/env python3
"""Independent rational upper norm bound for the archived V26 anchor block,
and upper Gram bound for the OMEGA III private-row interval certificate.
Together with previously certified lower bounds this brackets the norm of
minimum private-row corrections, not the full physical kernel.
"""
import argparse,json,hashlib
from fractions import Fraction as F
from pathlib import Path
import sympy as s

def positive(M):
 # Fraction-free exact elimination; pivots are leading principal minors.
 A=[list(map(int,r)) for r in M.tolist()];n=len(A);prev=1;ps=[]
 for k in range(n):
  x=A[k][k];assert x>0,(k,x);ps.append(x)
  for i in range(k+1,n):
   for j in range(k+1,n):
    v,r=divmod(x*A[i][j]-A[i][k]*A[k][j],prev);assert r==0;A[i][j]=v
  for i in range(k+1,n):A[i][k]=0
  prev=x
 return {'positive_minors':n,'last_minor_sha256':hashlib.sha256(str(ps[-1]).encode()).hexdigest()}

def main():
 p=argparse.ArgumentParser();p.add_argument('center');p.add_argument('private_results');p.add_argument('--output',default='ANCHOR_BOUNDS.json');a=p.parse_args()
 raw=[0]*4096
 for x in Path(a.center).read_text().split():i,v=map(int,x.split(':'));raw[i]=v
 assert sum(x*x for x in raw)==798457861608540744114089
 assert sum((i+1)*x for i,x in enumerate(raw))==-16637621429797890
 B=s.Matrix(64,64,raw);d=2**40
 # 2229/10000 bounds the center, and inherited radius <4e-9.
 upper=F(2229,10000);rad=F(4,10**9);true_upper=F(223,1000)
 assert F(11676179,d*d)<rad*rad and upper+rad<true_upper
 anchor_cert=positive(upper.numerator**2*d*d*s.eye(64)-upper.denominator**2*(B.T*B))
 res=json.loads(Path(a.private_results).read_text());N=s.zeros(128);den=res['center_denominator'];err=F(res['row_sum_error_upper'])
 for i,j,v in res['center_sparse']:N[i,j]=v
 assert N==N.T
 true_G_upper=F(491,1000);center_upper=true_G_upper-err;assert center_upper>0
 private_cert=positive(center_upper.numerator*den*s.eye(128)-center_upper.denominator*N)
 true_G_lower=F(res['unweighted_gram_lower']);lower_s=F(2099,100000)
 C_low=192*lower_s**2/81;C_high=192*true_upper**2/81
 g_low=true_G_lower/3**17;g_high=true_G_upper/3**17
 Kmax=C_high/g_low;Kmin=C_low/g_high
 assert 0<Kmin<Kmax
 out={'scope':__doc__,'anchor_center_sha256':hashlib.sha256(Path(a.center).read_bytes()).hexdigest(),'anchor_norm_upper':str(true_upper),'anchor_center_norm_upper':str(upper),'anchor_upper_certificate':anchor_cert,'private_Gram_upper':str(true_G_upper),'private_upper_certificate':private_cert,'C_selected_gram_lower':str(C_low),'C_selected_gram_upper':str(C_high),'private_weighted_Gram_lower':str(g_low),'private_weighted_Gram_upper':str(g_high),'minimum_private_correction_squared_lower':str(Kmin),'minimum_private_correction_squared_upper':str(Kmax),'G_private_projection_lower':str(1/(1+Kmax)),'G_private_projection_upper':str(1/(1+Kmin)),'G_full_selected_projection_lower':str(1/(1+Kmax)),'full_original_kernel_claim':False}
 Path(a.output).write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True);print('G lower',float(1/(1+Kmax)),'G upper private',float(1/(1+Kmin)),'K min max',float(Kmin),float(Kmax),flush=True)
if __name__=='__main__':main()
