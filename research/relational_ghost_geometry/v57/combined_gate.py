#!/usr/bin/env python3
"""Use saved V55 E witnesses after the V57 even-orbit elimination. No new old amplitude evaluation."""
import json,math
import numpy as np
import orbit_gate as G
C,M,P,HERE=G.C,G.M,G.P,G.HERE
# The remaining carrier has the odd orbit and the all-half anchor only.
rows=[];ids=[];rejected=[]
with np.load(M.BASE/'rooted_open_EK.npz') as z:
 for row in C.rows:
    t=tuple(row['spins_out']);h=[x for x in G.pre(t,0) if x[0]!='even'];k=row['block']
    if h==[('odd','E',C.odd)]:rows.append(z[f'E{k}']);ids.append(k)
    else:rejected.append(dict(block=k,possible=[(x[0],x[1],list(x[2])) for x in h]))
A=np.vstack(rows);sv=np.linalg.svd(A,compute_uv=False);rank=int(sum(sv>1e-10));assert rank==A.shape[1]
# Verify conservative uniqueness for each of the selected output parities under one
# transformation to each of 16 vertices, plus for every distinct odd assignment.
# Full group covariance would transport these same amplitude ranks, not a new amplitude run.
trans=[];seen=set()
for g in G.G:
 v,x=g[0],G.move(C.odd,g)
 if (v,x) in seen:continue
 seen.add((v,x));trans.append(g)
for g in trans:
 for r in C.rows:
    if r['block'] not in ids:continue
    t=G.move(tuple(r['spins_out']),g);h=[y for y in G.pre(t,g[0]) if y[0]!='even'];assert h==[('odd','E',G.move(C.odd,g))]
with np.load(HERE/'complete_stack.npz') as z:
 B,AA=z['B'],z['A'];Z=np.column_stack((B,-AA));sv2=np.linalg.svd(Z,compute_uv=False);rk=int(sum(sv2>1e-9));sr=np.sqrt(np.maximum(0,np.linalg.eigvalsh(z['schur'])));r=json.load(open(HERE/'complete_stack_results.json'))['progress'][-1];rs=r['R_singular_values'];assert rk==224 and r['R_rank']==96
# Original V40 archived scalar compression for the code. Not a newly computed Gram.
q=2.595126867271097
report=dict(scope='Conditional numerical exclusion of V46 plus two specified spin orbits for the V41/V42 fixed Q4 candidate. Unique source checks conservative; all-node rank transport requires signed covariance. No full H or physical kernel claim.',even_assignments=96,odd_assignments=24,all_half_anchor_dimension=3,odd_unique_rows=len(ids),odd_unique_blocks=ids,odd_rejected_blocks=rejected,odd_active_stack_shape=list(A.shape),odd_active_rank=rank,odd_min_singular=float(sv[-1]),odd_min_H_singular=float(2*sv[-1]/3),odd_distinct_root_source_pairs=len(seen),odd_translated_output_checks=len(seen)*len(ids),odd_roots=len({v for v,x in seen}),odd_assignments_covered=len({x for v,x in seen}),selected_joint_shape=list(Z.shape),selected_joint_rank=rk,selected_joint_nullity=Z.shape[1]-rk,schur_min_positive=rs[95],schur_max_numerical_null=rs[96],archived_V40_code_E_gram=q,conditional_normalized_V46_H_lower=math.sqrt(4*q/9),conclusion='For this restricted 121-sector carrier, conditional on amplitude support/factorization and signed covariance: even orbit eliminated by full-rank B-only witness, then odd orbit eliminated by archived E-only witness, then V46 excluded by V40 positive Gram and grading. Does not exclude other correction orbits, spin assignments, or the full BQG theory.')
(HERE/'combined_gate_results.json').write_text(json.dumps(report,indent=2)+'\n');print({k:v for k,v in report.items() if k not in ('odd_rejected_blocks','odd_unique_blocks')})
