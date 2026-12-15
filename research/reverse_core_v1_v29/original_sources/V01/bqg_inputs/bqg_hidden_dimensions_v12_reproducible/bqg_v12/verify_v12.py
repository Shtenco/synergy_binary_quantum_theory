"""Quick verification of archived interval witness and reported V12 gates."""
import json,numpy as np
from pathlib import Path
from interval_b import B,eye
H=Path(__file__).parent
load=lambda p:json.loads((H/p).read_text())
q=np.load(H/'kkv_interval_matrix.npz');M=B(q['center'],q['radius']);Y=B(q['left_inverse']);d=(eye(64)-Y@M).normbound();assert d<1 and d<3.619e-8
q=np.load(H/'boundary_anchor_interval.npz');assert (eye(64)-B(q['left_inverse'])@B(q['center'],q['radius'])).normbound()<1
r=load('two_half_results.json');assert r['roots_checked']==16 and r['excluded_total']==617
r=load('logical_kl_exact_certificate.json');assert r['certified'] and r['contraction_bound']<.065 and r['self_map_image_bound']<r['ball_radius']==.0001
r=load('mixed_witness_certificate.json');assert r['certified'] and r['non_scalar_diagonal_difference_lower']>.00123
r=load('mixed_error_results.json');assert sum(x['tested'] for x in r['records'])==3675
r=load('boundary_dimensions_results.json');assert r['joint_logical_active_rank']==64 and r['active_dimensions']['both']==36
r=load('coupled_boundary_results.json');assert r['computed']==2 and r['input_sectors']==16
r=load('volume_certificate.json');assert r['normalized_anchor_lower']>.55765
print('PASS: two interval inverse witnesses, exact local KL root-ball certificate, robust mixed-error obstruction, 16-root support proof, exact boundary dimensions, 2/16 boundary blocks, positive anchor volume. No full physical kernel/HDA claim.')
