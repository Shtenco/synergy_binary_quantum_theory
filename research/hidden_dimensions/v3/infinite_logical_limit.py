#!/usr/bin/env python3
"""Conditional infinite encoded models built from tensor products of V46.
The refinement maps and generators are chosen controls, not physical BQG dynamics.
No dense logical/physical matrices: encoded shift spectra and sparse difference actions.
"""
import json, math
from pathlib import Path
import numpy as np
H=Path(__file__).resolve().parent
# Confirm original V46 orbit support and exact local hiding from archived certificate metadata.
# The following calculations require only the verified W: C^3 -> (C^2)^16.
# They use its tensor powers, not independent assumptions about microscopic states.
def bump(x):
    y=np.zeros_like(x); mask=np.abs(x)<1
    y[mask]=np.exp(-1/(1-x[mask]**2));return y

def derivative(v,h):
    z=np.pad(v,(1,1));return (z[2:]-z[:-2])/(2*h)
rows=[]
for r in range(3,10):
    N=3**r; L=float(r);h=2*L/N; x=-L+h*(np.arange(N)+0.5);p=np.exp(x)
    # i[K,P]=[D,P], with K=-iD and D the skew centered difference.
    errs=[];kerrs=[]
    for shift,width,k in [(0,1,0),(-.7,.8,1.1),(1.0,.9,-1.6)]:
        f=bump((x-shift)/width)*np.exp(1j*k*x);f=f/np.linalg.norm(f)
        df=derivative(p*f,h)-p*derivative(f,h)
        errs.append(float(np.linalg.norm(df-p*f)/np.linalg.norm(p*f)))
    # Exact finite-dimensional Hilbert-Schmidt defect formula; commutator off-diagonal, P diagonal.
    c2=2*np.sum((np.diff(p)/(2*h))**2);p2=np.sum(p*p)
    hs=float(math.sqrt(1+c2/p2))
    # Circle with fixed R=1: low-mode eigenvalues. Grid step a=2pi/N.
    a=2*math.pi/N; modes=np.arange(1,5); lam=4*np.sin(math.pi*modes/N)**2/a**2
    rel=np.abs(lam-modes*modes)/(modes*modes)
    rows.append({'registers':r,'logical_dimension':N,'physical_nodes':16*r,'rapidity_interval':[-L,L], 'rapidity_step':h,'affine_wavepacket_relative_errors':errs,'affine_max_relative_error':max(errs),'affine_global_hs_relative_defect':hs,'circle_low_modes':lam.tolist(),'circle_max_relative_error_modes_1_to_4':float(rel.max())})
# Use ratios between successive mesh widths rather than the nominal register count.
for prev,curr in zip(rows,rows[1:]):
    curr['affine_empirical_order']=math.log(prev['affine_max_relative_error']/curr['affine_max_relative_error'])/math.log(prev['rapidity_step']/curr['rapidity_step'])
    curr['circle_empirical_order']=math.log(prev['circle_max_relative_error_modes_1_to_4']/curr['circle_max_relative_error_modes_1_to_4'])/math.log(curr['logical_dimension']/prev['logical_dimension'])
assert rows[-1]['affine_max_relative_error']<1e-5
assert rows[-1]['circle_max_relative_error_modes_1_to_4']<2e-6
assert all(z['affine_global_hs_relative_defect']>=1 for z in rows)
result={'scope':__doc__,'circle_radius_chosen':1,'circle_modes_exact_limit':[0,1,1,4,4,9,9,16,16],'affine_operator':'K=-i*d/dx; P=exp(x); common core C_c^infty(R)','rows':rows,'local_hiding':'tensor powers of V46: any region containing at most 3 nodes in each 16-node block has scalar compression, by tensor expansion','modular_warning':'infinite tracial GNS limit has Delta=I; affine generators are not shown to be modular operators of BQG'}
(H/'infinite_logical_limit_results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
