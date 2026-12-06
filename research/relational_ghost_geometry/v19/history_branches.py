#!/usr/bin/env python3
"""Open first-shell F/R audit; local V6 primitive transcription, not physical history."""
import sys,itertools as it,math,json,time,concurrent.futures as cf
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent
sys.path.insert(0,str(ROOT/('bqg_v6' if (ROOT/'bqg_v6').exists() else 'v6')))
from mixed_spin import PW,projected,expanded_steps

def branches(node):
    s0=(1,)*10; ins=[PW.local_spins(s0,v) for v in PW.VERT]; out=[{},{}]; counts=[0,0]
    def execute(seq,pref,which):
        for steps in expanded_steps(seq):
            ops=[[] for _ in PW.VERT];s=list(s0)
            def rec(n,amp):
                if n==len(steps):
                    vs=[projected(v,ins[v],tuple(ops[v])) for v in PW.VERT]
                    if any(not a.size or not np.any(a) for a in vs):return
                    key=tuple(s);a=amp*np.einsum('ai,bj,ck,dl,em->abcdeijklm',*vs,optimize=False).reshape(-1,32)
                    if key in out[which]:out[which][key]+=a
                    else:out[which][key]=a
                    counts[which]+=1;return
                op=steps[n]
                if op[0]=='V':
                    v=op[1];ops[v].append(('V',));rec(n+1,amp);ops[v].pop();return
                _,x,y,i,j=op;k=PW.EIDX[tuple(sorted((x,y)))];si=s[k]
                for so in (si-1,si+1):
                    if so<0:continue
                    assert so<=3,('unsafe wall',so)
                    s[k]=so;loc=('H',x,y,si,so,i,j);ops[x].append(loc);ops[y].append(loc)
                    r=math.sqrt((si+1)/(so+1)) if x<y else math.sqrt((so+1)/(si+1))
                    rec(n+1,amp*r);ops[x].pop();ops[y].pop();s[k]=si
            rec(0,pref)
    for sign,spec in PW.oriented_specs(node):
        for coef,seq in PW.T_sequences(*spec):
            execute(seq,sign*coef,0);execute(PW.adjoint_sequence(seq),sign*coef,1)
    keys=sorted(out[0].keys()|out[1].keys()); F=[];R=[]
    for k in keys:
        a=out[0].get(k);b=out[1].get(k)
        if a is None:a=np.zeros_like(b)
        if b is None:b=np.zeros_like(a)
        F.append(a);R.append(b)
    return keys,F,R,counts
P={'I':np.eye(2),'X':np.array([[0,1],[1,0]]),'Y':np.array([[0,-1j],[1j,0]]),'Z':np.diag([1,-1])}
def kron(w):
    a=np.ones((1,1),complex)
    for p in w:a=np.kron(a,P[p])
    return a

def run(node):
    st=time.monotonic();keys,Fs,Rs,counts=branches(node);F=np.concatenate(Fs);R=np.concatenate(Rs)
    ff=F.conj().T@F;rr=R.conj().T@R;fr=F.conj().T@R;E=(F-R)/(2j);me=E.conj().T@E
    old=json.loads((ROOT/('bqg_v5' if (ROOT/'bqg_v5').exists() else 'v5')/'full_results.json').read_text());ref=np.array(old['node_spectra'][node]);err=float(np.max(abs(np.linalg.eigvalsh(me)-ref)));assert err<1e-9,err
    G=ff+rr;D=ff-rr;C=(fr-fr.conj().T)/(2j);S=(fr+fr.conj().T)/2
    ev,V=np.linalg.eigh(G);assert ev[0]>1e-9
    W=(V/np.sqrt(ev))@V.conj().T;stack=np.concatenate([F@W,R@W]);iso=float(np.linalg.norm(stack.conj().T@stack-np.eye(32)))
    joint=np.block([[ff,fr],[fr.conj().T,rr]]);jmin=float(np.linalg.eigvalsh(joint)[0]);assert jmin>-1e-10
    Y0=kron(''.join('Y' if v==node else 'I' for v in range(5)))
    words=[]
    for env in it.product('IXYZ',repeat=4):
        w=list(env);w.insert(node,'Y');w=''.join(w);words.append((w,kron(w)))
    def pauli(O):
        rows=[(w,float(np.trace(M.conj().T@O).real/32)) for w,M in words];rows.sort(key=lambda x:-abs(x[1]));return {'intrinsic':float(np.trace(Y0@O).real/32),'max':abs(rows[0][1]),'l2':math.sqrt(sum(a*a for _,a in rows)),'nonzero_1e_10':sum(abs(a)>1e-10 for _,a in rows),'top':rows[:8]}
    rho=[]
    for sign in (1,-1):
        x=(np.eye(32)+sign*Y0)/32;a=np.array([[np.trace(ff@x),np.trace(fr.conj().T@x)],[np.trace(fr@x),np.trace(rr@x)]],complex);a/=np.trace(a);rho.append(a)
    td=float(np.sum(abs(np.linalg.eigvalsh(rho[0]-rho[1])))/2)
    phase=[]
    for phi in (0,np.pi/2,np.pi,3*np.pi/2):
        h=G+np.exp(1j*phi)*fr+np.exp(-1j*phi)*fr.conj().T;e=np.linalg.eigvalsh(h);phase.append({'phi_over_pi':float(phi/np.pi),'min':float(e[0]),'max':float(e[-1]),'trace':float(np.trace(h).real)})
    report={'node':node,'input_dim':32,'output_blocks':len(keys),'output_rows':F.shape[0],'primitive_paths':counts,'max_spin2':max(max(k) for k in keys),'V5_E_spectrum_error':err,'real_branch_max_imag':float(max(np.max(abs(F.imag)),np.max(abs(R.imag)))),'joint_gram_min_eigenvalue':jmin,'normalization_isometry_error':iso,'history_intensity_eigenvalues':ev.tolist(),'history_intensity_trace':float(np.trace(G).real),'E_gram_trace':float(np.trace(me).real),'rate':pauli(D),'phase':pauli(C),'cosine':pauli(S),'normalized_rate':pauli(W@D@W),'normalized_phase':pauli(W@C@W),'history_trace_distance_source_orientation':td,'phase_scan':phase,'F_R_difference_norm':float(np.linalg.norm(F-R)),'seconds':time.monotonic()-st}
    np.savez_compressed(HERE/f'node{node}_history_grams.npz',FF=ff,RR=rr,FR=fr,EGram=me)
    (HERE/f'node{node}_history.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({k:v for k,v in report.items() if k not in ('history_intensity_eigenvalues','phase_scan')},indent=2),flush=True)
    return report
if __name__=='__main__':
    nodes=list(map(int,sys.argv[1:])) or list(range(5))
    with cf.ProcessPoolExecutor(max_workers=min(3,len(nodes))) as p:rows=list(p.map(run,nodes))
    (HERE/'history_results.json').write_text(json.dumps({'scope':'Local V6 transcription of frozen K5 Euclidean ordered primitive histories, open outputs, no magnitude pruning; no Lorentzian or physical rigging map','nodes':rows},indent=2)+'\n')
