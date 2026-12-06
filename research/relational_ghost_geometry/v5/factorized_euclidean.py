"""Unpruned factorized-input evaluation of original K5 Euclidean primitives.
Repo run: python research/relational_ghost_geometry/v4/factorized_euclidean.py --spin2 4 --node 0
Local mode uses a minimal audited transcription, not an independent production checkout.
"""
import argparse, functools as ft, itertools as it, json, math, pathlib, sys, time
import numpy as np
HERE=pathlib.Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]/'scripts'))
try:
    import k5_peter_weyl_safe_hda_column as PW
    import peter_weyl_zeroaware_volume_migration_experiment as ZVM
    ZVM.patch_and_clear()
    SOURCE='repository_original_primitives'
except ModuleNotFoundError:
    import pw_core as PW
    SOURCE='local_transcription_of_audited_primitives'

@ft.lru_cache(None)
def coherent(s):
    ns=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
    vectors=[]
    for x,y,z in ns:
        a=np.sqrt((1+z)/2); b=(x+1j*y)/(2*a)
        vectors.append(np.array([math.sqrt(math.comb(s,k))*a**(s-k)*b**k for k in range(s+1)]))
    t=np.einsum('i,j,k,l->ijkl',*vectors)
    c=np.array([np.vdot(PW.intertwiner_tensor_cached((s,)*4,K),t) for K in range(0,2*s+1,2)])
    return c/np.linalg.norm(c)

def calc(s,node,cutoff,mode='coherent',K=0):
    # Input local tensors built by linearity from original oriented intertwiners.
    cs=coherent(s); unit=np.zeros(s+1,complex); unit[0]=1
    coeffs=[cs.copy() if mode=='coherent' else unit.copy() for _ in range(5)]
    if mode=='w5': coeffs[0][:]=0; coeffs[0][K//2]=1
    initial=[sum((c*PW.oriented_intertwiner(v,(s,)*4,2*k) for k,c in enumerate(coeffs[v])),np.zeros((s+1,)*4,complex)) for v in range(5)]
    @ft.lru_cache(None)
    def projected(v,ops):
        T=initial[v]; spins=[s]*4
        for op in ops:
            if op[0]=='V': T=PW.apply_volume_tensor_oriented(T,tuple(spins),v)
            else:
                _,x,y,si,so,i,j=op; other=y if v==x else x; leg=PW.LEGIDX[v,other]
                assert spins[leg]==si
                L,R,_=PW.hit_mats(si,so,x,y,i,j)
                T=PW.apply_axis_np(T,leg,L if v==min(x,y) else R); spins[leg]=so
        ks=PW.allowed_k2_t(*spins)
        return np.array([np.vdot(PW.oriented_intertwiner(v,tuple(spins),k),T) for k in ks])
    out={}; count=0; started=time.monotonic()
    def execute(seq, pref):
        nonlocal count
        # Expand the path auxiliary indices in the same order as PW.apply_path_branch.
        alternatives=[]
        for op in seq:
            if op[0]=='V': alternatives.append([(op,)])
            else:
                _,path,io,ii=op; paths=[]
                for mid in it.product(range(2),repeat=len(path)-2):
                    col=(io,)+mid+(ii,)
                    paths.append(tuple(('H',x,y,col[r],col[r+1]) for r,(x,y) in enumerate(zip(path[:-1],path[1:]))))
                alternatives.append(paths)
        for choice in it.product(*alternatives):
            steps=sum(choice,()); ops=[[] for _ in range(5)]; spins=[s]*10
            def branch(n,amp):
                nonlocal count
                if n==len(steps):
                    key=tuple(spins); vv=[projected(v,tuple(ops[v])) for v in range(5)]
                    if any(len(a)==0 for a in vv):return
                    arr=amp*np.einsum('i,j,k,l,m->ijklm',*vv,optimize=False)
                    if key in out:out[key]+=arr
                    else:out[key]=arr
                    count+=1;return
                op=steps[n]
                if op[0]=='V':
                    v=op[1];ops[v].append(('V',));branch(n+1,amp);ops[v].pop();return
                _,x,y,i,j=op;edge=PW.EIDX[tuple(sorted((x,y)))];si=spins[edge]
                for so in (si-1,si+1):
                    if so<0 or so>cutoff:continue
                    spins[edge]=so;local=('H',x,y,si,so,i,j);ops[x].append(local);ops[y].append(local)
                    # Original hit normalization; matrices applied only when the local tensor is projected.
                    r=math.sqrt((si+1)/(so+1)) if x<y else math.sqrt((so+1)/(si+1))
                    branch(n+1,amp*r);ops[x].pop();ops[y].pop();spins[edge]=si
            branch(0,pref)
    for sign,spec in PW.oriented_specs(node):
        for coef,seq in PW.T_sequences(*spec):
            execute(seq,-.5j*sign*coef)
            execute(PW.adjoint_sequence(seq),+.5j*sign*coef)
    norm2=sum(float(np.vdot(x,x).real) for x in out.values()); support=sum(int(np.count_nonzero(np.abs(x)>1e-10)) for x in out.values())
    info=dict(spin2=s,node=node,cutoff2=cutoff,mode=mode,K2=K,norm2=norm2,support=support,spin_blocks=len(out),primitive_paths=count,local_cache=projected.cache_info()._asdict(),seconds=time.monotonic()-started,source=SOURCE,scope='finite Euclidean map of chosen input, no H_L or physical kernel; no intermediate amplitude pruning')
    return out,info

def main():
    p=argparse.ArgumentParser();p.add_argument('--spin2',type=int,default=4);p.add_argument('--node',type=int,default=0);p.add_argument('--cutoff2',type=int);p.add_argument('--mode',choices=['w5','coherent'],default='coherent');p.add_argument('--K2',type=int,default=0);p.add_argument('--output',type=pathlib.Path);x=p.parse_args()
    _,result=calc(x.spin2,x.node,x.cutoff2 or x.spin2+3,x.mode,x.K2); print(json.dumps(result,indent=2));
    if x.output:x.output.write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
