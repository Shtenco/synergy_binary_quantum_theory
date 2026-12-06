"""All 32 columns of fixed j=1/2 K5 on unprojected output, no amplitude pruning."""
from factorized_euclidean import PW,SOURCE,coherent
import functools as ft,itertools as it,math,time
import numpy as np
def full_columns(s,node,cutoff):
    assert s==1, "dense reference only for j=1/2"
    initial=[[PW.oriented_intertwiner(v,(s,)*4,2*k) for k in range(s+1)] for v in range(5)]
    @ft.lru_cache(None)
    def projected(v,ops):
        cols=[]
        for T in initial[v]:
            spins=[s]*4
            for op in ops:
                if op[0]=='V': T=PW.apply_volume_tensor_oriented(T,tuple(spins),v)
                else:
                    _,x,y,si,so,i,j=op; other=y if v==x else x; leg=PW.LEGIDX[v,other]
                    assert spins[leg]==si
                    L,R,_=PW.hit_mats(si,so,x,y,i,j)
                    T=PW.apply_axis_np(T,leg,L if v==min(x,y) else R); spins[leg]=so
            ks=PW.allowed_k2_t(*spins)
            cols.append([np.vdot(PW.oriented_intertwiner(v,tuple(spins),k),T) for k in ks])
        return np.array(cols).T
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
                    arr=amp*np.einsum('ai,bj,ck,dl,em->abcdeijklm',*vv,optimize=False).reshape(-1,(s+1)**5)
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
    info=dict(spin2=s,node=node,cutoff2=cutoff,spin_blocks=len(out),primitive_paths=count,local_cache=projected.cache_info()._asdict(),seconds=time.monotonic()-started,source=SOURCE)
    return out,info
