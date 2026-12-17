"""Strict mixed E+KKV compensation from only the two completed source families.
Exact remote proportionality lets us bound the auxiliary rank from above.
"""
from verify import *
from quotient import H,local_phase
from collections import Counter
def local_transfer(v,s,t,ops,k):
    inside=tuple(i for i,w in enumerate(N[v]) if f.edge(v,w) in A+B)
    other=tuple(i for i in range(4) if i not in inside)
    u=vector(v,s,(inside,other),k);z=vector(v,t,(inside,other),k)
    val=S.S.Zero
    for m,factor in u.items():
        m=list(m)
        for x,y,si,so,i,j in ops:
            l=N[v].index(y if v==x else x)
            if x<y:
                h=1-2*(i if v==x else j);new=m[l]+h
                cg=C.cg(si,1,so,m[l],h,new)
            else:
                h=1-2*(j if v==y else i);new=m[l]-h
                cg=C.cg(so,1,si,new,h,m[l])
            if cg==0:factor=0;break
            factor*=cg;m[l]=new
        if factor:val+=factor*z.get(tuple(m),0)
    return S.simplify(val)
def prove_proportional(a,b):
    s,t=state(*a),state(*b);[q]=[q for q in f.QS if N0.valid(s,t,q)]
    ns=N0.nodes(q);ratios={v:set() for v in ns[1:]}
    for x,y in (q,q[::-1]):
        path=(0,x,x^y,y,0)
        for ix in product(range(2),repeat=5):
            ops={v:[] for v in ns}
            for (u,v),i,j in zip(zip(path,path[1:]),ix[:-1],ix[1:]):
                e=f.edge(u,v);z=(u,v,s[e],t[e],i,j);ops[u].append(z);ops[v].append(z)
            for v in ns[1:]:
                l,r=[local_transfer(v,P.local(s,v),P.local(t,v),ops[v],k) for k in (0,2)]
                if l==0:assert r==0
                else:ratios[v].add(S.simplify(r/l))
    assert all(len(z)==1 and next(iter(z))!=0 for z in ratios.values()),ratios
    return {v:str(next(iter(z))) for v,z in ratios.items()}
def prove_parity(a,b):
    # Zero-channel E is sign covariant under each internal plane swap.
    # Its root entry vanishes exactly when the corresponding phases disagree.
    g,sg,_=next((g,sg,tr) for g,sg,tr in H if tuple(g[v] for v in AX)==(2,1,4,8))
    assert sg==-1
    # Both E transitions are equivalent up to plane swap. Either internal
    # swap may give the same selection rule.
    s,t=state(*a),state(*b)
    mask=[[local_phase(g,t,i)*sg==local_phase(g,s,j) for j in range(min(a)+1)] for i in range(min(b)+1)]
    assert mask==[[bool((i+j)%2) for j in range(min(a)+1)] for i in range(min(b)+1)],mask
    return mask
def main():
    from core98 import audit98
    audit98()
    eblocks={}
    proof={}
    for a,b in [((2,3),(1,3)),((2,3),(2,2))]:
        proof[str((a,b))]=dict(ratios=prove_proportional(a,b),mask=prove_parity(a,b))
        eblocks[a,b]=E(a,b)
    print('exact remote E ratios and parity',proof,flush=True)
    kblocks=[]
    for n in (0,1):
        a,b=cases[n];F,L=unpack(f'all98/raw{n}f.json');B,R=unpack(f'all98/raw{n}b.json')
        [(p,q)]=list(pair(state(*a),state(*b)));k=8 if p==q else 16
        kblocks.append(((F-B.transpose(0,2,1))*(k<<62),(L+R.transpose(0,2,1))*(k<<62)))
    swap=patterns[:,[3,4,5,0,1,2]]@np.array([32,16,8,4,2,1])
    res=[]
    for h in range(64):
        def mat(k):
            A0,B0=kblocks[0][k],kblocks[1][k]
            A1,B1=eblocks[((2,3),(1,3))][k],eblocks[((2,3),(2,2))][k]
            Z=np.zeros((2,3),object)
            return np.block([[A0[h],B0[swap[h]]],[B0[h],A0[swap[h]]],[A1[h],Z],[Z,A1[swap[h]]],[B1[h],B1[swap[h]]]])
        X,R=mat(0),mat(1)
        rank,lo,defect,ix=rank_lower(X,R)
        res.append(dict(channel=h,rank=rank,gram=str(lo),defect=str(defect),rows=ix))
    print('rank distribution',Counter(x['rank'] for x in res),flush=True)
    # Auxiliary rank <=5: odd input columns (one per source) contribute
    # at most two; even columns have support only on three auxiliary rows.
    # For rank six this leaves >=1-dimensional compensated target image.
    # Action of H on the pattern orbit; stabilizer may act by an arbitrary
    # orthogonal representation, but at least one real dimension is present.
    # No exact auxiliary rank lower bound is needed: d>=1 suffices.
    todo={tuple(x) for x in patterns};out=[]
    good={x['channel'] for x in res if x['rank']==6}
    def pull(p,g):return tuple(p[remote.index(g[v])] for v in remote)
    while todo:
        p=min(todo);orb={pull(p,g) for g,sg,tr in H};todo-=orb
        if p==(0,)*6:continue # previous entire zero channel already counted
        if not all(int(''.join(map(str,x)),2) in good for x in orb):continue
        # Even if dimension of compensated image >1, the trace inequality
        # on tensor product gives a lower bound d*(512-sum |tr|)/|stab|.
        traces=[tr for g,sg,tr in H if pull(p,g)==p]
        assert traces.count(512)==1
        bound=(512-sum(abs(tr) for tr in traces if tr!=512))//len(traces)
        assert bound>=0
        out.append(dict(pattern=p,orbit_size=len(orb),stabilizer_traces=traces,lower=bound))
    gain=sum(x['lower'] for x in out)
    print('new joint gain',gain,'on',len(out),'H8 orbits',flush=True)
    Path('all98/partial_joint.json').write_text(json.dumps(dict(proof=proof,ranks=res,orbits=out,gain=gain,combined=416760+gain),indent=2,default=int)+'\n')
if __name__=='__main__':main()
