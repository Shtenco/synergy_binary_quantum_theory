from batch49 import *
from verify import unpack,rank_lower
from fractions import Fraction
def E(s,t,q):
    ns=N0.nodes(q)
    def O(x):
        rot=[]
        for v in ns[1:]:
            sp=P.local(x,v)
            orig=[vector(v,sp,((0,1),(2,3)),k) for k,l in C.labs(sp,0)]
            change=S.Matrix([[overlap(a,b) for b in channels(v,sp)] for a in orig])
            assert (change.T*change).applyfunc(S.simplify)==S.eye(len(orig))
            rot.append(I.fromI(C.ball(change)))
        return I.eye(N0.gd(x,0)).kron(I.kron(rot))
    M=O(t).T@I.fromI(C.block(s,t,q))@O(s)
    dims=tuple(N0.gd(s,v) for v in ns[1:])
    assert dims==tuple(N0.gd(t,v) for v in ns[1:])
    d=math.prod(dims);dt,ds=N0.gd(t,0),N0.gd(s,0)
    M=M.reshape(dt,d,ds,d)
    for i,j in it.permutations(range(d),2):assert np.all(abs(M.c[:,i,:,j])<=M.r[:,i,:,j])
    idx=np.zeros(32,dtype=int)
    for v,k in zip(ns[1:],dims):
        idx=idx*k+(patterns[:,remote.index(v)] if k==2 else 0)
    mat=B0(np.stack([M.c[:,i,:,i] for i in idx]),np.stack([M.r[:,i,:,i] for i in idx]))
    return tuple(col.reshape(mat.c.shape)*(9<<62) for col in np.array(pack(mat),object).T)
def eblocks():
    data={}
    for b in (1,2):
        s,t=S0[0],T[b];[q]=[q for q in f.QS if N0.valid(s,t,q)]
        data[0,b]=E(s,t,q)
    return data
def build(nsrc=3):
    data=eblocks()
    for n,(a,b) in enumerate(cases):
        if a>=nsrc:continue
        F,L=unpack(f'cluster49/raw{n}f.json');B,R=unpack(f'cluster49/raw{n}b.json')
        assert F.shape==B.transpose(0,2,1).shape==(32,N0.gd(T[b],0),N0.gd(S0[a],0))
        [(p,q)]=list(pair(S0[a],T[b]));k=8 if p==q else 16
        data[a,b]=((F-B.transpose(0,2,1))*(k<<62),(L+R.transpose(0,2,1))*(k<<62))
    for a,s in enumerate(S0[:nsrc]):
        for b,t in enumerate(T):
            H=[op for op in ops if all(t[k]-s[k] in dict(op).get(k,(0,)) for k in range(32))]
            assert len(H)==int((a,b) in data),(a,b,H)
    def matrix(k,h):
        return np.block([[data[a,b][k][h] if (a,b) in data else np.zeros((N0.gd(T[b],0),N0.gd(S0[a],0)),object) for a in range(nsrc)] for b in range(3)])
    return [(matrix(0,h),matrix(1,h)) for h in range(32)]
def main():
    audit()
    nsrc=int(sys.argv[3]) if len(sys.argv)>3 else 3
    assert nsrc in (1,2,3)
    mats=build(nsrc);out=[]
    for h,(X,R) in enumerate(mats):
        n,b,e,ix=rank_lower(X,R);out.append(dict(channel=h,rank=n,gram=str(b),defect=str(e),rows=ix))
    Path('cluster49/ranks'+('' if nsrc==3 else str(nsrc))+'.json').write_text(json.dumps(out,indent=2)+'\n')
    print('full channels',sum(x['rank']==3 for x in out),flush=True)
if __name__=='__main__':main()
