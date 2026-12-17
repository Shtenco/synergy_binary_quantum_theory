"""Certify the assembled 64 conserved spectator channels, no missing blocks
replaced by zero unless source/target support gives an exact zero."""
from batch import *
from checkchannel import square_swap,rank_lower
from fractions import Fraction
D=1<<112
def unpack(path):
    shape,entries=json.loads(Path(path).read_bytes())
    assert len(entries)==math.prod(shape)
    assert all(type(x)==type(y)==int and y>=0 for x,y in entries)
    return tuple(col.reshape(shape) for col in np.array(entries,object).T)
def E(a,b):
    s,t=state(*a),state(*b)
    [q]=[q for q in f.QS if N0.valid(s,t,q)]
    ns=N0.nodes(q)
    def O(x):
        rot=[]
        for v in ns[1:]:
            inside=tuple(i for i,w in enumerate(N[v]) if f.edge(v,w) in A+B)
            m,_=rotation(v,P.local(x,v),inside)
            rot.append(I.fromI(C.ball(m)))
        return I.eye(min(a if x==s else b)+1).kron(I.kron(rot))
    M=O(t).T@I.fromI(C.block(s,t,q))@O(s)
    dt,ds=min(b)+1,min(a)+1
    M=M.reshape(dt,8,ds,8)
    for i,j in it.permutations(range(8),2):assert np.all(abs(M.c[:,i,:,j])<=M.r[:,i,:,j])
    idx=patterns[:,[remote.index(v) for v in ns[1:]]]@np.array([4,2,1])
    mat=B0(np.stack([M.c[:,i,:,i] for i in idx]),np.stack([M.r[:,i,:,i] for i in idx]))
    return tuple(col.reshape(mat.c.shape)* (9<<62) for col in np.array(pack(mat),object).T)
def build():
    data={}
    for n,(a,b) in enumerate(cases):
        F,L=unpack(f'all98/raw{n}f.json');B,R=unpack(f'all98/raw{n}b.json')
        assert F.shape==B.transpose(0,2,1).shape==(64,min(b)+1,min(a)+1)
        [(p,q)]=list(pair(state(*a),state(*b)))
        k=8 if p==q else 16
        data[a,b]=((F-B.transpose(0,2,1))*(k<<62),(L+R.transpose(0,2,1))*(k<<62))
    for a,b in [((2,3),(1,3)),((2,3),(2,2))]:data[a,b]=E(a,b)
    swap=patterns[:,[3,4,5,0,1,2]]@np.array([32,16,8,4,2,1])
    for (a,b),(X,R) in list(data.items()):
        square_swap(a,b)
        key=a[::-1],b[::-1]
        if key in data:
            Y,S=data[key];assert np.all(abs(Y-X[swap])<=S+R[swap])
        else:data[key]=X[swap],R[swap]
    for a in src:
        for b in dst:
            x,t=state(*a),state(*b)
            H=[op for op in ops if all(t[k]-x[k] in dict(op).get(k,(0,)) for k in range(32))]
            assert len(H)==int((a,b) in data),(a,b,H)
    def matrix(k,h):
        return np.block([[data[a,b][k][h] if (a,b) in data else np.zeros((min(b)+1,min(a)+1),object) for a in src] for b in dst])
    return [(matrix(0,h),matrix(1,h)) for h in range(64)]
def main():
    mats=build()
    first=json.loads(Path('follow/matrix.json').read_bytes())
    X,R=mats[0];assert np.all(abs(X-np.array(first['center'],object))<=R+np.array(first['radius'],object))
    results=[]
    for h,(X,R) in enumerate(mats):
        print('channel',h,flush=True)
        n,b,e,ix=rank_lower(X,R);results.append(dict(channel=h,rank=n,gram=str(b),defect=str(e),rows=ix))
    dims=json.loads(Path('follow/channel_dimensions.json').read_bytes())
    good={x['channel'] for x in results if x['rank']==11}
    selected=[]
    for p,size,dim in dims:
        orbit={tuple(p[i] for i in perm) for perm in ((0,1,2,3,4,5),(1,0,2,3,4,5),(0,1,2,4,3,5),(1,0,2,4,3,5))}
        assert len(orbit)==size
        enlarged=orbit|{x[3:]+x[:3] for x in orbit}
        ids={int(''.join(map(str,x)),2) for x in enlarged}
        if ids<=good:selected.append([p,size,dim])
    total=sum(x[2] for x in selected)
    j=dict(results=results,selected=selected,covered=total,rank_lower=416488+total,full_channels=len(good))
    Path('all98/ranks.json').write_text(json.dumps(j,indent=2)+'\n')
    print('SUMMARY',len(good),len(selected),total,416488+total,flush=True)
if __name__=='__main__':main()
