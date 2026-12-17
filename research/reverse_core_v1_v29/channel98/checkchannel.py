from channel import *
D=1<<112
def pack_c(n,tag):
    shape,entries=json.loads(((Path("follow")/f"channel{n}{tag}.json") if (Path("follow")/f"channel{n}{tag}.json").exists() else Path(__file__).with_name(f"channel{n}{tag}.json")).read_bytes())
    assert len(entries)==math.prod(shape)
    A=np.array(entries,object)
    assert all(type(x)==type(y)==int and y>=0 for x,y in A)
    return [col.reshape(shape) for col in A.T]
def square_swap(a,b):
    g=tuple(sum((4,8,1,2)[i] for i,v0 in enumerate(AX) if v&v0) for v in V)
    for p0 in (a,b):
        x=reduced(p0);y=reduced(p0[::-1])
        assert all(x[k]==y[f.edge(g[v],g[w])] for k,(v,w) in enumerate(f.ED))
    assert all(g[v]<g[w] for v,w in f.ED)
def build():
    data={}
    for n,(a,b) in enumerate(cases):
        F,L=pack_c(n,'f');B,R=pack_c(n,'b')
        assert F.shape==B.T.shape==(min(b)+1,min(a)+1)
        x,t=reduced(a),reduced(b)
        [(p,q)]=list(pair(x,t))
        k=8 if p==q else 16
        data[a,b]=((F-B.T)*(k<<62),(L+R.T)*(k<<62))
    for a,b in [((2,3),(1,3)),((2,3),(2,2))]:
        x,t=reduced(a),reduced(b)
        [q]=[q for q in f.QS if I.N.valid(x,t,q)]
        A=I.C.block(x,t,q)
        X,R=decode(list(A.shape),[[j,v.l,v.h] for j,v in enumerate(A.flat)])
        assert X.shape==(min(b)+1,min(a)+1)
        data[a,b]=9*X,9*R
    for (a,b),(C,R) in list(data.items()):
        square_swap(a,b)
        data[a[::-1],b[::-1]]=C,R
    for a in src:
        for b in dst:
            x,t=state(*a),state(*b)
            H=[op for op in ops if all(t[k]-x[k] in dict(op).get(k,(0,)) for k in range(32))]
            assert len(H)==int((a,b) in data),(a,b,H)
    def matrix(k):
        return np.block([[data.get((a,b),[np.zeros((min(b)+1,min(a)+1),object)]*2)[k] for a in src] for b in dst])
    return matrix(0),matrix(1)
def rank_lower(X,R):
    from scipy.linalg import qr
    center=X.astype(float)/(9*D)
    sv=np.linalg.svd(center,compute_uv=False)
    print('singular values',sv)
    proposed=sum(sv>1e-7)
    _,_,pivot=qr(center.T,mode='economic',pivoting=True)
    for n in range(proposed,0,-1):
        ix=pivot[:n]
        try:
            n0,b,e=certify([(X[ix,:],R[ix,:],81)])
        except (AssertionError,np.linalg.LinAlgError):continue
        assert n0==n
        print('rank >=',n,'Gram lower',float(b),'defect',float(e),'rows',ix.tolist())
        return n,b,e,ix.tolist()
    return 0,None,None,[]
if __name__=='__main__':
    X,R=build()
    n,b,e,ix=rank_lower(X,R)
    assert n>=0
    print('invariant residual lower',max(0,272-84*min(4,11-n)))
    Path('follow/matrix.json').write_text(json.dumps({'denominator':str(9*D),'center':X.tolist(),'radius':R.tolist(),'rank_lower':n,'gram_lower':str(b),'defect':str(e),'rows':ix},separators=(',',':'))+'\n')
