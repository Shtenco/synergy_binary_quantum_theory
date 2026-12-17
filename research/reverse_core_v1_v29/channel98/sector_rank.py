"""Split the finite zero-channel rank certificate into H8 characters."""
from quotient import *
from checkchannel import rank_lower
def char_basis(labels,signed):
    offsets={};n=0
    for a,b in labels:offsets[a,b]=n;n+=min(a,b)+1
    gens=[next((g,sg) for g,sg,tr in H if tuple(g[v] for v in AX)==perm) for perm in [(2,1,4,8),(1,2,8,4),(4,8,1,2)]]
    out=co.defaultdict(list)
    for a,b in labels:
        if a>b:continue
        for j in range(min(a,b)+1):
            x=state(a,b);p=[]
            for g,sg in gens[:2]:
                p.append(local_phase(g,x,j)*(sg if signed else 1))
            if a==b:
                signs=[1]
            else:signs=[1,-1]
            for sign in signs:
                v=np.zeros(n,object);v[offsets[a,b]+j]=1
                if a!=b:v[offsets[b,a]+j]=sign
                g,sg=gens[2]
                assert local_phase(g,x,j)==1
                out[tuple(p+[sign*(sg if signed else 1)])].append((a,b,j,v))
    assert sum(map(len,out.values()))==n
    return out
def ext_mult(ch):
    # Every one-dimensional character of H has equal signs on the two
    # internal transpositions. Compute for all eight elements using group BFS.
    a,b,c=ch;assert a==b
    h={tuple(V):1}
    gens=[next(g for g,sg,tr in H if tuple(g[v] for v in AX)==p) for p in [(2,1,4,8),(1,2,8,4),(4,8,1,2)]]
    while len(h)<8:
        for g,s in list(h.items()):
            for p,q in zip(gens,ch):
                z=tuple(p[g[v]] for v in V)
                assert h.setdefault(z,s*q)==s*q
    num=sum(h[g]*tr for g,sg,tr in H)
    assert num%8==0
    return num//8
def analyze(X,R,src0):
    inp=char_basis(src0,False);out=char_basis(dst,True)
    transport=0;certs=[]
    for ch,rr in out.items():
        U=np.array([v for a,b,j,v in rr],object)
        for c,cc in inp.items():
            if c==ch:continue
            V0=np.array([v for a,b,j,v in cc],object).T
            assert np.all(abs(U@X@V0)<=abs(U)@R@abs(V0)),(ch,c)
    for ch,rows0 in sorted(out.items()):
        cols=inp.get(ch,[])
        desired=sum((a,b)==(1,2) for a,b,j,v in rows0)
        if not desired:continue
        U=np.array([v for a,b,j,v in rows0],object)
        V0=np.array([v for a,b,j,v in cols],object).T
        if not cols:continue
        n,b,e,ix=rank_lower(U@X@V0,abs(U)@R@abs(V0))
        oldcount=len(rows0)-desired
        gain=max(0,n-oldcount)*ext_mult(ch)
        transport+=gain
        certs.append(dict(character=list(ch),rows=len(rows0),cols=len(cols),rank_lower=n,auxiliary=oldcount,external=ext_mult(ch),gain=gain,gram_lower=str(b),defect=str(e),minor_rows=ix))
        print('character',ch,'rank',n,'of',len(rows0),'desired',desired,'ext',ext_mult(ch),'gain',gain)
    print('strict total from characters',transport)
    return transport,certs
if __name__=='__main__':
    p=Path('follow/submatrix.json')
    if '--full' in sys.argv:p=Path('follow/matrix.json')
    z=json.loads(p.read_bytes());X=np.array(z['center'],object);R=np.array(z['radius'],object)
    src0=[tuple(a) for a in z.get('sources',src)]
    gain,certs=analyze(X,R,src0)
    Path('follow/sector_rank'+('_full' if '--full' in sys.argv else '')+'.json').write_text(json.dumps({'gain':gain,'certificates':certs},separators=(',',':'))+'\n')
