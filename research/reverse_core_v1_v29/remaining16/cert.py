"""Repeat-square KKV certificates and protected forward solve."""
from dag import *
from certificate import pack
from fractions import Fraction as F
D=1<<50
direct=[7,45,47,95,96,107]
here2=Path(__file__).parent
def export(keys):
    out={}
    for i in keys:
        for k in ('f','b'):
            tag=str(i)+k
            with np.load('D'+tag+'.npz') as f0:
                X=I.B(f0['c'],f0['r'])
                out[tag]=[list(X.c.shape),pack(X)]
    return out
def gram_k(packet,i):
    def read(k):
        shape,entries=packet[str(i)+k]
        assert len(entries)==math.prod(shape) and all(type(x)==type(y)==int and y>=0 for x,y in entries)
        return [a.reshape(shape) for a in np.array(entries,object).T]
    A,a=read('f');B,b=read('b')
    assert A.shape==B.T.shape
    # raw loops over both orders even when the two squares coincide.
    # Gram in units 2^-224 with a denominator 9^2 in the weight.
    x=f.parse(db[i]);t=reps[i]
    [(p,q)]=list(pair(x,t))
    assert p==q and all(x[k]-t[k]==2*(k in f.QS[p]) for k in range(32))
    assert A.shape==tuple(math.prod(I.N.gd(y,v) for v in I.N.nodes(p)) for y in (t,x))
    X=(A-B.T)*(8<<62);R=(a+b.T)*(8<<62)
    n,beta,err=certify([(X,R,81*max(x)**13*max(t)**4)])
    assert beta>0
    return beta,err
def transfer(i,j,perm):
    x,y=f.parse(db[i]),f.parse(db[j])
    a=next(pair(x,reps[i]))[0];b=next(pair(y,reps[j]))[0]
    g=tuple(sum(perm[k] for k,v0 in enumerate(AX) if v&v0) for v in V)
    assert {g[v] for v in a}==set(b)
    for u,w in [(x,y),(reps[i],reps[j])]:
        for v in I.N.nodes(a):
            for l in AX:assert u[f.edge(v,v^l)]==w[f.edge(g[v],g[v^l])]
    assert all(y[k]-reps[j][k]==2*(k in f.QS[b]) for k in range(32))
    assert max(x)==max(y) and max(reps[i])==max(reps[j])
def audit(packet,keys):
    bounds={}
    for i in keys:
        beta,err=gram_k(packet,i)
        print(i,'Gram >',int(beta*10**24),'e-24, defect <=',(math.ceil(err*10**12)),'e-12')
        bounds[i]=beta
    if {96,107}<=set(keys):
        transfer(96,97,(1,2,8,4));transfer(107,110,AX)
        bounds[97]=bounds[96];bounds[110]=bounds[107]
    goals=set(bounds)-old
    seq,cycles=reach(bounds)
    assert not cycles and 21 not in seq and set(bounds)<=set(seq)
    previous=set()
    M=60*10**9*19**8
    cost={}
    for i in seq:
        if i==104:
            from certificate import euclidean
            words=[f.key(z)]
            Z,L=euclidean(z,reps[104],(1,2),(0,1,2,3))
            b=certify([(Z,L,max(z)**13*max(reps[104])**4)])[1]
        elif i in bounds:words=[db[i]];b=bounds[i]
        else:
            st=plan['stages'][order[i]-1]
            words=[w for w,_ in st['sources']]
            b=gram(st)[1]
        remaining=set(seq)-previous-{i}
        for word in words:
            x=f.parse(word)
            assert 1<max(x)<=5
            h=set(hits(x))
            assert {(j,v,t) for j,v,t in h if j in (old|goals)-remaining}=={(i,0,reps[i])},(i,word,sorted(j for j,v,t in h))
        beta=math.isqrt(b.denominator//b.numerator)+1
        cost[i]=beta*(int(i in goals)+M*sum(cost.values()))
        previous.add(i)
    from leak import uncontrolled
    assert goals.isdisjoint(uncontrolled)
    adjusted=sum(cost.values())*(1+M*10**138)
    print("after 21 norm < 10^",len(str(adjusted)))
    gain=sum(character(reps[i],True)['dim'] for i in goals)
    print('order',seq,'norm < 10^',len(str(sum(cost.values()))))
    print('new',sorted(goals),'gain',gain,'with inherited certificates',400040+gain)
if __name__=='__main__':
    if '--export' in sys.argv:
        keys=[i for i in direct if Path('D%db.npz'%i).exists() and Path('D%df.npz'%i).exists()]
        data=export(keys)
        audit(data,keys)
        Path('repeat.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
    else:audit(json.loads((here2/'repeat.json').read_bytes()),direct)
