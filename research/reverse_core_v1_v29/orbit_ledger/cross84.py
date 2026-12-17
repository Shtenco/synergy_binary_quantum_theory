from check import *
import multiprocessing as mp
G=f
S=(1,)*32
T=tuple(x+int(i in G.QS[(1,2)])+int(i in G.QS[(1,4)]) for i,x in enumerate(S))
transforms={}
for t,p in it.product(V,it.permutations(AX)):
 g=tuple(t^sum(p[i] for i,a in enumerate(AX) if v&a) for v in V)
 idx=tuple(G.edge(g[v],g[w]) for v,w in G.ED);inv=tuple(idx.index(i) for i in range(32))
 transforms.setdefault((g[0],tuple(T[i] for i in inv)),inv)
E={s:q for q in G.QS for s in G.outputs(T,[G.EOP[q]])};assert len(E)==96 and len(transforms)==192
count=co.Counter(tuple(s[i] for i in inv) for inv in transforms.values() for s in E)
priv=[s for s in sorted(E) if count[s]==1];assert len(priv)==43 and all(max(s)==3 for s in priv)

targets=co.defaultdict(list)
for s in priv:
    for q in f.QS:
        for u in set(f.outputs(s,[f.EOP[q]]))&front-{T}:
            targets[u].append((s,q))
assert len(targets)==92 and sum(map(len,targets.values()))==146
def calc(k):
    import certify_unique as C
    M=C.block(*k)
    return [list(M.shape),[[i,str(x.l),str(x.h)] for i,x in enumerate(M.flat) if x.l or x.h]]
keys=sorted({(s,T,E[s]) for s in priv}|{(s,u,q) for u in targets for s,q in targets[u]})
if __name__=='__main__' and '--compute' in sys.argv:
    with mp.get_context('fork').Pool(6) as pool:
        blocks=list(pool.imap(calc,keys))
    Path('cross.gz.b64').write_bytes(base64.encodebytes(gzip.compress(json.dumps(blocks,separators=(',',':')).encode(),mtime=0)))
if __name__=='__main__' and '--compute' not in sys.argv:
    blocks=json.loads(gzip.decompress(base64.b64decode((here/'cross.gz.b64').read_bytes())))
    assert len(blocks)==len(keys)==189
    B=dict(zip(keys,blocks))
    out=[]
    for u,pairs in sorted(targets.items()):
        union=sorted({x for s,q in pairs for a,b in (q,E[s]) for x in (0,a,b,a^b)})
        A=H=0
        for s,q in pairs:
            def get(t,r):
                return [lift(M,s,t,r,union) for M in decode(*B[s,t,r])]
            X,R=get(T,E[s])
            Y,L=get(u,q)
            A+=X@Y.T
            H+=abs(X)@L.T+R@abs(Y).T+R@L.T
        W=abs(A)-H
        i=int(W.argmax())
        out.append([f.key(u),reps.index(min(images(u))),len(pairs),union,list(A.shape),int((W>0).sum()),i,str(A.flat[i]),str(H.flat[i])])
    assert sum(bool(r[5]) for r in out)==84 and sum(r[5] for r in out)==12080
    assert len({r[1] for r in out if r[5]})==25
    print(json.dumps(out,separators=(',',':')))
    print(len(out),sum(r[5]>0 for r in out),sum(r[5] for r in out),max(abs(int(r[-2]))-int(r[-1]) for r in out)/2**224,file=sys.stderr)
