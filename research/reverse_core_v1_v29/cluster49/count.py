"""Signed invariant count for the 49/81/88 cluster, after eliminating 98/104/117."""
from verify49 import *
def main():
    st=[]
    for t in T:
        G=[(tuple(g),sg) for g,sg in groups if g[0]==0 and all(t[k]==t[f.edge(g[v],g[w])] for k,(v,w) in enumerate(f.ED))]
        st.append(G)
        assert character(t,True)['dim']==8192
    assert st[0]==st[1]==st[2] and len(st[0])==2
    H=st[0]
    for g,sg in H:
        assert all(all(s[k]==s[f.edge(g[v],g[w])] for k,(v,w) in enumerate(f.ED)) for s in S0)
    for s in S0+T:
        assert all(s[k]==1 for k,(v,w) in enumerate(f.ED) if v not in U or w not in U)
    traces=[]
    for g,sg in H:
        tr=1
        for cyc0 in cycles(g):
            v=cyc0[0]
            if v in U:continue
            pp=[]
            for w in N[v]:
                y=w
                for _ in cyc0:y=g[y]
                pp.append(N[v].index(y))
            tr*=local_char((1,1,1,1),tuple(pp))
        traces.append(tr)
    print('exterior traces',traces,flush=True)
    assert traces==[512,0] or traces==[0,512]
    # All target stabilizers coincide. Their 192 images under the
    # root/axis group are in a bijection, and each cluster target has one
    # unique geometrical cluster. Invariant dimension for a pattern orbit
    # is d*512/|stabilizer| because the other exterior trace is zero.
    # With rank lower r, eliminate the single 88 row, giving d>=r-1.
    suffix=sys.argv[3] if len(sys.argv)>3 else ''
    ranks=json.loads(Path('cluster49/ranks'+suffix+'.json').read_bytes())
    lookup={tuple(p):i for i,p in enumerate(patterns)}
    todo=set(lookup);res=[]
    while todo:
        p=min(todo);orb={tuple(p[remote.index(g[v])] for v in remote) for g,sg in H}
        assert orb<=todo;todo-=orb
        ids=[lookup[x] for x in orb];rank=min(ranks[i]['rank'] for i in ids)
        d=max(0,rank-1)
        dim=d*256*len(orb)
        res.append(dict(pattern=p,size=len(orb),rank=rank,gain=dim))
    gain=sum(x['gain'] for x in res)
    print('joint new rank lower',gain,'overall',433128+gain,flush=True)
    Path('cluster49/count'+suffix+'.json').write_text(json.dumps(dict(orbits=res,gain=gain,combined=433128+gain,full=gain==16384),default=int,indent=2)+'\n')
if __name__=='__main__':main()
