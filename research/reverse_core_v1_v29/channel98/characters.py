from dim import *
# For each of the 64 spectator-pair spin patterns, stabilizer action
# permutes channels, so partition into its orbits and count invariant dims.
vs=tuple(v for v in U if v)
st=[(g,sg) for g,sg in groups if g[0]==0 and all(t[k]==t[f.edge(g[v],g[w])] for k,(v,w) in enumerate(f.ED))]
def pull(k,g):return tuple(k[vs.index(g[v])] for v in vs)
def trace_pattern(k,g):
    assert pull(k,g)==k
    result=1
    for cyc0 in cycles(g):
        v=cyc0[0];pp=[]
        for w in N[v]:
            y=w
            for _ in cyc0:y=g[y]
            pp.append(N[v].index(y))
        if v==0:
            result*=sum((-1)**((1-j)*int(pp[0]!=0)+(2-j)*int(pp[2]!=2)) for j in (0,1))
        elif v in U:
            j=k[vs.index(v)]
            leg=[f.edge(v,w) for w in N[v]]
            inside=[i for i,e0 in enumerate(leg) if e0 in A+B]
            rest=[i for i in range(4) if i not in inside]
            assert {pp[i] for i in inside}==set(inside)
            result*=(-1)**((t[leg[inside[0]]]-j)*int(pp[inside[0]]!=inside[0])+(1-j)*int(pp[rest[0]]!=rest[0]))
        else:result*=local_char(tuple(t[f.edge(v,w)] for w in N[v]),tuple(pp))
    return result
todo=set(it.product(range(2),repeat=6));out=[]
while todo:
    k=min(todo);orb={pull(k,g) for g,sg in st};todo-=orb
    num=sum(sg*trace_pattern(l,g) for l in orb for g,sg in st if pull(l,g)==l)
    assert num%4==0
    out.append([list(k),len(orb),num//4])
assert len(out)==36 and sum(x[1] for x in out)==64 and sum(x[2] for x in out)==16640
print(len(out),'channel orbits; dimension',sum(x[2] for x in out),'; first',out[0])
Path('follow/channel_dimensions.json').write_text(json.dumps(out)+'\n')
