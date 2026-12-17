from core98 import *
t=state(1,2)
assert t==reps[98]
faces={(1,2),(4,8)}
def remote_trace(v,p):
    # fixed vertex under cycle power, two equal-spin face legs in a singlet,
    # two spin-half spectators in a singlet. Local axis order used by C.basis.
    leg=[f.edge(v,w) for w in N[v]];loc=[t[k] for k in leg]
    inside=[i for i,k in enumerate(leg) if k in A+B]
    rest=[i for i in range(4) if i not in inside]
    assert len(inside)==len(rest)==2 and all(loc[i]==loc[inside[0]] for i in inside) and all(loc[i]==1 for i in rest)
    assert {p[i] for i in inside}==set(inside) and {p[i] for i in rest}==set(rest)
    return (-1)**(loc[inside[0]]*int(p[inside[0]]!=inside[0])+int(p[rest[0]]!=rest[0]))
def trace_zero(g):
    result=1
    assert g[0]==0
    for cyc0 in cycles(g):
        v=cyc0[0];pp=[]
        for w in N[v]:
            y=w
            for _ in cyc0:y=g[y]
            pp.append(N[v].index(y))
        if v==0:
            assert set(pp[:2])=={0,1} and set(pp[2:])=={2,3}
            result*=sum((-1)**((1-k)*int(pp[0]!=0)+(2-k)*int(pp[2]!=2)) for k in (0,1))
        elif v in U:result*=remote_trace(v,pp)
        else:result*=local_char(tuple(t[f.edge(v,w)] for w in N[v]),tuple(pp))
    assert not any(g[v]>g[w] for v,w in f.ED)
    return result
terms=[]
for g,sg in groups:
    if g[0]==0 and all(t[k]==t[f.edge(g[v],g[w])] for k,(v,w) in enumerate(f.ED)):
        value=trace_zero(g)
        terms.append((sg,value))
print('stabilizer signed traces',terms)
assert len(terms)==4
d=sum(sg*v for sg,v in terms)//len(terms)
assert sum(sg*v for sg,v in terms)%len(terms)==0
print('zero-channel invariant dimension',d)
