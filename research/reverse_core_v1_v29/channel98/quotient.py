from dim import *
# plane-pair stabilizer H of order eight, signs on exterior singlet factors
H=[]
for g,sg in groups:
    if g[0]!=0:continue
    if {frozenset(g[v] for v in face) for face in faces}!={frozenset(face) for face in faces}:continue
    tr=1
    for c in cycles(g):
        v=c[0]
        if v in U:continue
        perm=[]
        for w in N[v]:
            y=w
            for _ in c:y=g[y]
            perm.append(N[v].index(y))
        tr*=local_char((1,1,1,1),tuple(perm))
    H.append((g,sg,tr))
assert len(H)==8
upper=sum(abs(tr) for g,sg,tr in H)//8
assert sum(abs(tr) for g,sg,tr in H)%8==0
print('exterior traces',[(sg,tr) for g,sg,tr in H], 'one-dimensional quotient upper',upper)
print('if full matrix rank >=10, invariant residual rank >=',272-upper)
def local_phase(g,t,j):
    # Root permutation within each original pair. Pure exchange of the
    # two coupled pairs contributes (-1)^(2j)=+1.
    q=1
    for face in ((1,2),(4,8)):
        if g[face[0]]>g[face[1]]:
            q*=(-1)**(t[f.edge(0,face[0])]-j)
    for v in U[1:]:
        n=N[v];leg=[f.edge(v,w) for w in n]
        inside=[i for i,k in enumerate(leg) if k in A+B]
        rest=[i for i in range(4) if i not in inside]
        if g[n[inside[0]]]>g[n[inside[1]]]:q*=(-1)**t[leg[inside[0]]]
        if g[n[rest[0]]]>g[n[rest[1]]]:q*=-1
    return q
chi=[]
for j in (0,1):
    char=[]
    for g,sg,tr in H:
        a=0
        for t0 in [state(1,2),state(2,1)]:
            if all(t0[k]==t0[f.edge(g[v],g[w])] for k,(v,w) in enumerate(f.ED)):
                a+=local_phase(g,t0,j)
        char.append(a)
    chi.append(char)
print('local characters by k',chi)
for i,char in enumerate(chi):
    dim=sum(sg*tr*c for (g,sg,tr),c in zip(H,char))//8
    norm=sum(c*c for c in char)//8
    print('k',i,'character norm',norm,'invariant dimension',dim)
    assert dim>=0
multiplicities=[]
for j in (0,1):
    for sign in (1,-1):
        char=[]
        for g,sg,tr in H:
            swapped={g[1],g[2]}=={4,8}
            a=local_phase(g,state(1,2),j)
            assert a==local_phase(g,state(2,1),j)
            char.append(a*(sign if swapped else 1))
        dim=sum(sg*tr*c for (g,sg,tr),c in zip(H,char))
        assert dim%8==0
        multiplicities.append(dim//8)
assert sum(multiplicities)==272
print('four multiplicities',multiplicities)
print('rank 9 implies',272-sum(sorted(multiplicities,reverse=True)[:2]))
print('rank 10 implies',272-max(multiplicities))
