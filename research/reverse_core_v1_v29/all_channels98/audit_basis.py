"""Audit the exact channel convention, including both magnetic orderings."""
from batch import *
from recouple import overlap
seen=set(); phases={}; transitions=[]
for a,b in cases:
    for x,y in ((a,b),(b,a)):
        s,t=state(*x),state(*y);[(p,q)]=list(pair(s,t))
        for state0 in (s,t,N0.midpoint(s,t,p,q),N0.midpoint(s,t,q,p)):
            for v in remote:
                sp=P.local(state0,v);inside=tuple(i for i,w in enumerate(N[v]) if f.edge(v,w) in A+B)
                key=(v,sp,inside)
                if key in seen:continue
                seen.add(key);O,ph=rotation(*key)
                assert ph==1
                rest=tuple(i for i in range(4) if i not in inside)
                cols=[vector(v,sp,(inside,rest),k) for k in (0,2)]
                for col in cols:
                    rev={tuple(-a for a in m):z for m,z in col.items()}
                    sg=(-1)**(sum(sp)//2+sum(sp[i] for i,w in enumerate(N[v]) if w<v))
                    assert rev.keys()==col.keys()
                    assert all(S.simplify(rev[m]-sg*z)==0 for m,z in col.items())
                phases[v,sp]=sg
        for u in (N0.midpoint(s,t,p,q),N0.midpoint(s,t,q,p)):
            assert math.prod(phases[v,P.local(s,v)]*phases[v,P.local(u,v)]*phases[v,P.local(u,v)]*phases[v,P.local(t,v)] for v in remote)==1
print('verified exact conventions for',len(seen),'local bases',flush=True)
# Reversing magnetic indices contributes the phase of the singlet and
# the incoming orientation. The product between external endpoints
# of every two-square transition is +1.
# This checks the initial batches computed before switching magnetic order.
