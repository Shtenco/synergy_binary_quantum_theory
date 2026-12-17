"""Isolate a pair of opposite axis planes at a single root."""
from trial import *
A=f.QS[1,2];B=f.QS[4,8]
U=(0,1,2,3,4,8,12)
def state(i,j):
    return tuple(i if k in A else j if k in B else 1 for k in range(32))
src=[(2,3),(3,2),(3,3),(4,2),(2,4)]
dst=[(1,2),(2,1),(1,3),(3,1),(2,2)]
def audit98():
    relevant=old|{7,21,47,96,97,98}
    for a in src:
        x=state(*a)
        h=set(hits(x))
        print(a,sorted(j for j,v,t in h))
        assert all(v==0 and t in {state(*b) for b in dst} for j,v,t in h if j in relevant)
        assert all(j in (98,104,117) for j,v,t in h if j in relevant)
        for b in dst:
            t=state(*b)
            E=[q for q in f.QS if I.N.valid(x,t,q)]
            K=list(pair(x,t))
            if E or K:print(' ',b,E or K)
    for a in (src,dst):
        dims=[f.dim(state(*b))//512 for b in a]
        print(dims,sum(dims))
if __name__=='__main__':audit98()
