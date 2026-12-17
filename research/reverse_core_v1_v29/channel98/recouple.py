"""Exact two-channel local basis transformation with original CG conventions."""
from core98 import *
import sympy as S
C=I.C
def vector(v,s,pairs,k):
    (a,b),(c,d)=pairs
    out={}
    for m in it.product(*(C.ms(j) for j in s)):
        h=m[a]+m[b];l=m[c]+m[d]
        z=C.cg(s[a],s[b],k,m[a],m[b],h)*C.cg(s[c],s[d],k,m[c],m[d],l)*C.cg(k,k,0,h,l,0)
        if z==0:continue
        y=list(m)
        for i,u in enumerate(N[v]):
            if u<v:
                z*=(-1)**((s[i]+m[i])//2)
                y[i]=-m[i]
        out[tuple(y)]=z
    return out
def overlap(x,y):return S.simplify(sum(x[k]*y[k] for k in x.keys()&y.keys()))
def rotation(v,s,facelegs):
    other=tuple(i for i in range(4) if i not in facelegs)
    oldbasis=[vector(v,s,((0,1),(2,3)),k) for k,l in C.labs(s,0)]
    newbasis=[vector(v,s,(facelegs,other),k) for k in (0,2)]
    assert len(oldbasis)==2
    O=S.Matrix([[overlap(x,y) for y in newbasis] for x in oldbasis])
    assert (O.T*O).applyfunc(S.simplify)==S.eye(2)
    assert (O*O.T).applyfunc(S.simplify)==S.eye(2)
    vac=tuple(j if i in facelegs else 0 for i,j in enumerate(s))
    vv=vector(v,vac,((0,1),(2,3)),C.labs(vac,0)[0][0])
    ss=tuple(j if i in other else 0 for i,j in enumerate(s))
    ws=vector(v,ss,((0,1),(2,3)),C.labs(ss,0)[0][0])
    prod={tuple(u[i]+w[i] for i in range(4)):a*b for u,a in vv.items() for w,b in ws.items()}
    assert abs(overlap(prod,newbasis[0]))==1
    return O,overlap(prod,newbasis[0])
if __name__=='__main__':
    seen={}
    for a,b in src+dst:
        t=state(a,b)
        for v in U[1:]:
            leg=[f.edge(v,w) for w in N[v]]
            pair0=tuple(i for i,k in enumerate(leg) if k in A+B)
            s=tuple(t[k] for k in leg)
            key=(v,s,pair0)
            if key in seen:continue
            O,phase=rotation(*key)
            seen[key]=[[[str(z) for z in row] for row in O.tolist()],str(phase)]
    print('exact recouplings',len(seen),'phases',sorted({x[1] for x in seen.values()}))
    Path('follow/recouplings.json').write_text(json.dumps([[v,s,pair0,*z] for (v,s,pair0),z in sorted(seen.items())],separators=(',',':'))+'\n')
