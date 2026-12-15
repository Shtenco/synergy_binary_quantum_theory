#!/usr/bin/env python3
"""Exact algebraic replay of E blocks on source 31. The original block
formula is retained, changing only the arithmetic backend from intervals to
symbolic algebraic numbers. Fail closed unless volume spectrum is complete.
"""
import joint82 as J
from joint82 import P,C,ep,G,np,json,HERE,OMEGA,F
import sympy as S
from functools import lru_cache
import argparse,time
class Exact:
    def __init__(self,x=0):
        self.x=x.x if isinstance(x,Exact) else S.Rational(x.numerator,x.denominator) if isinstance(x,F) else S.sympify(x)
    def __add__(a,b):return Exact(a.x+Exact(b).x)
    __radd__=__add__
    def __neg__(a):return Exact(-a.x)
    def __sub__(a,b):return a+-Exact(b)
    def __rsub__(a,b):return Exact(b)+-a
    def __mul__(a,b):return Exact(a.x*Exact(b).x)
    __rmul__=__mul__
    def __truediv__(a,b):return Exact(a.x/Exact(b).x)
    def sqrt(a):return Exact(S.sqrt(a.x))
    def nonzero(a):return a.x!=0
    def mid(a):return float(a.x.evalf())

@lru_cache(None)
def volume(s,J,M):
    a,b,c,d=s;ls=C.labs(s,J);D=S.zeros(len(ls));R=S.Rational;h=S.diag(*[R(k*(k+2)+l*(l+2),8) for k,l in ls])
    for i,(K,L) in enumerate(ls):
        for j,(k,l) in enumerate(ls[:i+1]):
            if abs(K-k)>2 or abs(L-l)>2:continue
            v=0
            for p in C.ms(k):
                q=M-p
                if abs(q)>l or (l-q)%2:continue
                f=C.cg(k,l,J,p,q,M)
                if not f:continue
                v+=f*(C.cg(K,L,J,p,q,M)*C.dz(a,b,K,k,p)*C.dz(c,d,L,l,q)+R(1,2)*C.cg(K,L,J,p+2,q-2,M)*C.dp(a,b,K,k,p)*C.dm(c,d,L,l,q)+R(1,2)*C.cg(K,L,J,p-2,q+2,M)*C.dm(a,b,K,k,p)*C.dp(c,d,L,l,q))
            D[i,j]=D[j,i]=S.simplify(v)
    A=(h*D-D*h)/8;assert A.T==-A;Z=(-A*A).applyfunc(S.simplify);x=S.Symbol('x');p=S.Poly(Z.charpoly(x).as_expr(),x).sqf_part();roots=S.roots(p.as_expr(),x);assert len(roots)==p.degree() and all(r.is_nonnegative is True for r in roots)
    v=S.zeros(Z.rows);eye=S.eye(Z.rows)
    for r in roots:
        if r==0:continue
        a=eye
        for t in roots:
            if t!=r:a=a*(Z-t*eye)/(r-t)
        v+=a*r**R(1,4)
    v=v.applyfunc(S.simplify);_,vn=ep.volume(s,J,M);assert np.linalg.norm(np.array(v.evalf(),dtype=float)-vn)<2e-9
    return C.obj([[Exact(x) for x in row] for row in v.tolist()])

def main(ids):
    C.I=Exact;C.Z0=Exact(0);C.alg=lambda x:Exact(x);C.volume=volume
    front=json.loads((OMEGA/'FRONTIER_REBUILT.json').read_text())['rows'];req=json.loads((OMEGA/'ORBIT82_AMPLITUDE_REQUESTS.json').read_text());source=next(c for c in req['source_classes'] if c['source_orbit_id']==31);s=tuple(map(int,source['global_representative']));im={P.image(s,inv) for _,g,sg,inv in G};out=[]
    for rid in ids:
        t=tuple(map(int,front[rid]['target']));es=im&{x for op in P.E for x in P.outputs(t,op)};ks=im&{x for op in P.K_WORDS for x in P.outputs(t,op)};assert es and not ks
        blocks=[]
        for x in sorted(es):
            start=time.monotonic();q=ep.q_for(x,t);B=C.block(x,t,q);ex=[S.simplify(z.x) for z in B.flat];num,_=ep.block(x,t,q);err=float(np.linalg.norm(np.array([float(z.evalf()) for z in ex]).reshape(B.shape)-num.imag));assert err<1e-9
            r=dict(source=''.join(map(str,x)),square=q,shape=B.shape,entries=[str(z) for z in ex],all_zero=all(z==0 for z in ex),numeric_regression=err);blocks.append(r);print(rid,r,'seconds',time.monotonic()-start,flush=True)
        out.append(dict(target_orbit=rid,target=front[rid]['target'],root0_preimages=len(es),kkv_preimages=0,blocks=blocks,all_blocks_zero=all(b['all_zero'] for b in blocks)))
    (HERE/('E31_EXACT_'+('_'.join(map(str,ids)))+'.json')).write_text(json.dumps(dict(scope=__doc__,source=31,results=out),indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('ids',nargs='+',type=int);a=p.parse_args();main(a.ids)
