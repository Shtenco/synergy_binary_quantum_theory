#!/usr/bin/env python3
"""V57 orbit-level unique B-output witness. Conservative support ignores spin change bounds on all root edges."""
import itertools as it, math,json,time
from collections import Counter
import numpy as np
import extra_leakage as X
C,M,P,HERE=X.C,X.M,X.P,X.HERE
s,o=C.s,C.odd;anchor=(1,)*32
G=[tuple(sum(((v>>a)&1)<<p[a] for a in range(4))^z for v in P.V) for p in it.permutations(range(4)) for z in P.V]
def move(x,g):
    t=[0]*32
    for i,(v,w) in enumerate(P.E):t[P.edge(g[v],g[w])]=x[i]
    return tuple(t)
S={move(s,g) for g in G};O={move(o,g) for g in G};assert len(S)==96 and len(O)==24

def support(root):
    ns=P.N[root];es=[{P.edge(v,w) for v,w in [(root,a),(a,a^b^root),(a^b^root,b),(b,root)]} for a,b in it.combinations(ns,2)];cnt=[tuple(int(i in e) for i in range(32)) for e in es];return cnt,[tuple(a+b for a,b in zip(x,y)) for x,y in it.combinations_with_replacement(cnt,2)],{P.edge(root,c) for c in ns}
def pre(t,root):
    E,B,sp=support(root);hits=[]
    for label,Y in [('even',S),('odd',O),('anchor',{anchor})]:
        for k,choices in [('E',E),('B',B)]:
            for x in Y:
                if any(all((abs(a-b)<=n or i in sp) and (a-b-n)%2==0 for i,(a,b,n) in enumerate(zip(x,t,c))) for c in choices):hits.append((label,k,x))
    return hits

def main():
    st=time.monotonic();q1,q2=(1,2),(4,8);ed=sorted(set(M.ed(q1))|set(M.ed(q2)));t=list(s)
    for i,d in zip(ed,(1,-1,1,1,1,1,1,1)):t[i]+=d
    t=tuple(t);assert all(M.gd(t,v) for v in P.V);assert pre(t,0)==[('even','B',s)]
    # All pairings compatible with parity: exactly these two squares, either order.
    sq=list(it.combinations(P.N[0],2));pm=lambda q:sum(1<<e for e in M.ed(q));delta=sum(1<<i for i,(a,b) in enumerate(zip(s,t)) if (a-b)%2);assert [(a,b) for a,b in it.combinations(sq,2) if pm(a)^pm(b)==delta]==[(q1,q2)]
    B,L,Adj=X.block(s,t,q1,q2);sv=np.linalg.svd(B,compute_uv=False);rank=int(sum(sv>1e-10));print('new witness',B.shape,rank,sv[-1],sv[0],'seconds',time.monotonic()-st,flush=True)
    np.savez_compressed(HERE/'orbit_gate.npz',B=B,L=L,Adj=Adj)
    # Check the entire set of distinct transformed (root, source, output) witnesses.
    tests={(g[0],move(s,g),move(t,g)) for g in G};sources=set();roots=set();checks=[]
    for v,x,y in sorted(tests):
        h=pre(y,v);assert h==[('even','B',x)],(v,h);sources.add(x);roots.add(v);checks.append(dict(root=v,source=list(x),output=list(y)))
    assert sources==S and roots==set(P.V)
    data=dict(scope='Conservative spin support at all 16 nodes; unique B-only preimage on two symmetry orbits plus all-half anchor. Matrix amplitudes at root0, ranks transported only under signed covariance of the fixed-graph candidate.',pair=[list(q1),list(q2)],input_spins=list(s),output_spins=list(t),even_orbit=len(S),odd_orbit=len(O),total_sectors=len(S)+len(O)+1,shape=list(B.shape),rank=rank,min_singular=float(sv[-1]),max_singular=float(sv[0]),sv=sv.tolist(),distinct_witnesses=len(tests),covered_even_assignments=len(sources),covered_roots=len(roots),conservative_root_spurs='unbounded magnitude; parity only on root edges',checks=checks,seconds=time.monotonic()-st)
    (HERE/'orbit_gate_results.json').write_text(json.dumps(data,indent=2)+'\n');print({k:v for k,v in data.items() if k not in ('checks','sv','input_spins','output_spins')},flush=True)
if __name__=='__main__':main()
