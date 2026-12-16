import sys,json,itertools as it,numpy as np
from collections import Counter
sys.path.insert(0,sys.argv[1])
import frontier as f
from all_root_support import ops,translate
base=(1,)*32
def ball(x):
    return set(f.outputs(x,list(f.EOP.values())+f.BOP))
def face(j):
    return tuple(j if i in f.QS[4,8] else 1 for i in range(32))
def edges(s):return frozenset(i for i,c in enumerate(s) if c!=1)
def nodes(s):return frozenset(v for i in edges(s) for v in f.ED[i])
def all_images(s):
    for v in f.V:
        for a in it.permutations(f.AX):
            g=[v^sum(a[i] for i in range(4) if w>>i&1) for w in f.V]
            yield tuple(s[f.edge(g[x],g[y])] for x,y in f.ED)
def classes(S):
    rest=set(S);out={}
    while rest:
        s=rest.pop();im=set(all_images(s))
        rest-=im
        out[min(im)]=len(im)
    return dict(sorted(out.items()))
if __name__=='__main__':
    for i in (1,2,3):
        S=ball(face(i));cl=classes(S)
        print(i,len(S),len(cl),sum(cl.values()),Counter(len(nodes(x)) for x in cl),Counter(max(x) for x in cl))
