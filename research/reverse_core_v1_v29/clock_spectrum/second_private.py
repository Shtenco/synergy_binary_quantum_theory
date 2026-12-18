"""Search private source patterns for complete Q2, not only the clock frontier.
Enumerate all overapproximate one/two-square outputs of a proposed source.
"""
from remote import *
import functools as ft
R=json.loads(Path('shell2.json').read_text())['possible']
def max2(s):
    a={i for i,x in enumerate(s) if x==3};b={i for i,x in enumerate(s) if x==4}
    links=set()
    for v,p,q in ops:
        if not b<=q or not a<=p|q:continue
        edges=sorted(p|q)
        opts=[tuple(k for k in range(3) if (abs(k-s[e])==1 if e in p else abs(k-s[e]) in (0,2))) for e in edges]
        for xs in it.product(*opts):
            y=bytearray(s)
            for e,x in zip(edges,xs):y[e]=x
            if max(y)>2:continue
            y=bytes(y)
            if dim(y):
                links.add((v,y))
                if len(links)>1:return links
    return links
def ld(s,v):
 a,b,c,d=sorted(s[k] for k in legs[v])
 return 0 if (a+b+c+d)%2 else max(0,1+(a+b-max(b-a,d-c))//2)
out=[];nc=0
for i,(_,_,_,w) in enumerate(R):
 y=bytes(map(int,w))
 for a,b in it.combinations(range(6),2):
    f,g=squares[0][a],squares[0][b]
    if set(f)&set(g):continue
    edges=sorted(set(f)|set(g))
    # Raise every 2 to 3, 1 can map to 0 or 2 (both force unique return),
    # 0 maps to 1; alternative returns are checked, not ignored.
    for xs in it.product(*[([0,2] if y[k]==1 else [y[k]+1]) for k in edges]):
        z=bytearray(y)
        for k,j in zip(edges,xs):z[k]=j
        z=bytes(z)
        if z in direct or not dim(z) or max(z)!=3:continue
        nc+=1
        if max2(z)!={(0,y)}:continue
        vs={v for k in edges for v in pairs[k]}
        sz,tz=(math.prod(ld(s,v) for v in vs) for s in (z,y))
        out.append((i,w,''.join(map(str,z)),(a,b),sz,tz))
print('tested',nc,'private candidates',len(out),'row orbits',len({r[0] for r in out}))
print('dimension sufficient',sum(a>=b for i,w,z,q,a,b in out),'covered rows',len({i for i,w,z,q,a,b in out if a>=b}))
Path('second_private.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
