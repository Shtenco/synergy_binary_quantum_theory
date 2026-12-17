"""All-zero spectator pair-spin channel of the two-plane cluster."""
from core98 import *
from certificate import pack
from small98 import reduced
cases=[((2,3),(1,2)),((2,3),(2,1)),((3,3),(1,3)),((3,3),(2,2)),((4,2),(2,2)),((4,2),(3,1))]
def run(n):
 a,b=cases[n];x,t=reduced(a),reduced(b)
 [(p,q)]=list(pair(x,t))
 u=tuple(sorted(set(I.N.nodes(p)+I.N.nodes(q))))
 for tag,h,l in [('f',x,t),('b',t,x)]:
    M=I.raw(h,l,p,q,u)
    Path(f'follow/channel{n}{tag}.json').write_text(json.dumps([list(M.c.shape),pack(M)],separators=(',',':'))+'\n')
 print('complete',n,a,b,flush=True)
if __name__=='__main__':run(int(sys.argv[3]))
