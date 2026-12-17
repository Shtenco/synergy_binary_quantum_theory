from base import *
import interval_b as I
s=f.parse('00330110221112211111122111111111')
q,r=(2,4),(2,8)
union=tuple(sorted(set(I.N.nodes(q)+I.N.nodes(r))))
def mid(x,y,a,b):
    A,B=set(I.N.ed(a)),set(I.N.ed(b))
    assert A&B=={f.edge(0,2)}
    assert {x[f.edge(0,2)],y[f.edge(0,2)]} in ({0},{0,2})
    u=tuple(1 if i in A&B else y[i] if i in A else x[i] for i in range(32))
    assert I.N.valid(x,u,a) and I.N.valid(u,y,b)
    return u
I.N.midpoint=mid
if __name__=='__main__':
    for i in (21,72):
        t=reps[i]
        for a,b in [(s,t),(t,s)]:
            X=I.raw(a,b,q,r,union)
            np.savez('K%d%s.npz'%(i,'f' if a==s else 'b'),c=X.c,r=X.r)
            print(i,X.c.shape,np.linalg.norm(X.c),np.linalg.norm(X.r),flush=True)
