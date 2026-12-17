from base import *
import interval_b as I
s=f.parse('01430110211112311111113111111111')
q,r=(2,4),(4,8)
union=tuple(sorted(set(I.N.nodes(q)+I.N.nodes(r))))
if __name__=='__main__':
    for i in (21,72):
        t=reps[i]
        for a,b in [(s,t),(t,s)]:
            if len(sys.argv)>3 and sys.argv[3]!=str(i)+("f" if a==s else "b"):continue
            X=I.raw(a,b,q,r,union)
            np.savez('L%d%s.npz'%(i,'f' if a==s else 'b'),c=X.c,r=X.r)
            print(i,X.c.shape,np.linalg.norm(X.c),np.linalg.norm(X.r),flush=True)
