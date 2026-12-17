from trial import *
db={7:'02130112131111111111131111111111',45:'03140112141111111111141111111111',47:'21321301111131111111211111111111',95:'31241041111121111111411111111111',96:'13241111131111011111130111111111',107:'12451111101111411111104111111111',97:'13421111311113011111112111111111',110:'12451111121111411111104111111111'}
def go(i):
 x=f.parse(db[i]);t=reps[i];[(a,b)]=list(pair(x,t));assert a==b
 U=I.N.nodes(a)
 for h,l,k in [(x,t,'f'),(t,x,'b')]:
    if len(sys.argv)>4 and k!=sys.argv[4]:continue
    M=I.raw(h,l,a,b,U)
    np.savez('D%d%s.npz'%(i,k),c=M.c,r=M.r)
    print(i,k,M.c.shape,np.linalg.norm(M.c),np.linalg.norm(M.r),flush=True)
if __name__=='__main__':go(int(sys.argv[3]))
