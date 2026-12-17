from graph import *
def pair(x,t):
 for a,b in it.combinations_with_replacement(f.QS,2):
    A,B=set(f.QS[a]),set(f.QS[b])
    if all(abs(x[k]-t[k]) in ((0,2) if k in A&B else (1,) if k in A|B else (0,)) for k in range(32)) and all(abs(x[k]-t[k])==2 for k in A&B):
        yield a,b
def compute(z):
 i,w=z
 x=f.parse(w);t=reps[i]
 for a,b in pair(x,t):
    U=tuple(sorted(set(I.N.nodes(a)+I.N.nodes(b))))
    M=I.N.raw(x,t,a,b,U)[0]-I.N.raw(t,x,a,b,U)[0].conj().T
    print(i,w,a,b,M.shape,np.linalg.svd(M,compute_uv=False)[-1],flush=True)
if __name__=='__main__':
 import multiprocessing as mp
 with mp.Pool(4) as p:p.map(compute,[(80,'04421121411114111111011111111111'),(48,'03321121311113111111011111111111'),(96,'13241111131111011111130111111111'),(7,'02130112131111111111131111111111'),(47,'21321301111131111111211111111111')])
