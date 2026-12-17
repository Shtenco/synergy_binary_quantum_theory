"""Independent factorized low-spectator regression for all-zero/free channel."""
from verify49 import *
keep={*A,*B}|{f.edge(1,w) for w in N[1]}
def reduced(s):return tuple(j if k in keep else 0 for k,j in enumerate(s))
def phase(s):
    sp=P.local(s,1);c=channels(1,sp)[0]
    k,l=C.labs(sp,0)[0]
    sign=overlap(vector(1,sp,((0,1),(2,3)),k),c)
    assert sign in (-1,1)
    for v in remote[1:]:
        inside=tuple(i for i,w in enumerate(N[v]) if f.edge(v,w) in A+B)
        _,p=rotation(v,P.local(s,v),inside);assert p==1
    return int(sign)
def main():
    for n,(a,b) in enumerate(cases):
        if not all(Path(f'cluster49/raw{n}{tag}.json').exists() for tag in 'fb'):continue
        s,t=S0[a],T[b]
        x,y=reduced(s),reduced(t)
        [(p,q)]=list(pair(x,y));u=tuple(sorted(set(N0.nodes(p)+N0.nodes(q))))
        F=N0.raw(x,y,p,q,u)[0];B=N0.raw(y,x,p,q,u)[0]
        Z=(F-B.conj().T)*(8/9 if p==q else 16/9)*phase(s)*phase(t)
        f1,r1=unpack(f'cluster49/raw{n}f.json');b1,s1=unpack(f'cluster49/raw{n}b.json')
        k=8 if p==q else 16
        X=(f1[0]-b1[0].T).astype(float)*k/(9*2**50)
        err=float(np.linalg.norm(Z-X))
        assert err<1e-10,(n,err)
        print(n,'independent reduced regression',err,flush=True)
if __name__=='__main__':main()
