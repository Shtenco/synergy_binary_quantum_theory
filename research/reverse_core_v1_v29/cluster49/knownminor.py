"""Joint rank lower bound from two complete rows, even before the last
auxiliary-row amplitude is available. No unknown entry set to zero."""
from verify49 import *
def block(n):
    a,b=cases[n];F,L=unpack(f'cluster49/raw{n}f.json');B,R=unpack(f'cluster49/raw{n}b.json')
    [(p,q)]=list(pair(S0[a],T[b]));k=8 if p==q else 16
    return (F-B.transpose(0,2,1))*(k<<62),(L+R.transpose(0,2,1))*(k<<62)
def main():
    audit()
    # Source 1 cannot hit row 49, by exact shift support.
    x,t=S0[1],T[0]
    assert not [op for op in ops if all(t[k]-x[k] in dict(op).get(k,(0,)) for k in range(32))]
    K0=block(0);K1=block(1);E0=eblocks()[0,1]
    out=[]
    for h in range(32):
        def mat(k):
            return np.block([[K0[k][h],np.zeros((1,2),object)],[E0[k][h],K1[k][h]]])
        X,R=mat(0),mat(1)
        n,b,e,ix=rank_lower(X,R)
        out.append(dict(channel=h,rank=n,gram=str(b),defect=str(e),rows=ix))
    Path('cluster49/ranksminor.json').write_text(json.dumps(out,indent=2)+'\n')
    print('rank distribution',dict(co.Counter(x['rank'] for x in out)),flush=True)
if __name__=='__main__':main()
