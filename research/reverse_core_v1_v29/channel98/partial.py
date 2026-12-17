"""Verify all complete KKV raw pairs saved with this pass."""
from checkchannel import *
p=Path(__file__).parent
res=[]
for i,(a,b) in enumerate(cases):
    if not all((p/f'channel{i}{tag}.json').exists() for tag in 'fb'):continue
    F,L=pack_c(i,'f');B,R=pack_c(i,'b')
    x,t=reduced(a),reduced(b)
    [(q,r)]=list(pair(x,t))
    k=8 if q==r else 16
    n,beta,e,ix=rank_lower((F-B.T)*(k<<62),(L+R.T)*(k<<62))
    assert n>0
    res.append([i,n,float(beta),float(e)])
    print(i,n,float(beta),float(e))
assert any(i==1 and n==2 and b>0.0761 for i,n,b,e in res)
if all((p/f'channel{i}{tag}.json').exists() for i in (0,1) for tag in 'fb'):
    blocks=[]
    for i in (0,1):
        F,L=pack_c(i,'f');B,R=pack_c(i,'b');k=16 if i==0 else 8
        blocks.append(((F-B.T)*(k<<62),(L+R.T)*(k<<62)))
    (A,r),(B,s)=blocks
    X=np.block([[A,B],[B,A]])
    W=np.block([[r,s],[s,r]])
    n,beta,e=certify([(X,W,81)])
    print('pair 98, rank',n,'Gram lower',float(beta),'defect',float(e))
