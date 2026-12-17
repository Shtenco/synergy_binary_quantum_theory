"""Individual row98 test (not a joint rank increment)."""
from verify import *
data=[]
for n in (0,1):
 a,b=cases[n]
 F,L=unpack(f'all98/raw{n}f.json');B,R=unpack(f'all98/raw{n}b.json')
 [(p,q)]=list(pair(state(*a),state(*b)));k=8 if p==q else 16
 data.append(((F-B.transpose(0,2,1))*(k<<62),(L+R.transpose(0,2,1))*(k<<62)))
swap=patterns[:,[3,4,5,0,1,2]]@np.array([32,16,8,4,2,1])
res=[]
for h in range(64):
 def mat(k):
  A,B=data[0][k],data[1][k]
  return np.block([[A[h],B[swap[h]]],[B[h],A[swap[h]]]])
 X,R=mat(0),mat(1)
 n,b,e,ix=rank_lower(X,R)
 res.append(dict(channel=h,rank=n,gram=str(b),defect=str(e),rows=ix))
Path('all98/individual.json').write_text(json.dumps(res,indent=2)+'\n')
f=[x for x in res if x['rank']==4];print('FULL',len(f),'min Gram',min(float(Fraction(x['gram'])) for x in f),flush=True)
