"""Certified rank with incomplete source families entirely omitted."""
from checkchannel import *
# An unavailable block can be bypassed only by excluding the entire corresponding source(s).
available=[i for i in range(len(cases)) if i!=3 and all((Path('follow')/f'channel{i}{k}.json').exists() or Path(__file__).with_name(f'channel{i}{k}.json').exists() for k in 'fb')]
data={}
for n in available:
 a,b=cases[n];F,L=pack_c(n,'f');B,R=pack_c(n,'b')
 [(p,q)]=list(pair(reduced(a),reduced(b)))
 k=8 if p==q else 16
 data[a,b]=((F-B.T)*(k<<62),(L+R.T)*(k<<62))
for a,b in [((2,3),(1,3)),((2,3),(2,2))]:
 x,t=reduced(a),reduced(b);[q]=[q for q in f.QS if I.N.valid(x,t,q)]
 A=I.C.block(x,t,q)
 X,R=decode(list(A.shape),[[j,v.l,v.h] for j,v in enumerate(A.flat)])
 data[a,b]=9*X,9*R
for (a,b),(C,R) in list(data.items()):data[a[::-1],b[::-1]]=C,R
sources=[]
for a in src:
 needed=[b for b in dst if any(all(state(*b)[k]-state(*a)[k] in dict(op).get(k,(0,)) for k in range(32)) for op in ops)]
 if all((a,b) in data for b in needed):sources.append(a)
print('complete sources',sources)
def matrix(i):return np.block([[data.get((a,b),[np.zeros((min(b)+1,min(a)+1),object)]*2)[i] for a in sources] for b in dst])
X,R=matrix(0),matrix(1)
n,b,e,ix=rank_lower(X,R)
assert n>=9
Path("follow/submatrix.json").write_text(json.dumps({"sources":sources,"denominator":str(9*D),"center":X.tolist(),"radius":R.tolist(),"rank_lower":n,"gram_lower":str(b),"defect":str(e),"rows":ix},separators=(",",":"))+"\n")
print('quotient dimension lower',max(0,272-84*min(4,11-n)))
