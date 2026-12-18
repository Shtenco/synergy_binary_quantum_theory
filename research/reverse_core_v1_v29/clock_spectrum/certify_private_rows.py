"""Exact rational right inverse checks, private support, and finite clock Gram bounds."""
from remote import *
from fractions import Fraction as F
import numpy as np
rr={y for v,y in piv if v==0}
reps=sorted({min(bytes(map(y.__getitem__,g)) for g in group[:24]) for y in rr})
def rc(v,y):
 w=bytes(y[edge(a^v,b^v)] for a,b in pairs)
 return reps.index(min(bytes(map(w.__getitem__,g)) for g in group[:24]))
def mat(x):return [[F(v) for v in r] for r in x]
def n2(x):return max(sum(map(abs,r)) for r in x)*max(sum(map(abs,c)) for c in zip(*x))
def right_cert(R):
    C,D=mat(R['center']),mat(R['radius'])
    assert all(x>=0 for row in D for x in row)
    B=R.get('right_inverse',np.linalg.pinv(np.array(R['center'],float)).tolist());Y=mat(B)
    b,a=R['shape'];assert len(C)==b and len(Y)==a
    E=[[abs(F(i==j)-sum(C[i][k]*Y[k][j] for k in range(a)))+sum(D[i][k]*abs(Y[k][j]) for k in range(a)) for j in range(b)] for i in range(b)]
    err=n2(E);ny=n2(Y)
    assert err<F(1,10**8)
    sig=next(l for l in map(F,('1/4','1/8','1/16','1/20','1/50','1/100','1/150','1/200','1/250','1/500','1/1000','1/10000','1/1000000')) if l*l*ny<F(9999,10000)**2)
    return sig,err,B
A=json.loads(Path('../orbit98_recovery/face_pair/anchorE.json').read_text())
an2=n2([[F(abs(x)+y,A['denominator']) for x,y in zip(z,w)] for z,w in zip(A['center'],A['radius'])])
assert an2<F(1,2)
rlist=[('private_block.json',json.loads(Path('private_block.json').read_text()))]
for fn in ('projected_1265.json','projected_1410.json','projected_212.json'):
 r=json.loads(Path(fn).read_text())
 assert 'right_inverse' in r
 rlist.append((fn,r))
certs=[];closed=set();extra=F(0)
for fn,R in rlist:
    i=R['row']
    if i in closed:continue
    s,t=bytes(map(int,R['source'])),bytes(map(int,R['target']))
    assert t==reps[i] and s not in direct and s not in sources and not match(s)
    links={(v,y) for v in range(16) for y in candidates(s,v) if (v,y) in piv}
    assert links=={(0,t)}
    fs=[set(f) for f in squares[0]]
    ok=[(a,b) for a,b in it.combinations_with_replacement(range(6),2) if all(abs(s[k]-t[k]) in ((0,2) if k in fs[a]&fs[b] else (1,) if k in fs[a]^fs[b] else (0,)) for k in range(32))]
    assert len(ok)==1 and all(abs(s[k]-t[k])==2 for k in fs[ok[0][0]]&fs[ok[0][1]])
    sig,err,Y=right_cert(R)
    rows={(v,y) for v,y in piv if rc(v,y)==i};counts=Counter(piv[r] for r in rows)
    assert set(counts)==T and len(set(counts.values()))==1
    q=next(iter(counts.values()));ns=len(images(s));assert ns%len(rows)==0
    lower=sig**2/F(max(s)**13*max(t)**4)
    extra+=q*F(max(s),3)**13*an2/sig**2
    certs.append(dict(row=i,file=fn,source=R['source'],target=R['target'],source_orbit=ns,row_orbit=len(rows),
      rows_per_clock_target=q,source_per_row=ns//len(rows),sigma_lower=str(sig),gram_lower=str(lower),
      defect_squared_upper=float(err),right_inverse=Y if fn=='private_block.json' else None))
    closed.add(i)
C=F(6540000,3237959)*(1+extra)
CE=math.ceil(C)
untouched=set(range(9))-{0,2,5,8}-closed
cnt=Counter(t for (v,y),t in piv.items() if rc(v,y) in untouched)
if untouched:
    assert set(cnt)==T and len(set(cnt.values()))==1
    un=next(iter(cnt.values()));obstruction=un*F(816,10**6)**2/F(3**17)
else:un=0;obstruction=F(0)
out=dict(closed=sorted(closed),certs=certs,anchor_norm_squared_upper=str(an2),
  finite_lift_norm_squared_upper=CE,finite_clock_gram_lower=str(F(1,CE)),
  untouched_orbits=sorted(untouched),untouched_rows_per_clock_target=un,
  untouched_rows=un*len(T),clock_residual_squared_lower=str(obstruction))
Path('private_rows_certificate.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
for r in certs:print({k:v for k,v in r.items() if k!='right_inverse'})
print('closed',sorted(closed),'finite clock norm squared <=',CE,'Gram >=',float(F(1,CE)))
print('untouched',sorted(untouched),'rows',un*len(T),'residual squared >=',float(obstruction))
