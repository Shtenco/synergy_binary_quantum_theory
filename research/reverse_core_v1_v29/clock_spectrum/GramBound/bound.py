from pathlib import Path
src=Path("check.py").read_text()
exec(src[:src.index("records=[]")])
sys.argv=['bound','.']
exec(src[src.index('d=json.loads'):src.index('# Weighted')])
anchor=bytes([1]*32)
T={bytes(1+(j in p)+(j in q) for j in range(32)) for faces in squares for p,q in it.combinations(faces,2) if len(set(p)&set(q))==1}
assert len(T)==96
H=T|{anchor}
for x in (anchor,min(T)):
 assert images(x)==(T if x in T else {anchor})
 rows=[]
 for v,faces in enumerate(squares):
  for p in faces:
   if any(x[i]!=1 for u in range(16) if set(legs[u])&set(p) for i in legs[u]):continue
   y=bytes(2 if i in p else x[i] for i in range(32))
   if candidates(y,v)&H=={x}:rows.append((v,p))
 print(len(rows),rows[:1])
assert len(rows)==28 and all(max(x)==3 for x in T)
assert len({(v,tuple(sorted(p))) for v,fs in enumerate(squares) for p in fs})==96
a2=400*10**18*19**15
e=Q(816,10**6)**2
u=28*e/3**17
v=96*e/2**4
# ||A x||=r; ||x_T||<=r/sqrt(u); ||x_anchor||<=(r+a||x_T||)/sqrt(v)
L=1/u+2*(1+a2/u)/v
gap=1/(L*a2)
assert gap>Q(1,10**110)
print('u,v,gap',float(u),float(v),float(gap))
s=1-Q(32041,300000000)/44
print('trace first lower',float(2126+2297*s),'minimum trace loss',float(2126+2297*s-2297))
print('branch minimum trace loss',float((2126+2297*s-2297)/2))
assert gap>Q(782,10**101) and s/2>Q(4999987,10000000)
