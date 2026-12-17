from support import *
sources=[e,s,z]+[f.parse(w) for i in tail for w,_ in plan['stages'][order[i]-1]['sources']]
uncontrolled=sorted({j for x in sources for j,v,t in hits(x)}-old-{21})
limit=max(map(max,sources))
print('frontier complement touched',uncontrolled,'max input',limit,'max output <=',limit+2)
for x in sources:
    print(f.key(x),sorted({j for j,v,t in hits(x)}-old-{21}))
