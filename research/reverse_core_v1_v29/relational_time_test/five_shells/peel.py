from support import *
def master(js):
    raw=set().union(*(ball(face(j)) for j in js))
    cl=classes(raw);index={}
    for i,s in enumerate(cl):
        for x in all_images(s):index[bytes(x)]=i
    return list(cl),index
def hits(s,t,v,index):
    E,B=ops(v)
    result=set()
    for op in [*E.values(),*B]:
        a=bytearray(t)
        ids=[i for i,_ in op]
        for ds in it.product(*[[t[i]+d for d in dz if 0<=t[i]+d<=5] for i,dz in op]):
            for i,x in zip(ids,ds):a[i]=x
            key=index.get(bytes(a))
            if key is not None and a!=bytes(s):result.add(key)
    return result
def peel(js):
    reps,index=master(js); print(js,len(reps),len(index),flush=True)
    rest=set(range(len(reps)));done=[]
    while True:
        nxt=[]
        for i in sorted(rest):
            s=reps[i];bad=nodes(s)
            found=False
            for v in f.V:
                if v in bad:continue
                for a,b in it.combinations(f.AX,2):
                    if bad.intersection((v^a,v^b,v^a^b)):continue
                    t=list(s)
                    for e,d in ops(v)[0][a,b]:t[e]=2
                    h=hits(s,t,v,index)
                    if h.isdisjoint(rest):
                        nxt.append((i,v,a,b));found=True;break
                if found:break
        print('step',len(nxt),flush=True)
        if not nxt:break
        rest.difference_update(i for i,*_ in nxt);done.append(nxt)
    print('rest',len(rest),Counter(len(nodes(reps[i])) for i in rest),flush=True)
    assert not rest
    with open('pivots.txt','w') as out:
        for level,rows in enumerate(done,1):
            for i,v,a,b in rows:print(level,f.key(reps[i]),v,a,b,file=out)
if __name__=='__main__':peel([1,2,3])
