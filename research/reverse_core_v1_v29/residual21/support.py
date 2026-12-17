from mixed import *
e=f.parse('01320110211112211111112111111111')
z=f.parse('22332112111111311111113111111111')
tail=[117,34,101,111]
old=set(rows)|set(plan['protected'])
def verify():
    assert len(old)==101 and 21 not in old and 72 in old
    for x,expected in [(e,{21,72}),(s,{21,72,104}),(z,{104})]:
        H=set(hits(x))
        assert {(j,v,t) for j,v,t in H if j in (old|{21})-set(tail)}=={(j,0,reps[j]) for j in expected}
        print(f.key(x),sorted(j for j,v,t in H))
    for i in (21,72):
        t=reps[i]
        assert I.N.valid(e,t,q)
        matches=[]
        for a,b in it.combinations_with_replacement(f.QS,2):
            A,B=set(f.QS[a]),set(f.QS[b])
            if all(abs(s[k]-t[k]) in ((0,2) if k in A&B else (1,) if k in A|B else (0,)) for k in range(32)):
                matches.append((a,b))
        assert matches==[(q,r)] and all(abs(s[k]-t[k])==2 for k in set(f.QS[q])&set(f.QS[r]))
    assert I.N.valid(z,reps[104],(1,2))
    for x in (e,s,reps[21],reps[72]):
        assert f.dim(x)==4096 and math.prod(I.N.gd(x,v) for v in union)==16
    for n,i in enumerate(tail):
        st=plan['stages'][order[i]-1]
        for word,_ in st['sources']:
            H=set(hits(f.parse(word)))
            assert {(j,v,t) for j,v,t in H if j in (old|{21})-set(tail[n+1:])}=={(i,0,reps[i])}
        assert gram(st)[1]>0
    assert character(reps[21],True)['dim']==1056
    assert sum(character(reps[j],True)["dim"] for j in old)==398984
    assert sum(character(reps[j],True)["dim"] for j in rows)==394404
    assert character(reps[21],True)["orbit"]==96
    assert max(map(max,(s,e,z)))==4
    assert all(max(f.parse(w))<=4 for i in tail for w,_ in plan["stages"][order[i]-1]["sources"])
if __name__=='__main__':verify()
