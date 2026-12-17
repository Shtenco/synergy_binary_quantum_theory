"""Recalculate the original local E enclosures with V12 dyadic endpoints."""
from frontier94 import *
import certify_unique as C
def stage(st):
    i=st['row'];t=reps[i];out=[]
    for word,q in st['sources']:
        s=f.parse(word)
        assert set(k for k in range(32) if s[k]!=t[k])==set(f.QS[tuple(q)])
        assert all(abs(s[k]-t[k])==1 for k in f.QS[tuple(q)])
        M=C.block(s,t,tuple(q))
        entries=[[j,str(x.l),str(x.h)] for j,x in enumerate(M.flat) if x.l or x.h]
        out.append([word,q,list(M.shape),entries])
    return [i,f.key(t),st['union'],out]
if __name__=='__main__':
    import multiprocessing as mp
    stages=sorted(plan['stages'],key=lambda t:t['row']!=84)
    with mp.get_context('fork').Pool(5) as pool:
        for r in pool.imap_unordered(stage,stages):
            Path('row%03d.json'%r[0]).write_text(json.dumps(r,separators=(',',':'))+'\n')
            print(r[0],flush=True)
