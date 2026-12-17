from trial import *
from repeat import db
from core98 import *
import functools as ft
new={7,47,96,97}
target={98}
fixed=set(plan['protected'])|{21}
relevant=old|new|target|{21}
data=json.loads(Path('follow/ecandidates.json').read_text())
@ft.lru_cache(None)
def eval_e(i,w,q0):
    x=f.parse(w)
    A=I.C.block(x,reps[i],q0)
    C,R=decode(list(A.shape),[[j,a.l,a.h] for j,a in enumerate(A.flat)])
    return C,R,max(x)**13*max(reps[i])**4
def eligible(i,w,R):
    return not ({j for j,v,t in hits(f.parse(w)) if j!=i}&R)
def get(i,R):
    if i in rows:
        st=plan['stages'][order[i]-1]
        if all(eligible(i,w,R) for w,q0 in st['sources']):
            return 'old',st['sources'],gram(st)[1]
    if i in db and eligible(i,db[i],R):
        return 'K',[[db[i],None]],None
    by=co.defaultdict(list)
    for w,q0,h in data[str(i)]:
        if not set(h)&R:by[tuple(q0)].append(w)
    for q0,words in by.items():
        # Approximate rank is only a proposal. Exact dyadic Gram check below.
        arrays=[I.P.block(f.parse(w),reps[i],q0)[0].imag for w in words]
        A=np.concatenate(arrays,axis=1)
        if np.linalg.matrix_rank(A,tol=1e-9)<A.shape[0]:continue
        try:b=certify([eval_e(i,w,q0) for w in words])[1]
        except (AssertionError,np.linalg.LinAlgError):continue
        return 'E',[[w,q0] for w in words],b
    return None
if __name__=='__main__':
 R=set(relevant);proof=[]
 for k in range(len(R)):
    p=None
    for i in sorted(R-fixed,key=lambda i:(i!=98,-order.get(i,0),i)):
        z=get(i,R)
        if z is not None:
            p=i;break
    if p is None:break
    typ,src,b=z;R.remove(p)
    proof.append([p,typ,src,str(b)])
    print(k,p,typ,len(src),flush=True)
    if p==98:break
 Path('follow/peel98.json').write_text(json.dumps({'remainder':sorted(R),'plan':proof},separators=(',',':')))
 print('remaining',sorted(R),flush=True)
