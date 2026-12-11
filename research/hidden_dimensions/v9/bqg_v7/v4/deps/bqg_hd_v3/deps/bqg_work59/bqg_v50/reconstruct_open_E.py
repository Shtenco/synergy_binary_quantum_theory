#!/usr/bin/env python3
"""Direct fixed Q4 E reconstruction from V6 pw_core/T_sequences and V15 symmetric volume.
All open spin outputs; only vacuum/single-square Gauss inputs. No full B/KKV.
"""
import itertools as it, functools as ft, math, time, json
from pathlib import Path
import numpy as np
from sympy import Rational
from sympy.physics.wigner import clebsch_gordan
V=range(16); E=tuple(sorted((v,v^(1<<a)) for v in V for a in range(4) if not(v>>a&1))); I={e:i for i,e in enumerate(E)}
N={v:tuple(sorted(v^(1<<a) for a in range(4))) for v in V}
def edge(x,y):return I[tuple(sorted((x,y)))]
def local(s,v):return tuple(s[edge(v,w)] for w in N[v])
@ft.lru_cache(None)
def cg(a,b,c,m,n,p):return float(clebsch_gordan(*[Rational(x,2) for x in (a,b,c,m,n,p)])) if m+n==p else 0.
@ft.lru_cache(None)
def ms(s):return tuple(range(s,-s-1,-2))
@ft.lru_cache(None)
def ks(s):a,b,c,d=s;return tuple(sorted(set(range(abs(a-b),a+b+1,2))&set(range(abs(c-d),c+d+1,2))))
@ft.lru_cache(None)
def ep(s):return np.fliplr(np.diag([(-1)**i for i in range(s+1)]))
def app(t,l,a):return np.moveaxis(np.tensordot(a,np.moveaxis(t,l,0),axes=(1,0)),0,l)
@ft.lru_cache(None)
def sing(v,s,k):
    a=np.zeros(tuple(x+1 for x in s),complex);mm=[ms(x) for x in s]
    for ix in np.ndindex(*a.shape):
        m=[mm[i][x] for i,x in enumerate(ix)];p=m[0]+m[1]
        if sum(m)==0 and abs(p)<=k and (k-p)%2==0:a[ix]=cg(s[0],s[1],k,m[0],m[1],p)*cg(s[2],s[3],k,m[2],m[3],-p)*(-1)**((k-p)//2)/math.sqrt(k+1)
    for l,w in enumerate(N[v]):
        if w<v:a=app(a,l,ep(s[l]))
    return a
@ft.lru_cache(None)
def basis(v,s):return np.stack([sing(v,s,k).ravel() for k in ks(s)],axis=1) if ks(s) else np.zeros((math.prod(x+1 for x in s),0))
@ft.lru_cache(None)
def sm(s):
    j=s/2;m=np.array(ms(s))/2;p=np.zeros((s+1,s+1),complex)
    for c in range(1,s+1):p[c-1,c]=math.sqrt(j*(j+1)-m[c]*(m[c]+1))
    return (p+p.T)/2,(p-p.T)/(2j),np.diag(m)
@ft.lru_cache(None)
def vol(s):
    d=math.prod(x+1 for x in s);q=np.zeros((d,d),complex)
    for r in range(4):
        tri=[i for i in range(4) if i!=r]
        for p in it.permutations(range(3)):
            a=[np.eye(x+1) for x in s]
            for i,l in enumerate(tri):a[l]=sm(s[l])[p[i]]
            z=a[0]
            for b in a[1:]:z=np.kron(z,b)
            q+=(-1)**(r+1+sum(p[i]>p[j] for i in range(3) for j in range(i+1,3)))*z/4
    ev,u=np.linalg.eigh((q+q.conj().T)/2);tol=1000*np.finfo(float).eps*d*max(1,np.max(abs(ev)))
    return (u*np.where(abs(ev)>tol,np.sqrt(abs(ev)),0))@u.conj().T
@ft.lru_cache(None)
def leg(s,t,i):return np.array([[cg(s,1,t,m,1-2*i,n) for m in ms(s)] for n in ms(t)])
@ft.lru_cache(None)
def proj(v,s,ops,free):
    assert len(ks(s))==1
    z=sing(v,s,ks(s)[0]).copy();s=list(s)
    for o in ops:
        if o[0]=='V':
            for l,w in enumerate(N[v]):
                if w<v:z=app(z,l,ep(s[l]).T)
            z=(vol(tuple(s))@z.ravel()).reshape(z.shape)
            for l,w in enumerate(N[v]):
                if w<v:z=app(z,l,ep(s[l]))
        else:
            _,x,y,si,so,i,j=o;l=N[v].index(y if x==v else x);assert s[l]==si
            a=leg(si,so,i if v==x else j) if x<y else leg(so,si,j if v==y else i).T
            z=app(z,l,a);s[l]=so
    return z.ravel() if free else basis(v,tuple(s)).conj().T@z.ravel()
def seqs(v):
    for r in range(4):
        a,b,c=[w for i,w in enumerate(N[v]) if i!=r]
        for a,b,c in ((a,b,c),(b,c,a),(c,a,b)):
            for i,j,k in it.product(range(2),repeat=3):
                x=(('V',v),('P',(c,v),k,i),('P',(v,c),j,k));y=(('P',(c,v),k,i),('V',v),('P',(v,c),j,k));z=v^a^b
                pf=('P',(v,a,z,b,v),i,j);pr=('P',(v,b,z,a,v),i,j)
                for sign,s in ((1,x+(pf,)),(-1,x+(pr,)),(-1,y+(pf,)),(1,y+(pr,))):
                    p=-.5j*sign*(-1)**r
                    yield p,s
                    yield -p,tuple(o if o[0]=='V' else ('P',o[1][::-1],o[3],o[2]) for o in s[::-1])
@ft.lru_cache(None)
def expanded(seq):
    opt=[]
    for o in seq:
        if o[0]=='V':opt.append([(o,)]);continue
        _,p,i,j=o;paths=[]
        for middle in it.product(range(2),repeat=len(p)-2):
            c=(i,)+middle+(j,);paths.append(tuple(('H',x,y,c[k],c[k+1]) for k,(x,y) in enumerate(zip(p,p[1:]))))
        opt.append(paths)
    return tuple(sum(a,()) for a in it.product(*opt))
def calc(s0,v=0):
    ins=[local(s0,w) for w in V];assert all(len(ks(s))==1 for s in ins)
    out={};count=0;s=list(s0);ops=[[] for w in V]
    def branch(steps,n,amp):
        nonlocal count
        if n==len(steps):
            key=tuple(s);ls=[local(s,w) for w in V]
            if any(not ks(ls[w]) for w in V if w!=v):return
            z=np.ones(1,complex)
            for w in V:
                if not ops[w] and w!=v:continue
                b=proj(w,ins[w],tuple(ops[w]),w==v)
                if not b.size or not np.any(b):return
                z=z*b[0] if b.size==1 else np.kron(z,b)
            if key in out:out[key]+=amp*z
            else:out[key]=amp*z
            count+=1;return
        o=steps[n]
        if o[0]=='V':ops[o[1]].append(('V',));branch(steps,n+1,amp);ops[o[1]].pop();return
        _,x,y,i,j=o;idx=edge(x,y);si=s[idx]
        for so in (si-1,si+1):
            if so<0:continue
            s[idx]=so;l=('H',x,y,si,so,i,j);ops[x].append(l);ops[y].append(l)
            branch(steps,n+1,amp*math.sqrt((si+1)/(so+1) if x<y else (so+1)/(si+1)))
            ops[x].pop();ops[y].pop();s[idx]=si
    for p,seq in seqs(v):
        for st in expanded(seq):branch(st,0,p)
    norm=math.sqrt(sum(np.vdot(z,z).real for z in out.values()));leak=0
    for s,z in out.items():
        b=basis(v,local(s,v));z=z.reshape(b.shape[0],-1);leak+=np.linalg.norm(z-b@(b.conj().T@z))**2
    return out,{'norm':norm,'leak':math.sqrt(leak),'blocks':len(out),'coordinates':sum(z.size for z in out.values()),'nonzero_routes':count}
def square(a,b,base=0):
    x=base^(1<<a);y=base^(1<<b);z=x^(1<<b);s=[0]*32
    for e in ((base,x),(x,z),(z,y),(y,base)):s[edge(*e)]=1
    return tuple(s)
if __name__=='__main__':
    import sys
    t=time.monotonic();results=[];maps=[]
    tasks=[('vacuum',(0,)*32),('incident_01',square(0,1)),('remote_01',square(0,1,4))]
    if '--all' in sys.argv:tasks=[('vacuum',(0,)*32)]+[(f'square_{i}{j}_base{v}',square(i,j,v)) for i,j in it.combinations(range(4),2) for v in V if not(v>>i&1 or v>>j&1)]
    for label,s in tasks:
        out,r=calc(s);r.update(label=label,seconds=time.monotonic()-t);results.append(r);maps.append(out);print(r,flush=True)
    G=np.array([[sum(np.vdot(x[k],y[k]) for k in x.keys()&y.keys()) for y in maps] for x in maps]);rows={'scope':'Direct open E0 reconstruction, no B/KKV computed','columns':results,'gram_real':G.real.tolist(),'gram_imag':G.imag.tolist(),'singular_values':np.sqrt(np.maximum(0,np.linalg.eigvalsh(G))).tolist()}
    # Archive the complete reachable output block maps, with one common column order.
    keys=sorted(set().union(*(set(m) for m in maps)))
    blocks={}
    for i,k in enumerate(keys):
        d=next(len(m[k]) for m in maps if k in m)
        blocks['b'+str(i)]=np.column_stack([m.get(k,np.zeros(d,complex)) for m in maps])
    np.savez_compressed(Path(__file__).with_name('open_E_columns.npz'),keys=np.array(keys),edges=np.array(E),input_spins=np.array([s for _,s in tasks]),**blocks)
    rows['union_blocks']=len(keys);rows['union_coordinates']=sum(a.shape[0] for a in blocks.values())
    rows['total_nonzero_routes']=sum(r['nonzero_routes'] for r in results)
    rows['gram_rank_tol_1e_10']=int(np.linalg.matrix_rank(G,tol=1e-10))
    direct=np.linalg.svd(np.vstack(list(blocks.values())),compute_uv=False)
    rows['direct_singular_values']=direct.tolist()
    rows['direct_rank_tol_1e_10']=int(np.sum(direct>1e-10))
    rows['uniform_E_norm']=float(np.sqrt(max(0,G[1:,1:].sum().real)))
    rows['uniform_compensation_norm']=2/3*.47291187558574616*rows['uniform_E_norm']
    Path(__file__).with_name('open_E_results.json').write_text(json.dumps(rows,indent=2)+'\n')
