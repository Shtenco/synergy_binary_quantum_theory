#!/usr/bin/env python3
"""Independent one-loop curvature/flux deformation probe on K5 and Q4.
Dimensionless diagnostic, not a derived physical diffeomorphism constraint.
All fundamental hit channels included; only touched vertices are represented.
"""
import functools as ft,itertools as it,math,json,sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'bqg_v6'));import pw_core as P
SIG=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.diag([1.,-1.])]
def kron(xs):
    a=np.ones((1,1),complex)
    for x in xs:a=np.kron(a,x)
    return a

def graph(name):
    n=5 if name=='K5' else 16
    N={v:tuple(w for w in range(n) if (w!=v if name=='K5' else (v^w).bit_count()==1)) for v in range(n)}
    return N,sorted({tuple(sorted((v,w))) for v in N for w in N[v]})

def oriented_basis(v,N,s):
    cols=[]
    for K in P.allowed_k2_t(*s):
        x=P.intertwiner_tensor_cached(s,K).copy()
        for l,w in enumerate(N[v]):
            if w<v:x=P.apply_axis_np(x,l,P.epsilon_j(s[l]))
        cols.append(x.ravel())
    return np.stack(cols,axis=1) if cols else np.zeros((math.prod(k+1 for k in s),0),complex)

def calc(name,path,leg,mag_source=False):
    N,edges=graph(name);touch=sorted(set(path));source=path[0];m=len(touch);assert source==0 and leg in N[0]
    cycle=tuple(zip(path,path[1:]+path[:1]));order=[tuple(sorted(e)) for e in cycle];ins=(1,)*4;d=2**m
    B0={v:oriented_basis(v,N,ins) for v in touch}
    @ft.lru_cache(None)
    def local(v,ops,so,mu,when):
        t=B0[v];s=list(ins);out=[]
        for z in t.T:
            x=z.reshape((2,)*4)
            if v==0 and mu>=0 and when==0:
                l=N[v].index(leg);x=P.apply_axis_np(x,l,P.spin_mats_cached(s[l])[mu])
            ss=s.copy()
            for w,si,sf,i,j in ops:
                l=N[v].index(w);assert ss[l]==si
                # ops already carry matrix indices of the directed path. Reconstruct orientation.
                x=P.apply_axis_np(x,l,Hmat(v,w,si,sf,i,j));ss[l]=sf
            assert tuple(ss)==so
            if v==0 and mu>=0 and when==1:
                l=N[v].index(leg);x=P.apply_axis_np(x,l,P.spin_mats_cached(ss[l])[mu])
            out.append(x.ravel())
        M=np.stack(out,axis=1);B=oriented_basis(v,N,so)
        return M if mag_source and v==0 else B.conj().T@M
    # matrix indices encode original directed endpoints by the sign flag.
    # tuple w is a signed encoding: for reverse direction use -(w+1).
    # Instead use explicit (x,y) encoded via i,j swapping in local helper below.
    # Actual ops use neighbor w and direction bit stored in i>=2.
    def Hmat(v,w,si,sf,i,j):
        rev=i>=2;i=i%2
        x,y=(w,v) if rev else (v,w)
        L,R,_=P.hit_mats(si,sf,x,y,i,j)
        return L if v==min(x,y) else R
    out={};paths=0
    for sign,cy in [(1,tuple(path)),(-1,(path[0],)+tuple(reversed(path[1:])) )]:
        walk=tuple(zip(cy,cy[1:]+cy[:1]));eorder=[tuple(sorted(e)) for e in walk]
        for vals in it.product((0,2),repeat=len(walk)):
            dct=dict(zip(eorder,vals));key=tuple(dct.get(e,1) for e in edges)
            so={v:tuple(dct.get(tuple(sorted((v,w))),1) for w in N[v]) for v in touch}
            if any(not P.allowed_k2_t(*so[v]) for v in touch):continue
            amp=math.prod(math.sqrt(2/(sf+1)) if x<y else math.sqrt((sf+1)/2) for (x,y),sf in zip(walk,vals))
            for idx in it.product(range(2),repeat=len(walk)+1):
                i,j=idx[0],idx[-1]
                ops={v:[] for v in touch}
                for (x,y),sf,a,b in zip(walk,vals,idx,idx[1:]):
                    ops[x].append((y,1,sf,a,b));ops[y].append((x,1,sf,a+2,b))
                for mu,sig in enumerate(SIG):
                    coef=sign*amp*sig[i,j]/(2j)
                    if coef==0:continue
                    for when in (0,1):
                        M=coef*kron([local(v,tuple(ops[v]),so[v],mu if v==0 else -1,when) for v in touch]);paths+=1
                        if key in out:out[key]+=M
                        else:out[key]=M.copy()
    return out,paths,touch,N,edges

def run(name,path,leg):
    g,p,t,N,edges=calc(name,path,leg,False);m,_,_,_,_=calc(name,path,leg,True)
    leak=0.;err=0.
    for s,A in m.items():
        q=tuple(s[edges.index(tuple(sorted((0,w))))] for w in N[0]);B=oriented_basis(0,N,q);a=A.reshape(math.prod(k+1 for k in q),-1);r=B.conj().T@a
        leak+=float(np.linalg.norm(a-B@r)**2);err+=float(np.linalg.norm(r.reshape(g[s].shape)-g[s])**2)
    def grade(s):
        if name=='K5':return sum(s)%2
        return sum(k*((x&((1<<((x^y).bit_length()-1))-1)).bit_count()%2) for k,(x,y) in zip(s,edges))%2
    wrong=sum(float(np.linalg.norm(a)**2) for s,a in g.items() if grade(s)==grade((1,)*len(edges)))
    G=sum(a.conj().T@a for a in g.values());ev=np.linalg.eigvalsh(G)
    assert leak<1e-20 and err<1e-20 and wrong<1e-20 and ev[-1]>1e-6,(name,leak,err,wrong,ev[-1])
    return {'graph':name,'loop':path,'flux_leg':leg,'touched_nodes':t,'active_input_dimension':len(G),'spectator_dimension':2**(len(N)-len(t)),'output_blocks':len(g),'routes':p,'gram_trace':float(np.trace(G).real),'gram_eigenvalues':ev.tolist(),'source_Gauss_leakage':math.sqrt(leak),'source_projection_difference':math.sqrt(err),'wrong_grade_weight':wrong,'fixed_spin_compression_zero':(1,)*len(edges) not in g}
if __name__=='__main__':
    r={'scope':'Independent symmetric ordered curvature-flux candidate D=(Tr{h_loop-h_reverse,sigma dot J_leg})/(2i). Dimensionless, one loop, not a complete physical D or continuum HDA. Q4 loop is a declared candidate, not frozen production dynamics.','tests':[run('K5',(0,1,2),2),run('Q4',(0,1,3,2),2)]};(HERE/'flux_deformation_results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
