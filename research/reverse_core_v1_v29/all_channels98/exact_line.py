"""Determine exact character of the compensated kernel line by certified
cofactor signs, using the exact auxiliary parity and proportionality proof."""
from partial_joint import *
def det_interval(X,R):
    lo=hi=0
    for p in it.permutations(range(3)):
        a=b=1
        for i,j in enumerate(p):
            l,h=int(X[i,j]-R[i,j]),int(X[i,j]+R[i,j])
            vals=(a*l,a*h,b*l,b*h);a,b=min(vals),max(vals)
        if sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))%2:a,b=-b,-a
        lo+=a;hi+=b
    return lo,hi
def phase(g,t,j,p):
    q=1
    for face in ((1,2),(4,8)):
        if g[face[0]]>g[face[1]]:q*=(-1)**(t[f.edge(0,face[0])]-j)
    for v,k in zip(remote,p):
        n=N[v];leg=[f.edge(v,w) for w in n]
        inside=[i for i,e in enumerate(leg) if e in A+B]
        rest=[i for i in range(4) if i not in inside]
        if g[n[inside[0]]]>g[n[inside[1]]]:q*=(-1)**(t[leg[inside[0]]]-k)
        if g[n[rest[0]]]>g[n[rest[1]]]:q*=(-1)**(1-k)
    return q
def main():
    # This certificate reuses the exact parity proof and the rank-six proof.
    j=json.loads(Path('all98/partial_joint.json').read_bytes())
    assert all(x['rank']==6 for x in j['ranks'])
    A1,L=E((2,3),(1,3));A2,R=E((2,3),(2,2))
    swap=patterns[:,[3,4,5,0,1,2]]@np.array([32,16,8,4,2,1])
    output=[]
    for o in j['orbits']:
        p=o['pattern'];h=int(''.join(map(str,p)),2);s=swap[h]
        def m(X,Y):
            return np.array([[*X[h,1,[0,2]],0,0],[0,0,*X[s,1,[0,2]]],[*Y[h,1,[0,2]],*Y[s,1,[0,2]]]],object)
        X,rad=m(A1,A2),m(L,R)
        cof=[]
        for c in range(4):
            cols=[i for i in range(4) if i!=c]
            a,b=det_interval(X[:,cols],rad[:,cols]);cof.append((a,b) if c%2==0 else (-b,-a))
        signs=[1 if a>0 else -1 if b<0 else 0 for a,b in cof]
        assert any(signs)
        # Full source rank: the cofactor vector is an exact nonzero member
        # of E auxiliary kernel. E odd columns have independent rows by
        # nonzero E odd entries (verified separately below).
        assert abs(A1[h,0,1])>L[h,0,1] and abs(A1[s,0,1])>L[s,0,1]
        def pull(g):return tuple(p[remote.index(g[v])] for v in remote)
        st=[(g,sg,tr) for g,sg,tr in H if pull(g)==tuple(p)]
        chars=[];num=0
        for g,sg,tr in st:
            exch=int({g[1],g[2]}=={4,8})
            eig=set()
            for i,s0 in enumerate(signs):
                if not s0:continue
                f0,k=divmod(i,2);z=(f0^exch)*2+k
                if signs[z]:eig.add(phase(g,state(*( (2,3) if f0==0 else (3,2))),2*k,p)*s0*signs[z])
            assert len(eig)==1,eig
            ch=int(eig.pop());chars.append([g,sg,tr,ch])
            num+=tr*ch
        assert num%len(st)==0
        dim=num//len(st);assert dim>=o['lower']
        output.append(dict(pattern=p,signs=signs,characters=chars,lower=o['lower'],exact=dim))
    total=sum(x['exact'] for x in output)
    print('exact gain',total,'previous lower',j['gain'],'combined',416760+total,flush=True)
    Path('all98/exact_line.json').write_text(json.dumps(dict(orbits=output,gain=total,combined=416760+total),default=int,indent=2)+'\n')
if __name__=='__main__':main()
