"""Exact integer joint residual check from outward V12 enclosures."""
from support import *
D=1<<50
def pack(a):
    # Round centres to D and include conversion loss in each radius.
    out=[]
    for x,y in zip(a.c.flat,a.r.flat):
        v=D*Fraction(float(x))
        k=round(v)
        out.append([k,math.ceil(abs(k-v)+D*Fraction(float(y)))])
    return out
def build():
    data={}
    for i in (21,72):
        for j in ('f','b'):
            w=str(i)+j
            with np.load('L'+w+'.npz') as a:
                assert a['c'].shape==a['r'].shape==(16,16)
                data[w]=pack(I.B(a['c'],a['r']))
    return data
def euclidean(x,t,face,u):
    M=I.C.block(x,t,face)
    X=np.array([[int(a.l+a.h)//2 for a in row] for row in M],object)
    R=np.array([[int(a.h) for a in row] for row in M],object)-X
    return [lift(A,x,t,face,list(u)) for A in (X,R)]
def norm(A):return max(map(sum,abs(A)))
def run(data):
    verify()
    def get(k):
        a=np.array(data[k],object)
        assert a.shape==(256,2) and all(type(v)==int for v in a.flat) and min(a[:,1])>=0
        return [v.reshape(16,16) for v in a.T]
    blocks=[]
    den=9*(1<<112)
    for i in (21,72):
        X,R=euclidean(e,reps[i],q,union)
        F,L=get(str(i)+'f')
        B,H=get(str(i)+'b')
        assert X.shape==R.shape==(16,16)
        blocks.append((np.hstack([9*X,(F-B.T)*(16<<62)]),np.hstack([9*R,(L+H.T)*(16<<62)])))
    A,W=(np.vstack(a) for a in zip(*blocks))
    from schur import enclose
    saved=None if "--export" in sys.argv else json.loads(Path(__file__).with_name("schur.json").read_bytes())
    result=enclose(A,W,den,saved)
    if "--export" in sys.argv:Path("schur.json").write_text(json.dumps(result,separators=(",",":"))+"\n")
    else:assert saved==result
    scale=1<<56
    Y=np.array([[round(float(v)*scale) for v in row] for row in np.linalg.inv(A.astype(float)/den)],object)
    defect=Fraction(norm(abs(den*scale*np.eye(32,dtype=object)-Y@A)+abs(Y)@W),den*scale)
    assert defect<1
    inv=Fraction(norm(Y),scale)/(1-defect)
    assert defect<Fraction(14,10**9) and inv<44
    print('joint inverse defect',float(defect),'inverse infinity upper',float(inv))
    # E72 invertible implies the 16-dimensional Schur residual is invertible.
    E72,R72=euclidean(e,reps[72],q,union)
    _,b72,_=certify([(E72,R72,1)])
    print('E72 Gram lower',float(b72))
    Z,L=euclidean(z,reps[104],(1,2),(0,1,2,3))
    assert Z.shape==(16,24)
    _,b,_=certify([(Z,L,max(z)**13*max(reps[104])**4)])
    print('104 weighted Gram lower',float(b))
    # Euclidean norm <= sqrt(32) times inverse infinity norm.
    # Coarse integer factors for V28 inverse weights and 96 row labels.
    cost=10*6*4*4**7*math.ceil(inv)
    M=60*10**9*19**8
    for i in [104]+tail:
        if i!=104:b=gram(plan['stages'][order[i]-1])[1]
        beta=math.isqrt(b.denominator//b.numerator)+1
        cost*=1+beta*M
    assert cost<10**138
    print('weighted section norm < 10^'+str(len(str(cost))))
if __name__=='__main__':
    packet=Path(__file__).with_name('raw.json')
    if '--export' in sys.argv:
        data=build()
        run(data)
        Path('raw.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
    else:run(json.loads(packet.read_bytes()))
