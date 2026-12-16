from stack import *
def upper(z):
    # spectral norm via ||(ZZ*)^8||_infty and an outward dyadic root
    h=z@z.T
    for _ in range(3):h=h@h
    q=F(h.normbound())
    m=math.ceil(float(q)**(1/16)*2**48)
    while F(m,2**48)**16<q:m+=max(1,m>>50)
    return F(m,2**48)
def check(name,z):
    from scipy.linalg import qr
    sv=np.linalg.svd(z.c,compute_uv=False)
    n=z.c.shape[1]
    piv=qr(z.c,pivoting=True,mode='economic')[2]
    for r in range(int(sum(sv>1e-10)),0,-1):
        x=z[:,piv[:r]]
        Y=I.B(np.linalg.pinv(x.c))
        err=upper(I.eye(r)-Y@x)
        if err<1:
            bound=(1-err)/upper(Y)
            return dict(test=name,shape=list(z.c.shape),rank_at_least=r,columns=list(map(int,piv[:r])),
                        defect=float(err),sigma_exact_lower=str(bound),sigma_lower=float(bound),numeric_min=float(sv[-1]))
    raise ArithmeticError(name)
a=stack('anchorE',1,2)
b=stack('face4',4,2)
tests=[check('98: anchor,4',I.bmat([[a,b]]))]
# Second face (4,1), expressed in the frame of (4,8).
# Only the two common spins at vertices 0 and 4 require recoupling.
g=lambda v:(v&6)|((v&1)<<3)|((v&8)>>3)
U=enclose(sp.kronecker_product(*[rec((1,)*32,g,v) for v in [0,4]]))
perm=np.arange(64).reshape(4,4,4).transpose(0,2,1).ravel()
def pair(a,b):
    A=a.kron(I.eye(4))
    B=b.kron(I.eye(4))
    C=(A@U.T.kron(I.eye(16)))[:,perm]
    O=I.zeros(*B.c.shape)
    return I.bmat([[A,B,O],[C,O,B]])
tests.append(check('98: adjacent faces',pair(a,b)))
assert tests[1]['rank_at_least']==192
assert F(tests[1]['sigma_exact_lower'])>F(773,100000)
# Unweighted pair incidence on Q4.
faces={frozenset([v,v^i,v^j,v^i^j]) for v in range(16) for i,j in it.combinations(AX,2)}
assert len(faces)==24 and all(sum(len(x&y)==2 for y in faces)==8 for x in faces)
degree_factor=F(24,2)
anchor_sq=degree_factor*F(773,100000)**2/16
# Only shells 0..4 enter #98.
other_norm_sq=sum(F(10**18*(m+18)**15,max(1,m)**13) for m in range(5))
assert anchor_sq/other_norm_sq>F(1,10**43)
e=stack('cross',4,3)
# Hermitian B/i is real skew under reversal, prior to root translation.
d=I.bmat([[transport(3,h)@(-block('face3').T)@transport(1,h).T] for h in nodes])
tests.append(check('104: anchor,4',I.bmat([[d,e]])))
if (root/'face5.json').exists():
    f=stack('face5',5,3)
    tests.extend([check('104: anchor,5',I.bmat([[d,f]])),
                  check('104: 4,5',I.bmat([[e,f]])),
                  check('104: anchor,4,5',I.bmat([[d,e,f]]))])
    w4=F(1,4**6*2)
    w5=I.scalar(I.C.I(F(1,5**13)).sqrt())
    Z=I.zeros(64,16)
    weighted=I.bmat([[b.mul(w4).mul(F(1,4)),Z],
                     [e.mul(w4).mul(F(1,9)),f.mul(w5).mul(F(1,9))]])
    tests.append(check('98+104: weighted 4,5',weighted))
    assert tests[-1]['rank_at_least']==32
    tests[-1]['cost_ceiling']=math.ceil(F(tests[-1]['sigma_exact_lower'])**-2)
    full=I.bmat([[a,b,Z],[d,e,f]])
    tests.append(check('98+104: anchor,4,5',full))
    tests.append(check('104: adjacent faces, anchor,4,5',pair(d,I.bmat([[e,f]]))))
