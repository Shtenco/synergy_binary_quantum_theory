"""Reverse V18 only: regenerate microscopic kernel and its projected route defect."""
import importlib.util, sys, tempfile, pathlib, hashlib, json, itertools
from collections import Counter
import sympy as S
import numpy as np

def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

def verify(monolith):
    src = load(monolith, 'bqg_monolith')
    data = src.payload()
    key = 'V18/bqg_reverse_v18/micro_inverse.py'
    source = src.original_bytes(data, key)
    sha = hashlib.sha256(source).hexdigest()
    assert sha == '864c43c6e0499b2a0b603c93f51dca887822a05464558220679403b751825451'
    with tempfile.TemporaryDirectory() as temp:
        path = pathlib.Path(temp) / 'micro_inverse.py'
        path.write_bytes(source)
        m = load(path, 'original_v18')
        raw, paths = m.build_raw()
    assert paths == 30720 and len(m.G) == 140
    sym = raw + raw.transpose(0,2,1)
    K = S.Matrix(sym.reshape(700,140).tolist())
    null = K.nullspace()
    assert len(null) == 3
    u = next(v/v[4] for v in null if v[4] != 0)
    assert all(v.is_Integer for v in u) and K*u == S.zeros(700,1)
    support = [i for i in range(140) if u[i] != 0]
    assert len(support) == 22
    weights = {i:S.Integer(int(m.G[i]))*u[i]**2 for i in support}
    norm = sum(weights.values())
    assert norm == 464
    groups = Counter()
    rows = []
    for mask,(neigh,deg,ds,ix,dim) in m.mask_meta.items():
        if ix not in weights: continue
        assert dim == 1 and all(d in (0,2) for d in deg)
        q = S.zeros(3)
        for v in m.V:
            legs = m.NEIG[v][:3]
            for a,b in itertools.product(range(3), repeat=2):
                if legs[a] in neigh[v] and legs[b] in neigh[v]:
                    q[a,b] += 1 if a == b else -1
        a,b,c = map(int,(q[0,0],q[1,1],q[0,0]+q[1,1]+2*q[0,1]))
        groups[a,b,c] += int(weights[ix])
        residual = S.Rational(3,320)*(a-b-S.sqrt(c)*(S.sqrt(a)-S.sqrt(b)))
        rows.append((ix,mask,int(weights[ix]),a,b,c,residual))
    assert len(rows) == 22 and sum(groups.values()) == 464
    mean = S.simplify(sum(w*r for _,_,w,_,_,_,r in rows)/norm)
    mean_expected = (81-21*S.sqrt(2)-21*S.sqrt(3)-6*S.sqrt(6))/9280
    assert S.simplify(mean-mean_expected) == 0
    norm2 = S.simplify(sum(w*r*r for _,_,w,_,_,_,r in rows)/norm)
    assert S.simplify(norm2-(1539-153*S.sqrt(2)-297*S.sqrt(3)-315*S.sqrt(6))/1484800)==0
    upper = {d:S.Rational(n,10**6) for d,n in [(2,1414214),(3,1732051),(6,2449490)]}
    assert all(x*x>d for d,x in upper.items())
    lower=(81-21*upper[2]-21*upper[3]-6*upper[6])/9280
    assert lower>S.Rational(24,10**6)
    return dict(scope='Original V18 finite route extension; not full BQG',source_sha256=sha,
                kernel_dimension=len(null),rows_checked=700,color_paths=paths,support_count=len(rows),norm_squared=int(norm),
                grouped_weights=[[*k,w] for k,w in sorted(groups.items())],
                support_rows=[list(row[:-1])+[str(row[-1])] for row in rows],
                mean_exact=str(mean),mean_approx=float(mean),mean_rational_lower=str(lower),
                norm_squared_exact=str(norm2),norm_approx=float(S.sqrt(norm2)),
                leakage_approx=float(S.sqrt(norm2-mean**2)))

if __name__ == '__main__':
    result=verify(sys.argv[1]); print(json.dumps(result,indent=2))
    if len(sys.argv)>2: pathlib.Path(sys.argv[2]).write_text(json.dumps(result,indent=2)+'\n')
