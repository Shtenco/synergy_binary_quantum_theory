#!/usr/bin/env python3
"""Exact finite anchor-specific Schur certificate reference implementation.

This is NOT an evaluation of the original BQG amplitudes. It accepts finite
real rational matrices, and checks the algebra used to avoid demanding
surjectivity of the whole residual output space. For production-scale BQG
use sparse/interval representations and verify residual compatibility.
"""
import argparse
import json
from pathlib import Path
import sympy as s


def exact_matrix(rows):
    if any(isinstance(v, (float, bool)) for row in rows for v in row):
        raise ValueError('Use integer entries or exact rational strings, not floats')
    return s.Matrix([[s.Rational(v) for v in row] for row in rows])


def zero(m):
    return m == s.zeros(*m.shape)


def check(bs, br, cs, cr):
    """Return minimum-norm anchored repair or exact left-null obstruction."""
    if bs.cols != br.cols or bs.rows != cs.rows or br.rows != cr.rows or cs.cols != cr.cols:
        raise ValueError('Incompatible dimensions')
    gs = bs * bs.T
    x0 = -bs.pinv() * cs
    e0 = bs * x0 + cs
    if not zero(e0):
        i = next(i for i in range(e0.cols) if not zero(e0[:, i]))
        z = e0[:, i]
        assert zero(bs.T * z) and (z.T * cs[:, i])[0] == (z.T * z)[0] > 0
        return {'status': 'infeasible_selected', 'anchor_column': i, 'dual': z}
    p = s.eye(bs.cols) - bs.pinv() * bs
    assert p.T == p and p*p == p and zero(bs*p)
    d = br*p
    f = cr + br*x0
    gd = d*d.T
    schur = br*br.T - br*bs.T*gs.pinv()*bs*br.T
    assert gd == schur
    y = -d.pinv()*f
    e = d*y + f
    if not zero(e):
        i = next(i for i in range(e.cols) if not zero(e[:, i]))
        z = e[:, i]
        assert zero(d.T*z) and (z.T*f[:, i])[0] == (z.T*z)[0] > 0
        return {'status':'infeasible_residual','anchor_column':i,'dual':z,'deflated_rhs_rank':f.rank(),'residual_rank':d.rank()}
    x = x0 + y
    assert zero(bs*x + cs) and zero(br*x + cr)
    assert zero(x0.T*y)
    energy = cs.T*gs.pinv()*cs + f.T*gd.pinv()*f
    assert x.T*x == energy
    assert x == -bs.col_join(br).pinv()*cs.col_join(cr)
    k = s.trace(energy)
    assert k >= 0
    return {'status':'feasible','anchor_columns':cs.cols,'deflated_rhs_rank':f.rank(),'residual_rank':d.rank(),'residual_rows':d.rows,'repair':x,'energy_gram':energy,'K_trace_upper':k,'projection_lower':1/(1+k)}


def stringify(x):
    if isinstance(x, s.MatrixBase):
        return [[str(v) for v in row] for row in x.tolist()]
    if isinstance(x, s.Basic):
        return str(x)
    raise TypeError(type(x))


def selftest():
    # A 2-row residual of rank 1 is enough for 2 compatible anchor RHS.
    bs=s.Matrix([[1,0,0]])
    br=s.Matrix([[2,1,0],[4,2,0]])
    cs=s.Matrix([[1,2]])
    cr=s.Matrix([[3,1],[6,2]])
    good=check(bs,br,cs,cr)
    assert good['status']=='feasible' and good['residual_rank']==1 and good['residual_rows']==2
    bad=check(bs,br,cs,s.Matrix([[3,1],[7,2]]))
    assert bad['status']=='infeasible_residual'
    bad_s=check(s.zeros(1,3),br,cs,cr)
    assert bad_s['status']=='infeasible_selected'
    # Test the orthogonal-minimum energy identity on finite mixed blocks.
    rng=__import__('random').Random(20261215)
    for _ in range(24):
        b=s.Matrix(5,7,[rng.randint(-3,3) for _ in range(35)])
        w=s.Matrix(7,3,[rng.randint(-2,2) for _ in range(21)])
        c=-b*w
        result=check(b[:2,:],b[2:,:],c[:2,:],c[2:,:])
        assert result['status']=='feasible'
    # Compact diagonal counterexample: exact finite norm growth and projector.
    tail=[]
    for n in (1,2,4,8,16,32,64):
        diag=s.diag(*(s.Rational(1,i) for i in range(1,n+1)))
        c=s.Matrix([s.Rational(1,i) for i in range(1,n+1)])
        x=-diag.inv()*c
        k=(x.T*x)[0]
        assert k==n
        tail.append({'N':n,'K_N':k,'anchor_projection':1/(1+k)})
    return {'scope':'synthetic exact-rational checks only; no original BQG amplitude recomputation','passed':34,'compatible_singular_residual':good,'incompatible_residual':bad,'incompatible_selected':bad_s,'compact_tail_counterexample':tail}


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,help='JSON with B_S, B_R, C_S, C_R as integer/rational matrices')
    p.add_argument('--output',type=Path)
    args=p.parse_args()
    if args.input:
        j=json.loads(args.input.read_text())
        result=check(*(exact_matrix(j[k]) for k in ('B_S','B_R','C_S','C_R')))
    else:
        result=selftest()
    out=json.dumps(result,default=stringify,indent=2)
    if args.output: args.output.write_text(out+'\n')
    print(out)

if __name__=='__main__':main()
