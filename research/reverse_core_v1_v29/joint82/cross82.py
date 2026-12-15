#!/usr/bin/env python3
"""Actual cross-amplitude audit on a previously certified orbit. Complete
root-0 E sum, with all input group images and no possible KKV contribution.
No assertion of cancellation on the other closed rows."""
import joint82 as J
from joint82 import P,C,ep,K,G,F,np,math,json,HERE,OMEGA
import argparse,time

def main(cid,rid):
    start=time.monotonic();front=json.loads((OMEGA/'FRONTIER_REBUILT.json').read_text())['rows'];req=json.loads((OMEGA/'ORBIT82_AMPLITUDE_REQUESTS.json').read_text());c=next(x for x in req['source_classes'] if x['source_orbit_id']==cid);s=tuple(map(int,c['global_representative']));t=tuple(map(int,front[rid]['target']));ds=J.dims(s);dt=J.dims(t);assert rid in c['selected_neighbors']
    im={P.image(s,inv) for _,g,sg,inv in G};es=im&{x for op in P.E for x in P.outputs(t,op)};ks=im&{x for op in P.K_WORDS for x in P.outputs(t,op)};assert es and not ks
    terms=[(g,inv) for _,g,sg,inv in G if P.image(s,inv) in es];stab=[g for _,g,sg,inv in G if P.image(s,inv)==s];assert len(terms)==len(es)*len(stab)
    with np.load(HERE/f'E{cid}_128.npz',allow_pickle=False) as z:cols=z['cols']
    rows=np.arange(math.prod(dt));rcoords=J.digits(rows,dt);ccoords=J.digits(cols,ds);R=K.zeros(len(rows),len(cols));blocks={};orth=0;reg=0
    for g,inv in terms:
        x=P.image(s,inv)
        if x not in blocks:
            q=ep.q_for(x,t);B=C.block(x,t,q);num,act=ep.block(x,t,q);err=float(np.linalg.norm(np.vectorize(lambda z:z.mid())(B)-num.imag));assert err<1e-9;reg=max(reg,err);blocks[x]=(K.fromI(B),act)
        U,active=blocks[x];ms=P.maps(s,g);oldactive=tuple(g.index(v) for v in active)
        for m in ms:
            check=m.T@m-K.eye(m.c.shape[1]);assert np.all(abs(check.c)<=check.r);orth+=1
        U=U@K.kron([ms[v] for v in oldactive]);ri=J.flatten(rcoords[:,active],tuple(dt[v] for v in active));ci=J.flatten(ccoords[:,oldactive],tuple(ds[v] for v in oldactive));Z=K.B(U.c[ri[:,None],ci[None,:]],U.r[ri[:,None],ci[None,:]])
        for v in range(16):
            if v in oldactive:continue
            m=ms[v];rr=rcoords[:,g[v]];cc=ccoords[:,v];Z=Z.mul(K.B(m.c[rr[:,None],cc[None,:]],m.r[rr[:,None],cc[None,:]]))
        R=R+Z.mul(P.phase(s,g))
    R=R.mul(F(1,384));b=np.abs(R.c)-R.r;k=np.unravel_index(np.argmax(b),b.shape);lower=abs(F(float(R.c[k])))-F(float(R.r[k]));assert lower>0
    cert,B,Y,D=P.rankcert(R)
    np.savez_compressed(HERE/f'CROSS_{cid}_{rid}.npz',center=R.c,radius=R.r,rows=rows,cols=cols)
    out=dict(scope=__doc__,source=cid,target_orbit=rid,target=front[rid]['target'],source_preimages=len(es),kkv_preimages=0,group_terms=len(terms),orthogonality_checks=orth,shape=R.c.shape,target_row=int(k[0]),source_column=int(cols[k[1]]),witness_center=float(R.c[k]),witness_radius=float(R.r[k]),witness_lower_exact=str(lower),witness_lower=float(lower),nonzero_entries=int(np.sum(b>0)),rank_lower=cert['rank_lower'],rank_certificate=cert,max_numeric_regression=reg,seconds=time.monotonic()-start)
    (HERE/f'CROSS_{cid}_{rid}.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if k!='rank_certificate'},flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('cid',type=int);p.add_argument('rid',type=int);a=p.parse_args();main(a.cid,a.rid)
