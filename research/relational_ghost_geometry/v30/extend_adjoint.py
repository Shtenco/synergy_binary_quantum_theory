#!/usr/bin/env python3
"""Extend V29 complete finite-preimage tests using newly ranked output orbits."""
import sys,json,concurrent.futures as cf
from pathlib import Path
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'bqg_v29'));import adjoint_test as T
T.HERE=HERE
for p in (ROOT/'bqg_v29').glob('adj_*'):
    q=HERE/p.name
    if not q.exists():q.symlink_to(p.resolve())
rows=json.loads((HERE/'adjoint_candidates.json').read_text())
if __name__=='__main__':
    if sys.argv[1]=='assemble':T.assemble()
    else:
        qs=[tuple(rows[int(i)]['spins2']) for i in sys.argv[1:]]
        todo=[q for q in qs if not (HERE/('adj_'+''.join(map(str,q))+'.json')).exists()]
        if todo:
            with cf.ProcessPoolExecutor(max_workers=min(3,len(todo))) as pool:list(pool.map(T.compute,todo))
