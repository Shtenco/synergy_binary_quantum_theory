#!/usr/bin/env python3
"""Complete selected remaining V28 ranked orbits without altering V28/V29 archives."""
import sys,json,concurrent.futures as cf
from pathlib import Path
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'bqg_v28'));import expand as X
X.HERE=HERE/'extension';X.HERE.mkdir(exist_ok=True)
for p in (ROOT/'bqg_v29/extension').glob('orbit_*'):
    q=X.HERE/p.name
    if not q.exists():q.symlink_to(p.resolve())
rows=json.loads((ROOT/'bqg_v28/candidate_ranking.json').read_text())['candidates']
if __name__=='__main__':
    inds=list(map(int,sys.argv[1:])) or list(range(len(rows)))
    todo=[rows[i] for i in inds if not (X.HERE/('orbit_'+''.join(map(str,rows[i]['spins2']))+'.json')).exists()]
    print('remaining',len(todo),flush=True)
    if todo:
        with cf.ProcessPoolExecutor(max_workers=min(3,len(todo))) as pool:list(pool.map(X.calc_orbit,todo))
