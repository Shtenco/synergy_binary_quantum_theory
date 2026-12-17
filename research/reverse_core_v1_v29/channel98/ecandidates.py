from trial import *
from repeat import db
goals={7,47,96,97}
allrows=old|goals|{21,98}
def run(i):
 t=reps[i];data=[]
 for q0 in f.QS:
    for s0 in sorted(set(f.outputs(t,[f.EOP[q0]]))):
        if s0==(1,)*32:continue
        H=set(hits(s0))
        if {(v,y) for j,v,y in H if j==i}!={(0,t)}:continue
        h=sorted({j for j,v,y in H if j!=i}&allrows)
        data.append([f.key(s0),q0,h])
 return i,data
if __name__=='__main__':
 import multiprocessing as mp
 with mp.Pool(5) as p:
    data=dict(p.imap_unordered(run,allrows-set(plan['protected'])))
 Path('follow/ecandidates.json').write_text(json.dumps(data,separators=(',',':')))
 print(sum(map(len,data.values())),flush=True)
