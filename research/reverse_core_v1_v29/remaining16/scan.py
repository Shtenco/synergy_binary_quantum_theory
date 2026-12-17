from graph import *
def run(i):
 h=[]
 for x in sorted(set(f.outputs(reps[i],ops))-{(1,)*32}):
    a=sorted(j for j,v,t in set(hits(x)))
    if a.count(i)>1 or set(a)&set(plan['protected']):continue
    h.append([f.key(x),a])
 Path('scan%d.json'%i).write_text(json.dumps(h))
 print(i,len(h),flush=True)
if __name__=='__main__':
 import multiprocessing as mp
 with mp.Pool(5) as pool:pool.map(run,[98]+sorted(pending-{98}))
