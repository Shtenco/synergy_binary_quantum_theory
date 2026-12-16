import sys
sys.path.insert(0,sys.argv[1])
import interval_b as I,parallel_B as N, numpy as np
from fractions import Fraction as F
j=int(sys.argv[2])
q=(4,8)
def sector(j):return tuple(j if k in N.ed(q) else 1 for k in range(32))
s,t=sector(j),sector(j-2)
if sys.argv[3]=='r':s,t=t,s
z=I.raw(s,t,q,q,N.nodes(q))
np.savez(str(j)+sys.argv[3]+'.npz',c=z.c,r=z.r)
