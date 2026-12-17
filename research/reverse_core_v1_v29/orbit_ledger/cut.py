from frontier94 import *
import certify_unique as C
q=(4,8)
def face(j):return tuple(j if k in f.QS[q] else 1 for k in range(32))
for j in (5,):
 M=C.block(face(j),face(j+1),q)
 print(json.dumps([list(M.shape),[[i,str(x.l),str(x.h)] for i,x in enumerate(M.flat) if x.l or x.h]],separators=(',',':')))
