"""V29. Exact bounds, using the original interval witness and support audit."""
import os, runpy
from pathlib import Path
from fractions import Fraction as F
from math import factorial
assert __debug__
os.chdir(Path(__file__).resolve().parent/'GramBound')
b=runpy.run_path('bound.py')
u,A=b['u'],b['a2']
q=F(100025,100000)
r=2**19
L=r-3
T=F(20*10**9,L-1)*F(L+17,L-1)**8*F(L-1,L-3)**2
assert T<38200 and F(38200,20)*(q*q-1)<F(24,25)
assert (25*1910)**2<10**10
c=F(2303,1000)
assert sum(c**i/factorial(i) for i in range(18))>10
assert 4*(r-1)*(q-1)/(q+1)>113*c
a=F(A,400)
assert 1+a<2*10**37
err=F(2,10**66)
assert err*(1+F(4,10**113))/(1-F(4,10**113))<F(21,10**67)
bottom=3*u/800/((1+a)*(1+4*a))
top=3/(4*(1+4*a))-err
print('loss lower coefficient',float(bottom),'upper margin',float(top))
assert bottom>F(1,10**91) and top>F(1,10**38)
print('sum of absolute differences of relative losses < 2.1e-66')
