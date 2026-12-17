"""Rational verification of the uniform truncation budget and scalar controls."""
from fractions import Fraction as F
from math import factorial
N=2**20
L=N//2-3
T=F(20*10**9,L-1)*F(L+17,L-1)**8*F(L-1,L-3)**2
q=F(10001,10000)
assert T<45000 and T*(q*q-1)/20<F(1,2)
assert 4*(T/20)**2 < 10**8
c=F(2303,1000)
assert sum(c**i/factorial(i) for i in range(18))>10
assert 4*(N//2-1)*(q-1)/(q+1)>45*c
print('T upper 45000, decay >45 decimal orders at j=0')
total=F(1,10**37)/(1-F(1,10**45))
assert total<2*F(1,10**37)
print('sum epsilon < 2e-37')
for i in range(10001):
 x=F(1,4)+F(3*i,40000)
 d=1/(1+x)-1/(1+4*x)
 assert d-F(3,10)==3*(4*x-1)*(1-x)/(10*(1+x)*(1+4*x))>=0
print('10001 rational band controls')
for mass in [F(0),F(1,3),F(1)]:
 def f(j):return mass+(1-mass)/(1+4**j)
 p=F(1)
 for j in range(100):
  p*=1-(f(j)-f(j+1))/f(j)
  assert p==f(j+1)/f(0)
 assert abs(p-mass/f(0))<F(1,10**55)
print('3 scalar product controls; no Q4 spectral data inferred')
