#!/usr/bin/env python3
"""Exact rational arithmetic of the OMEGA IV analytic bounds.
Assumes original V27 word estimate and final bandwidth two.
The selected Gram bound must come from interval certificates, not this script.
"""
from fractions import Fraction as F
C=10**9
def tail(L):
    assert L>=4
    m=L-1
    return F(20*C,m)*F(m+18,m)**8*F(m,m-2)**2
for L in (54,100,1000,10000,1000000):
    old=F(15392000000000,L-18)
    t=tail(L)
    assert t<old
    print(L, str(t), float(t), float(old/t))
g=F(93,10**15)
u=16*C*C*19**15*(F(1,2**4)+F(1,3**4))
k=u/g
G=1/(1+k)
assert G>F(51155,10**55) and G<F(51156,10**55)
print('selected Gram lower',g,'anchor upper',u,'K upper',k,'G selected lower',G,float(G))
print('No full kernel lower bound asserted.')
