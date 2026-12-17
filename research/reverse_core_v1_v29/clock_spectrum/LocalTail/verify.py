from fractions import Fraction as F
from math import isqrt
def T(n):
    return F(20*10**9,n-1)*F(n+17,n-1)**8*F(n-1,n-3)**2
def check(n,t):
    r=n//2
    # q^2-1 <= 1/(2*t*T); round q down
    d=10**20
    q=F(isqrt(int(d*d*(1+1/(2*t*T(r-3))))),d)
    assert q>1 and t*T(r-3)*(q*q-1)<=F(1,2)
    # ln(10)<2.303 by Taylor lower bound on exp
    from math import factorial
    c=F(2303,1000)
    assert sum(c**j/factorial(j) for j in range(18))>10
    numer=4*(t*T(n))**2
    h=0
    while numer>=10**h:h+=1
    power=h-int(4*(n-1-r)*(q-1)/(q+1)/c)
    print(n,t,'q',float(q),'old',float(t*T(n)),'bound < 10^',power)
for n in (512,1024,2048,4096,8192,16384,32768,65536):
    check(n,F(n*isqrt(n),20*10**9))
for n in (1000000,2000000,4000000):
    check(n,F(1))
for n in (2**18,2**20,2**24,2**30):
    check(n,F(n*isqrt(n),20*10**9))
