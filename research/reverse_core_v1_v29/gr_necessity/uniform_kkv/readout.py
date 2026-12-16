"""Exact spectral readout algebra in V29's 32 labels. Outside label denotes T minus ran F."""
import sympy as s
I=s.eye(33)
u=s.Matrix([1]*32+[0])/s.sqrt(32)
A=u*u.T
T=I-A
g=A+s.Rational(23,16)*T
S=s.diag(*([1,-1]*16+[0]))
clock=S**2
plus,minus=(clock+S)/2,(clock-S)/2
zero=I-clock
def luk(projs):
    return sum([P*g*P for P in projs],s.zeros(33))
for P in [zero,plus,minus,clock]:assert P*P==P
assert zero*g*zero==s.Rational(23,16)*zero
assert luk([clock])==s.Rational(23,16)*clock-s.Rational(7,16)*A
assert luk([plus,minus])==s.Rational(23,16)*clock-s.Rational(7,32)*(A+S*A*S)
labels=[I[:,j]*I[:,j].T for j in range(32)]
assert luk(labels)==s.Rational(729,512)*clock
assert S*A*S!=A
assert clock*A==A*clock and S*A!=A*S
assert s.Rational(23,16)-s.Rational(729,512)==s.Rational(7,512)
assert 243-190==53 and 16512-2*2864-2621==8163
print('Exact label identities PASS: coarse, signed and joint clocks. Joint conditional flux = 729/512.')
