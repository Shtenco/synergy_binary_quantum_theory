import math,json
c=299792458
h=6.62607015e-34
hb=h/(2*math.pi)
G=6.67430e-11
e=1.602176634e-19
ep=math.sqrt(hb*c**5/G)/e
a=-1/(45*ep**2)
def compare(b):
    return dict(bound_eV_minus2=b, ratio=abs(a)/b, orders=math.log10(b/abs(a)), length_m=hb*c/e*math.sqrt(45*b), verdict="not excluded; non-discriminating" if abs(a)<=b else "excluded under adopted bound")
print(json.dumps(dict(Planck_energy_eV=ep,A4_eV_minus2=a,uncertainty=abs(a)*0.00015/6.67430,nominal=compare(3000),caption_sensitivity=compare(7400)),indent=2))
