"""Independent floating-point regression only. Not part of the interval proof."""
from certificate import *
data=json.loads(Path(__file__).with_name('raw.json').read_bytes())
for i in (21,72):
    for tag,a,b in [('f',s,reps[i]),('b',reps[i],s)]:
        raw=I.N.raw(a,b,q,r,union)[0]
        key=str(i)+tag
        c=np.array(data[key])[:,0].reshape(16,16)/D
        error=np.max(abs(raw-c))
        print(key,error,flush=True)
        assert error<1e-10
