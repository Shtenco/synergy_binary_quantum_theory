"""Check that removing the second source destroys the rank certificate."""
from certificate import *
data=json.loads(Path(__file__).with_name('raw.json').read_bytes())
assert sorted(data)==['21b','21f','72b','72f']
for k in data:data[k]=[[0,0]]*256
try:
    run(data)
except np.linalg.LinAlgError:
    print("Singular residual rejected")
else:
    raise AssertionError("Expected a singular Schur centre")
