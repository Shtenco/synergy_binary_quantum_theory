import base64,gzip,json
from pathlib import Path
data=json.loads(gzip.decompress(base64.b64decode(b''.join(Path(__file__).with_name(f'scans.{i}').read_bytes() for i in (1,2,3)))))
assert len(data)==16
for k,v in data.items():
    assert json.loads(Path(f'scan{k}.json').read_bytes())==v
print('all',len(data),'tables match,',sum(map(len,data.values())),'candidates')
