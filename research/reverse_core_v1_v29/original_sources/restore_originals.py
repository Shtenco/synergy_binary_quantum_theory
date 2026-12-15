#!/usr/bin/env python3
"""Extract the unchanged V1-V29 payload without executing the monolith."""
import argparse, ast, base64, hashlib, json, zlib
from pathlib import Path, PurePosixPath
p=argparse.ArgumentParser()
p.add_argument("monolith",type=Path)
p.add_argument("destination",type=Path)
a=p.parse_args()
tree=ast.parse(a.monolith.read_text(encoding="utf-8"))
nodes=[n for n in tree.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=="ARCHIVE_PAYLOAD" for t in n.targets)]
assert len(nodes)==1
data=json.loads(zlib.decompress(base64.b85decode(ast.literal_eval(nodes[0].value))))
blobs={h:base64.b64decode(v) for h,v in data["blobs"].items()}
for h,v in blobs.items():
    assert hashlib.sha256(v).hexdigest()==h,h
root=a.destination.resolve()
for name,h in data["paths"].items():
    q=PurePosixPath(name)
    if q.is_absolute() or ".." in q.parts: raise ValueError(name)
    dst=(root/Path(*q.parts)).resolve()
    if not dst.is_relative_to(root): raise ValueError(name)
    dst.parent.mkdir(parents=True,exist_ok=True)
    if dst.exists() and dst.read_bytes()!=blobs[h]: raise FileExistsError(dst)
    dst.write_bytes(blobs[h])
print("SHA256",len(blobs),"paths",len(data["paths"]))
