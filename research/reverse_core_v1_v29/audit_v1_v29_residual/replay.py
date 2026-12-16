"""Replay restored scripts on disposable copies. Never run on untrusted input."""
import os,sys,shutil,tempfile,subprocess,hashlib,json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
root=Path(sys.argv[1]).resolve()
import ast,base64,zlib,zipfile,io
tree=ast.parse(Path(sys.argv[2]).read_text())
payload=json.loads(zlib.decompress(base64.b85decode(ast.literal_eval(next(n.value for n in tree.body if isinstance(n,ast.Assign) and getattr(n.targets[0],'id','')=='ARCHIVE_PAYLOAD')))))
archives={}
for name,h in payload['recent_zips'].items():
    data=base64.b64decode(payload['blobs'][h])
    assert hashlib.sha256(data).hexdigest()==h and Path(name).name==name
    archives[name]=data
def repack(dst):
    for d in sorted(dst.rglob('*.zip'),key=lambda x:-len(x.parts)):
        if d.is_dir():
            b=io.BytesIO()
            with zipfile.ZipFile(b,'w',zipfile.ZIP_DEFLATED) as z:
                # New packing manifest for V16. It does not authenticate historical ZIP bytes.
                items=sorted(f for f in d.rglob('*') if f.is_file())
                if not (d/'SHA256SUMS').exists():
                    z.writestr('SHA256SUMS',''.join(hashlib.sha256(f.read_bytes()).hexdigest()+'  '+str(f.relative_to(d))+'\n' for f in items))
                for f in items:
                    if f.is_file():z.write(f,f.relative_to(d))
            shutil.rmtree(d)
            d.write_bytes(b.getvalue())
early=['bqg_reverse_overlap_exact','bqg_reverse_pachner','fixed_point_physics','physical_projector','reverse_obstruction','resonant_filter']
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONHASHSEED='0')
def run(i):
    base=root/('V%02d'%i)
    if not base.exists():return []
    paths=[base/(early[i-1]+'.py')] if i<7 else sorted(base.glob('verify*.py')) or sorted(base.glob('*/verify*.py'))
    out=[]
    for p in paths:
        with tempfile.TemporaryDirectory() as tmp:
            dst=Path(tmp)/base.name
            shutil.copytree(base,dst)
            work=dst/p.relative_to(base).parent
            repack(dst)
            args=[]
            if i==29:
                for name,data in archives.items():(dst/name).write_bytes(data)
            if p.name=='verify_minors.py':
                with zipfile.ZipFile(io.BytesIO(archives['bqg_reverse_v18_microscopic_hda.zip'])) as z:
                    (work/'micro_matrices.npz').write_bytes(z.read(next(x for x in z.namelist() if x.endswith('micro_matrices.npz'))))
            if p.name in ('verify_polar.py','verify_full_transport.py'):args=[str(Path(sys.argv[3]).resolve())]
            try:
                proc=subprocess.run([sys.executable,p.name,*args],cwd=work,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=220)
                result=proc.returncode
                if result:print(str(p.relative_to(root)),proc.stdout.decode(errors='replace')[-240:],file=sys.stderr,flush=True)
            except subprocess.TimeoutExpired:result='timeout'
            out.append(dict(path=str(p.relative_to(root)),sha256=hashlib.sha256(p.read_bytes()).hexdigest(),exit=result))
    return out
with ThreadPoolExecutor(4) as pool:
    rows=sum(pool.map(run,map(int,sys.argv[4:]) if sys.argv[4:] else range(1,30)),[])
print(json.dumps(rows,indent=2))
