from pathlib import Path
import tempfile,shutil,sys,subprocess
with tempfile.TemporaryDirectory() as name:
 root=Path(name)
 src=Path(__file__).parent.resolve()
 for f in src.iterdir():
  if f.suffix in {'.py','.cpp'}:shutil.copyfile(f,root/f.name)
 program="""from combine_read import build,run,read,CASES
import time, pathlib,json
folder=pathlib.Path('.')
build(folder/'run')
out={}
for args in CASES:
 run(folder,*args)
 out[args[0]]=read(folder,*args)
 print(args[0],out[args[0]]['timepolar'],flush=True)
 (folder/(args[0]+'.bin')).unlink()
 time.sleep(2)
pathlib.Path('fresh.json').write_text(json.dumps(out,allow_nan=False))
"""
 subprocess.run([sys.executable,'-B','-O','-c',program],cwd=root,check=True)
 shutil.copyfile(src/'combined.json',root/'combined.json')
 subprocess.run([sys.executable,'-B','-O','-c',"""from check_combine import check,compare,json,Path
t=json.loads(Path('fresh.json').read_text())
s=json.loads(Path('combined.json').read_text())
check(t)
compare(s,t)
print("PASS",sum(t[k]['last_sha256']==s[k]['last_sha256'] for k in s),"exact last frames out of",len(t))
"""],cwd=root,check=True)
