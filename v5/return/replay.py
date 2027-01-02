"""Recompute all twelve small-radius collisions with mpmath installed."""
from pathlib import Path
import runpy,math,json,hashlib
base=Path(__file__).resolve().parent
src=base/'weak.py'
if hashlib.sha256(src.read_bytes()).hexdigest()!=json.loads((base/'sources.json').read_text())['weak.py']:
    raise ValueError('solver changed')
calc=runpy.run_path(str(src))['calc']
for r,n,b,*expected in json.loads((base/'comparisons.json').read_text())['weak']:
    x=calc(r,n,b)
    if not all(math.isclose(i,j,rel_tol=1e-10,abs_tol=1e-35) for i,j in zip(x,expected,strict=True)):
        raise ValueError((r,n,b,x,expected))
    print('PASS',r/100,n,b,math.hypot(x[0]-x[2],x[1]-x[3])/math.hypot(*x[:2]),flush=True)
