"""Recompute small numerical examples. Use a clean interpreter per record."""
import hashlib, json, os, subprocess, sys
from pathlib import Path
base = Path(__file__).resolve().parent
studies = base / 'studies'
def need(ok, what):
    if not ok:
        raise ValueError(what)
def one(n):
    import runpy
    sys.path.insert(0,str(studies))
    lib=runpy.run_path(str(studies/f's{n}.py'))
    out=lib['encode']((lib.get('replay_data') or lib['compute'])()).encode()
    expected=(studies/f's{n}.json').read_bytes()
    need(out==expected, f'{n} output differs. Compare package versions and floating-point libraries.')
    print('PASS', n, 'recomputed', hashlib.sha256(out).hexdigest()[:16],flush=True)
if __name__=='__main__':
    args=sys.argv[1:]
    if args==['--all']:
        ids=list(range(725,1106))
    elif args and args[0]=='--child':
        need(len(args)==2 and 725<=int(args[1])<=1105,'invalid child')
        one(int(args[1]))
        sys.exit(0)
    else:
        ids=[int(x) for x in args] if args else [750,756,767]
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',OMP_NUM_THREADS='1')
    for n in ids:
        need(725<=n<=1105,'invalid study')
        subprocess.run([sys.executable,'-IB','-O',str(Path(__file__).resolve()),'--child',str(n)],check=True,env=env)
    print('PASS',len(ids),'examples. No volume evolution.')
