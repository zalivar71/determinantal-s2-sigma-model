"""Reproduce selected measurements, from the repository root."""
import argparse, sys, subprocess
from pathlib import Path
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parent
LAB=ROOT/'reproduction'
sys.path.insert(0,str(LAB))

def main():
    parser=argparse.ArgumentParser(description=__doc__,epilog='See v5/reproduction/README.md for the scope of each command.')
    parser.add_argument('case',choices=['wave','ring','linked-pair','trefoil','matched','collision-o4','atlas','audit','split'])
    parser.add_argument('--out',type=Path,help='fresh directory outside this tree')
    parser.add_argument('--scale',choices=['small','reference'],default='small')
    parser.add_argument('--backend',choices=['numpy','cupy'],default='numpy')
    parser.add_argument('--fine',action='store_true',help='second reference mesh for matched or collision-o4')
    parser.add_argument('--branch',choices=['up','down'],default='up')
    parser.add_argument('--prepare-only',action='store_true')
    parser.add_argument('--large-run',action='store_true',help='explicit consent for a full reference evolution')
    parser.add_argument('--save-fields',action='store_true',help='retain large initial and last states')
    a=parser.parse_args()
    full=a.scale=='reference'
    if a.fine and (not full or a.case not in ('matched','collision-o4')):parser.error('no fine mesh for this choice')
    if full and a.case not in ('ring','matched','collision-o4'):parser.error('no reference history for this control')
    if a.prepare_only and a.case not in ('matched','collision-o4'):parser.error('preparation option unavailable')
    if full and not a.prepare_only and not a.large_run:parser.error('use --large-run on a suitable compute node')
    if a.branch=='down' and a.case!='matched':parser.error('branch only applies to matched')
    if a.case=='audit':
        import audit
        return audit.main()
    dest=(a.out or ROOT.parent.parent/('s2-'+a.case+'-'+a.scale)).resolve()
    if dest==ROOT.parent or ROOT.parent in dest.parents or dest.exists():parser.error('choose a new --out outside the distribution')
    if a.case=='ring' and full:
        return subprocess.run([sys.executable,'-IB','-O',str(ROOT/'BLIND/survival/flight/run.py'),
            'CORE128_CTRL_128','--backend',a.backend,'--compare','--out',str(dest)],check=True)
    dest.mkdir(parents=True)
    if a.case=='atlas':
        import audit
        return audit.atlas(dest)
    if a.case=='split':
        import split
        return split.run(dest)
    import engine
    engine.run(a,dest)
    if not full and not a.prepare_only:engine.verify_small(dest)
if __name__=='__main__':main()
