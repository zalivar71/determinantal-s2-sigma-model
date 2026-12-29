"""Optional independent local execution of eight strip histories using C++17."""
import subprocess,tempfile,runpy,math
from pathlib import Path
base=Path(__file__).parent
lib=runpy.run_path(str(base/'observer.py'))
table=lib['read']('strips')
with tempfile.TemporaryDirectory() as work:
    exe=Path(work)/'waves'
    subprocess.run(['c++','-std=c++17','-O3',str(base/'strips.cpp'),'-o',str(exe)],cwd=work,check=True)
    for v,data in table.items():
        for ix,(i,j,g,h) in enumerate(data['code']):
            lines=subprocess.check_output([str(exe),'40','576','400','.02',str(i*float(v)),str(j*float(v)),str(g),str(h)],cwd=work,text=True).splitlines()
            rows=[list(map(float,row.split())) for row in lines]
            for a,b in zip(rows[:-1],data['y'][ix],strict=True):
                if any(not math.isclose(x,y,abs_tol=1e-10,rel_tol=1e-6) for x,y in zip(a,b,strict=True)):raise ValueError((ix,a,b))
            data['stats'][ix]=rows[-1]
            data['y'][ix]=rows[:-1]
            print('PASS',v,i,j,g,h,flush=True)
print(lib['strips'](table,lib['linear'](120)))
