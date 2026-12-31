"""Verify the comparison and the uniform cap with only the Python standard library."""
import math,json,hashlib
from pathlib import Path
d=Path(__file__).parent/'data'
def need(ok,key):
    if not ok:raise ValueError(key)
def read(s):return json.loads((d/s).read_text())
obs=read('sky194.json')
models=read('inputs194.json')['models']
shape=read('shape.json')
need(obs['raw']==hashlib.sha256((d/'inputs194.json').read_bytes()).hexdigest(),'parameters')
for key,n in [('DR1',12),('DR2',13),('Pantheon',1590)]:
    group=obs[key]
    need(group['stats']['n']==n,'dimension')
    for k,r in group['models'].items():
        need(abs(r['chi']-group['models']['M1']['chi']-r['vs_M1'])<1e-8,'residual')
        if key!='Pantheon':need(r['profiled']<=r['chi']+1e-10,'profile')
        if k!='M2' and key!='DR1':
            score=shape['sn'][k] if key=='Pantheon' else shape['dr2'][0][k]
            need(abs(score-r.get('profiled',r['chi']))<1e-6,'replication')
diff=[r['M3b']-r['ref']['chi'] for r in shape['dr2']]
need(len(diff)==8 and abs(diff[0]+.34875268)<1e-6 and [r['drop'] for r,x in zip(shape['dr2'],diff) if x>0]==[.706,.934],'deletion')
for k,gap in shape['combined_delta'].items():
    need(abs(shape['dr2'][0][k]+shape['sn'][k]-shape['combined_reference']['chi']-gap)<1e-6,'combined')
log=math.log
n=-math.log1p(-3.6e-7)/(3*log(1.89))
need(1.88e-7<n<1.90e-7 and abs(1.89**(-3*n)-1+3.6e-7)<1e-14,'drift')
# E1(x) on 0<x<=0.75. Alternating remainder below the first omitted term.
def E1(x):
    return -.5772156649015329-log(x)-math.fsum((-x)**j/(j*math.factorial(j)) for j in range(1,24))
need(math.exp(.75)*E1(.75)<.8,'global extremum')
q=1/1836.152673426
g=(q*math.exp(3))**2
g=g*(-.5772156649015329-log(g)+g)
h=models['M3a']['H0_km_s_Mpc']/100
m=.315*(.674/h)**2
r=2.469e-5*(1+.2271073*3.044)/h**2
A=m+r*math.e
budget=log(2)/6
def loss(u):
    need((1-4*g)*u/(u+A*math.exp(3))>g,'comparison boundary')
    return (1-4*g)*log((u+A)/(u*math.exp(-3)+A))/3-g
lo,hi=.1,1.
for _ in range(60):
    u=(lo+hi)/2
    if loss(u)>budget:hi=u
    else:lo=u
need(abs(hi-.14131132185738)<1.e-11 and abs(1-m-r-.6878890133)<1.e-9 and loss(1-m-r)>budget,'cap')
print('PASS conditional exponent bound',n,'diluting cap',hi,'required',1-m-r,'DR2 deletion deltas',diff)
