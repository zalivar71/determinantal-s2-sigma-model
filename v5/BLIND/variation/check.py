"""Small checks only. The table is a record of past runs."""
import json,math
from pathlib import Path
def need(test,label):
    if not test:raise ValueError(label)
def audit(rows):
    need(len(rows)==25 and {(j,a) for j,a,*_ in rows}=={(j,a) for j in range(1,6) for a in (0,.05,.15,.3,.6)},'inputs')
    for j,a,ok,stop,D,angle,drift,f in rows:
        need(type(ok)==bool and ok==(stop is None)==(D>=.05 and angle<=45 and drift<=.005)==(j<=3),'monitor')
        need((ok and f is not None and 0<=f<2) or (not ok and 0<=stop<=20 and f is None),'late data')
    for j,a,stop in [(4,.6,.2),(4,.05,5.),(5,.6,1.8),(5,.05,1.6)]:
        need(next(x[3] for x in rows if x[:2]==[j,a])==stop,'first failure')
rows=json.loads(Path(__file__).with_name('samples.json').read_text())['rows']
audit(rows)
bad=[x[:] for x in rows]
bad[-1][-1]=0.
try:audit(bad)
except ValueError:pass
else:raise ValueError('accepted invalid endpoint')
for a in [0,.05,.3,.6,-.6]:
    b=math.sqrt(1-a*a)
    for k in [.2,1,7]:
        q=k*math.sqrt(max(0,(math.hypot(a,b*k)/(b*k))**2-1))
        need(abs(q-abs(a)/b)<1e-11,'frequency ratio')
M=math.hypot(1.2,.75)
h=.41
nodes=[(-h,-.5),(0.,1.),(h,-.5)]
for sign in [1,-1]:
    D=(2-sign)*math.pi/(4*M)
    val=sum(p*q*math.sin(M*(2*D+x+y)) for x,p in nodes for y,q in nodes)
    need(abs(val-sign*(1-math.cos(M*h))**2)<1e-13,'arrival')
print('PASS two branches, two delays, 15 usable rows, 10 censored rows and rejected false endpoint')
# Unit-baseline density has zero moment on a centred ball.
# Test the necessity of the first-moment inequality on signed contrasts.
def possible(R,c,E,P,K,t,O):
    return abs(K+t*P-O*E)<=R*(E+4*math.pi*R**3/3*(1/math.sqrt(1-c*c)-1))
for O in [-2,0,9]:
    need(not possible(1.,0.,0.,0.,.1,2.,O),'baseline')
    need(not possible(.1,.6,0.,0.,.1,2.,O),'small radius')
    need(possible(1.,.6,0.,0.,.1,2.,O),'larger radius')
print('PASS necessary moment test, no existence inference')
edges=json.loads(Path(__file__).with_name('edges.json').read_text())
need(len(edges)==4,'two branches on two meshes')
for mesh in [[18,12,2],[24,16,3]]:
    by={r['branch']:sorted(e['a'] for e in r['edges']) for r in edges if r['mesh']==mesh}
    need(by[1][0]<by[2][0]<by[2][1]<by[1][1],'nesting')
for r in edges:
    for x in r['edges']:
        need(abs(x['P']-600)<1e-5 and x['Dmin']>0 and 0<x['v']<math.sqrt(1-x['a']**2),'stationary data')
print('PASS nested recorded edges at fixed momentum on both meshes')
grid=json.loads(Path(__file__).with_name('apertures.json').read_text())
need(len(grid)==4 and {(x['h'],x['a'])for x in grid}=={(h,a)for h in (.2,.25)for a in (.6,.05)},'four controls')
for x in grid:
    need(x['high']<.01 and x['drift']<.005 and x['low'][0]>=.05 and x['low'][1]>math.sqrt(.5),'grid monitor')
    rows=x['series']
    need([r[0]for r in rows]==[0,20,48],'aperture time')
    f,g,l=rows[1][1]/rows[0][1],rows[1][2]/rows[0][2],rows[2][1]/rows[0][1]
    need((.00075<f<.00078 and .86<g<.861 and 0<=l<1e-6) if x['a']==.05 else (.664<f<.666 and .999<g<1.001 and .118<l<.120),'apertures')
print('PASS four finite-amplitude records through 48')
