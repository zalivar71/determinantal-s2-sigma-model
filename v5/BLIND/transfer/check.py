"""Finite samples, no extrapolation between or beyond frames."""
import json, math
from pathlib import Path
here=Path(__file__).parent
def need(test,msg):
    if not test:raise ValueError(msg)
def suffix(ts,mask):
    i=len(mask)
    while i and mask[i-1]:i-=1
    return None if i==len(mask) else [ts[i],ts[-1],len(ts)-i]
def evaluate(runs):
    need(len(runs)==15,'inventory')
    a=.25
    q=.05/math.sqrt(1-.05**2)
    F=math.hypot(1,q)-a*q
    partner=2*a*F/(1-a*a)-q
    need(partner>q and abs(math.hypot(1,partner)-a*partner-F)<1e-14,'roots')
    ends={}
    for name,d in runs.items():
        h=d['h']
        pulse=d['pulse']
        lo=pulse['minimum']
        u=lo/math.sqrt(1-lo**2)
        v=2*a*(math.hypot(1,u)-a*u)/(1-a*a)-u
        need(abs(lo-(.25 if 'still' in name else .05))<4e-6 and abs(pulse['maximum']-v/math.hypot(1,v))<1e-12,'sampled partner')
        rows=d['rows']
        need(d['domain']==[84,312] and abs(6*d['dt']-h)<1e-10 and d['ai']==.25 and d['width']==4 and d['L0']==72,'setup')
        expected=[42.,'monitor'] if name.startswith('r20_up') else None
        need(d['stop']==expected and len(rows)==(105 if expected else 161),'stop')
        for i,row in enumerate(rows):
            need(abs(row[0]-i*.4)<1e-8 and row[11]<1 and abs(row[10]/rows[0][10]-1)<.005,'sample')
            for r,z,n,w,step in row[1]:
                need(abs(abs(n)-1)<.01 and abs(abs(w)-1)<1e-6 and 0<step<math.pi,'line')
        ends[name]=[max((row[0] for row in rows if any(l[0]>h*k for l in row[1])),default=None) for k in (0,2,3)]
    result={}
    for g in ('10','00'):
        ds=[runs[f'r{n}_{side}_{g}'] for n in ('12','15') for side in ('down','up')]
        for a,b in (ds[:2],ds[2:]):
            need(a['sign']==-1 and b['sign']==1 and all(abs(x-b['pulse'][k])<1e-10 for k,x in a['pulse'].items()),'matched input')
        sets=list(zip(*(d['rows'] for d in ds),strict=True))
        ts=[r[0][0] for r in sets]
        for eps in (5e-5,1e-4,1e-3):
            bg=[all(max(abs(x[7]-.25),abs(x[8]-.25),abs(x[9]))<eps for x in r) for r in sets]
            out={'empty':suffix(ts,bg)}
            for j,radius in enumerate((8,12,16,20),2):
                out[str(radius)]=suffix(ts,[ok and all(r[i][j]*r[i+1][j]<0 for i in (0,2)) for ok,r in zip(bg,sets)])
            result[g+'_'+str(eps)]=out
    need(result['10_5e-05']['8']==[57.6,64.,17],'terminal window')
    for h in ('12','15'):
        for side,sign in (('down',1),('up',-1)):
            tail=runs[f'r{h}_{side}_10']['rows'][-17:]
            need(all(sign*x[2]>0 for x in tail) and tail[-1][4]>0,'terminal signs')
    return dict(last=ends,windows=result)
if __name__=='__main__':
    data=json.loads((here/'runs.json').read_text())
    actual=evaluate(data)
    print(json.dumps(actual))
    need(actual==json.loads((here/'windows.json').read_text()),'readout changed')
    print('PASS 15 finite histories, two early stops. No evolution replay.')
