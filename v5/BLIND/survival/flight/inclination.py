"""New angle, total momentum and individual components, with a sticky cutoff."""
from pathlib import Path
import math,json,statistics
root=Path(__file__).resolve().parent
def need(test,s):
    if not test:raise ValueError(s)
def tag(d,h):
    a,b,p=d['lines'],d['flipped'],d['periods']
    if a is None or b is None or p is None or d['ambiguous'] or any(any(z) for z in p) or len(p)!=len(a) or len(b)!=len(a):return '?'
    if not a:return '.'
    def sig(z):return ''.join(sorted('N'if l['sign']==1 else 'S'for l in z))
    if sig(a)!=sig(b) or min(x['length']for x in a+b)<8*h:return '?'
    return sig(a)
def measure(data):
    out={}
    for name,q in data.items():
        c=q['cfg']
        need(abs(c['cos']-35/37)<1e-10 and abs(c['s']-12/37)<1e-10,'angle')
        w0=q['rows'][0]['total'][0]
        seq=[];curves=[];deltas=[];stop=None
        for i,row in enumerate(q['rows']):
            t=row['t']
            need(t==round(c['sample']*i,7),'time')
            w,x,y,p,q3,_=row['total']
            if row['D']<.05 or row['angle']>45 or max(row['tilt'],row['unit'])>=2e-5 or abs(w/w0-1)>.005:
                need(i==len(q['rows'])-1,'after stop')
                stop=t
                break
            kind=tag(row['line'],c['h'])
            if not seq or seq[-1][0]!=kind:seq.append([kind,t,t,0])
            seq[-1][-2:]=[t,seq[-1][-1]+1]
            deltas.append(c['b']*math.sqrt(x*x+y*y+p*p)-w)
            if kind=='N' and not row['line']['nearby'] and c['kind']=='same':
                z=row['line']['lines'][0]
                curves.append((t,z['center'][2],z['length']))
        need(seq and q['admitted']==(stop is None) and (stop or seq[-1][2]==c['T']),'cutoff')
        s=None
        if len(curves)>1:s=round(statistics.linear_regression(*list(zip(*curves))[:2]).slope,9)
        out[name]=dict(stages=seq,first_stop=stop,minimum=round(min(deltas),8),speed=s)
    return out
def main():
    data=json.loads((root/'inclination.json').read_text())
    r=measure(data['data'])
    need(r==data['results'],'recalculation')
    need(r['160-same']['stages'][-1]==['N',18.56,26.88,14],'duration')
    need(r['144-same']['first_stop']==19.2,'stop')
    print('PASS shallower incidence and limits on replication')
if __name__=='__main__':main()
