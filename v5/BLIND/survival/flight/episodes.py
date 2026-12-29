"""Recalculate polar episodes from the two line reconstructions at each recorded time."""
from pathlib import Path
import json
base=Path(__file__).resolve().parent
def need(test,s):
    if not test:raise ValueError(s)
def tag(f,h):
    d=f['line']
    a,b,p=d['lines'],d['flipped'],d['periods']
    if a is None or b is None or p is None or len(a)!=len(b) or len(a)!=len(p) or d['ambiguous'] or any(any(s) for s in p):return '?'
    if not a:return '.'
    if min(x['length']for x in a+b)<8*h:return '?'
    def sig(l):
        return ''.join(sorted(('N'if q['sign']==1 else 'S')+('+' if q['xy_area']>0 else '-')for q in l))
    if sig(a)!=sig(b):return '?'
    v,w=f['zaxis'][0],f['outer'][0]
    need(abs(v-round(v))+abs(w-round(w))<2e-8,'phase index')
    need(round(v-w)==sum(x['sign']*(1 if x['xy_area']>0 else -1)for x in a),'orientation')
    return sig(a)
def measure(d):
    rows={}
    for name,q in d['cases'].items():
        v=q['rows']
        w=v[0]['W']
        ok=[z['D']>=.05 and z['angle']<=45 and max(z['tilt'],z['unit'])<2e-5 and abs(z['W']-w)<=.005*max(1.,abs(w))for z in v]
        need(all(ok[:-1]) and ok[-1]==q['admitted'] and (not ok[-1] or v[-1]['t']==12.6),'stop')
        need(all(a['t']<b['t']for a,b in zip(v,v[1:])),'clock')
        rows[name]={z['t']:(tag(z,q['cfg']['h']),z['peak']<.8 and not z['line']['edges'] and z['line']['lines']==z['line']['flipped']==[])for z,o in zip(v,ok)if o}
        if name.endswith('-bg'):need(all(z['peak']==0 and z['line']['edges']==0 for z in v),'background')
    res={}
    for mode in ('hl','ll','hh','lh'):
        a,b=[rows[str(n)+'-'+mode]for n in (48,64)]
        times=sorted(set(a)&set(b))
        same=[[t,a[t][0]] for t in times if a[t][0]==b[t][0] and a[t][0] not in ('?','.')]
        early=[row for row in same if row[0]<4]
        late=[row for row in same if row[0]>7]
        gap=[t for t in times if 4<=t<=7 and a[t][1]and b[t][1]]
        res[mode]={'early':early,'gap':gap,'late':late,'last':times[-1]}
    return res
def main():
    d=json.loads((base/'episodes.json').read_text())
    res=measure(d)
    need(res==d['results'],'recordings')
    need([len(res[k]['late']) for k in ('hl','lh','hh','ll')]==[17,12,0,0],'late')
    need(all(v['gap'] and v['early']for v in res.values()),'separation')
    print('PASS two polar episodes for two mixed preparations and four empty backgrounds')
if __name__=='__main__':main()
