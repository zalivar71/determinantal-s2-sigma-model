"""One fixed and one prescribed moving window on four separate releases."""
from pathlib import Path
import math,json
root=Path(__file__).resolve().parent
def need(test,msg):
    if not test:raise ValueError(msg)
def classify(row,h):
    line=row['line']
    p,u,v=(line[k] for k in ('periods','lines','flipped'))
    if None in (p,u,v) or line['ambiguous'] or len(p)!=len(u) or len(p)!=len(v) or any(any(a) for a in p):
        return 'unresolved'
    if not u:return 'none'
    if min(a['length'] for a in u+v)<8*h:return 'short'
    def signature(loops):
        return sorted((a['sign'],a['sign']*((a['xy_area']>0)-(a['xy_area']<0))) for a in loops)
    if signature(u)!=signature(v):return 'unresolved'
    return {((1,1),):'one',((1,-1),(1,1)):'two'}.get(tuple(signature(u)),'other')
def reduce(data):
    result={}
    for key,run in data.items():
        rows=run['rows']
        c=run['cfg']
        need(run['admitted'] and c['n']*c['h']==40,key)
        need([f['t'] for f in rows]==[round(i*c['dt'],6) for i in range(0,round(c['stop']/c['dt'])+1,c['stride'])],key)
        need(all(f['D']>=.05 and f['angle']<=45 and abs(f['W']/rows[0]['W']-1)<.005 for f in rows),key)
        times={f['t']:f for f in rows}
        need(classify(rows[0],c['h'])=='none' and rows[0]['peak']<.321,key)
        counts=[classify(times[t],c['h']) for t in (2.7,8.1)]
        ratios=[round(100*times[8.1][k]/rows[0][k],2) for k in ('moving','fixed')]
        result[key]=counts+ratios
    return result
def main():
    data=json.loads((root/'windows.json').read_text())
    need(reduce(data)=={'48-0':['none','one',52.22,31.52],'64-0':['none','one',52.07,31.08],
        '48-58':['two','none',88.39,85.32],'64-58':['two','none',88.35,84.61]},'window order')
    bad=next(f for f in data['64-58']['rows'] if f['t']==2.7)
    bad['line']['flipped'][0]['xy_area']*=-1
    need(classify(bad,.625)=='unresolved','orientation disagreement')
    print('PASS two grids, two window definitions, rejected orientation mismatch')
if __name__=='__main__':main()
