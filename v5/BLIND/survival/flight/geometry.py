"""Recalculate the separate tests of environment and oblique geometry."""
import json,math,statistics,runpy
from pathlib import Path
base=Path(__file__).resolve().parent
trace=runpy.run_path(str(base/'returns.py'))['trace']
def need(test,s):
    if not test:raise ValueError(s)
def measure(data):
    src=data['tides']
    tide={k:trace(j)for k,j in src.items()}
    for h in ('25','375'):
        def row(n):return src[h+'-'+n]
        need(abs(row('inblank')['series']['W'][0]-row('outblank')['series']['W'][0])<1e-7,'background')
        for s in ('in','out'):
            need(len(tide[h+'-'+s+'blank'])==1 and tide[h+'-'+s+'blank'][0][0]=='.','blank')
        need(tide[h+'-inpair'][1][:2]==['N-N+',14.] and tide[h+'-outpair'][1][:2]==['N-N+',15.2],'first readings')
    curves={}
    for h,g in data['geometry'].items():
        v=g['track']
        t=[z['t']for z in v]
        need(len(t)==6 and abs(t[0]-14.08)<1e-8 and abs(t[-1]-17.28)<1e-8,'time')
        need(g['case']['stages'][-1]==['N',14.08,17.28,6] and g['case']['stop']['D']<.05,'termination')
        need(all(p['D']>=.05 and p['angle']<45 for p in v),'grid')
        for p in v:
            for d in p['by_R'].values():
                need(abs(d['W']-d['Wsolo2']-d['dW'])<1e-7 and abs(d['Q']-d['Qsolo2']-d['Q_residual'])<1e-7 and abs(d['dE']-d['dW']-.6*d['Q_residual'])<1e-7,'subtraction')
        curves[h]=dict(speed=round(statistics.linear_regression(t,[z['center'][2]for z in v]).slope,9),first=v[0]['length'],last=v[-1]['length'],max_gap=max(abs(a['length']-b['length'])for a,b in zip(v,data['geometry']['96']['track'],strict=True)))
    return dict(tide=tide,curves=curves)
def main():
    data=json.loads((base/'geometry.json').read_text())
    need(len(data['tides'])==12 and len(data['geometry'])==3 and measure(data)==data['results'],'replay')
    print('PASS two exterior histories and three oblique boxes')
if __name__=='__main__':main()
