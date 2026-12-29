from pathlib import Path
import json,math,copy
root=Path(__file__).resolve().parent
def need(test,label):
 if not test:raise ValueError(label)
def read(fn):return json.loads((root/'motion'/fn).read_text())
def check(series,modes,qs):
 need(len(series)==2,'two samples')
 report=[]
 for rec,h,cut in zip(series,(.1,.08),(49.,39.),strict=True):
  need((rec['h'],rec['taper'],rec['a'],rec['v'],rec['kick'],rec['T'])==(h,cut,.6,.72425,.045,20.),'data')
  need(18*(1+abs(rec['v']))+6.6<cut,'continuum support')
  z=rec['states']
  need(len(z)==21 and all(abs(i-r['t'])<1e-8 for i,r in enumerate(z)),'time')
  need([len(z[t]['loops'])for t in (0,1,4,8,12,18)]==[0,2,1,2,1,2],'count')
  need(all(r['D']>.24 and r['theta']<11 for r in z),'resolution')
  radii=[p[0] for p in z[18]['loops']]
  need(min(radii)>4*h and all(abs(p[3]-1)<1e-6 for p in z[18]['loops']),'winding')
  W=[r['balls']['6'][0] for r in z[:19]]
  delta=100*(W[-1]/W[0]-1)
  peak=max(abs(100*(t/W[0]-1))for t in W)
  dist=z[18]['cw']-z[0]['cw']
  need(peak<.34 and .09<delta<.12 and 12.98<dist<13,'moving window')
  report.append((h,delta,peak,dist,radii))
 need(.10<report[1][-1][0]/report[0][-1][0]-1<.11,'retain discrepancy')
 mode,=[m for m in modes if m['v']==.72425 and m['h']==.1]
 sig,mfreq=mode['root']
 predicted=math.exp(mode['T']*sig)
 measured=mode['series'][-1]['factor']
 need(sig>0 and .125<mfreq<.127 and 1.28<measured<1.30 and abs(measured/predicted-1)<.001,'mode')
 vals={}
 for row in qs['rows']:
  if row['n']!=48 or row['j']!=512:continue
  dt=0 if row['mode']=='fixed' else 1.25
  x=row['E']*dt-row['P']*.8-row['J']*row['turn']-row['dA']+row['side']
  need(abs(x-.4*dt*row['Q'])<1e-8,'endpoints')
  vals[row['mode'],row['sign']]=row
 a,b=[vals['vary',s] for s in (1,-1)]
 need(all(abs(a[k]-b[k])<1e-10 for k in ('E','P','J','A')) and a['Q']>0>b['Q'],'same observations')
 need(any(vals['cut',s]['omit']*vals['cut',s]['Q']<0 for s in (1,-1)),'side matters')
 return report,(predicted,measured)
def main():
 z=[read('jr-recross.json'),read('jr-osc.json'),json.loads((root/'rebuild/s622.json').read_text())]
 print('Finite observations',check(*z))
 for k in range(6):
  seq,modes,qs=copy.deepcopy(z)
  if k==0:seq[0]['states'][18]['loops'][0][3]=-1
  if k==1:seq[1]['states'][11]['balls']['6'][0]*=.8
  if k==2:seq[1]['taper']=34
  if k==3:
   for m in modes:m['root'][0]*=-1
  if k==4:
   for row in qs['rows']:row['side']=0
  if k==5:
   for row in qs['rows']:row['Q']=abs(row['Q'])
  try:check(seq,modes,qs)
  except ValueError:continue
  raise ValueError(('accepted alteration',k))
 print('PASS | moving windows, growth test, endpoint sign and six alterations')
if __name__=='__main__':main()
