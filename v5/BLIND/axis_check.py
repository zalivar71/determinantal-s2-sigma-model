"""Read the finite samples and test the sign and kinematic comparison."""
from pathlib import Path
import math,json,copy
folder=Path(__file__).parent/'axis'
def need(ok,key):
 if not ok:raise ValueError(key)
def validate(d,t):
 b=math.sqrt(15)/4
 need(set(d)==set('mid fine dt free wide control'.split()),'cases')
 summary={}
 for k,s in d.items():
  neg=k=='control'
  dx=.225 if k=='fine' else .30
  need((s['h'],s['delta'],s['project'])==(dx,.16 if neg else .08,k!='free'),'conditions')
  need(abs(s['dt']-dx/(10 if k=='dt' else 5))<1e-12 and s['box']==([63,162] if k=='wide' else [54,144]),'extent')
  table=t['4' if neg else '2']
  (l,u),(p,q),(g,h)=table['bounds'][:3]
  need(l<u and p<q and g<h and table['D_lower']>.789,'bounds')
  need((b*q-l<-.91024 and h<-.91024) if neg else (b*p-u>.94704 and g>.94704),'independent sign')
  need(s['initial_speed']>.00155 and s['initial_q']>.0008,'motion')
  z,=s['timezero']
  a,=s['timepolar']
  need(0<z['t']<.30 and 6.3<a['x']<6.45 and a['degree']==-1 and a['det']<0,'axis')
  rows=s['history']
  need(len(rows)==41,'length')
  track=[]
  for i,row in enumerate(rows):
   need(abs(row['t']-.9*i)<1e-9 and len(row['polar'])==row['index']==int(i>=8),'sampling')
   need(row['minD']>.723 and row['min_dot']>.975 and abs(row['W']/rows[0]['W']-1)<1.5e-5,'resolution')
   need((b*row['P']-row['W'])*(-1 if neg else 1)>.88,'discrete gap')
   if i>=8:
    a0,=row['polar']
    need(a0['degree']==1 and a0['edge']>.04 and a0['m']>.995 and a0['det']>.01,'degree')
    if i>=20:track.append(a0)
  speed=[];norm=[];flux=[]
  for i,row in enumerate(track):
   coeff=[(0,-3),(1,4),(2,-1)] if i==0 else [(i,3),(i-1,-4),(i-2,1)] if i==20 else [(i+1,1),(i-1,-1)]
   for c,key in enumerate(('x','z')):
    v=sum(track[p][key]*m for p,m in coeff)/1.8
    u0=row['u'][c]
    speed.append((v-u0)**2);norm.append(u0*u0);flux.append((row['work'][c]-u0)**2)
  err,other=[math.sqrt(sum(x)/sum(norm)) for x in (speed,flux)]
  need(err<.001 and .30<other<.33,'kinematics')
  summary[k]=(a['x'],track[-1]['x'],err,other)
 need(abs(summary['mid'][1]-summary['fine'][1])<.0022 and 7.020<summary['fine'][1]<7.021,'grid')
 for k in ('wide','dt','free'):need(abs(summary[k][1]-summary['mid'][1])<1.1e-5,k)
 return summary
def main():
 d,t=[json.loads((folder/(s+'.json')).read_text()) for s in ('combined','combine_bounds')]
 result=validate(d,t)
 for key in ('sign','tracking','motion','control','flux'):
  x,y=copy.deepcopy((d,t))
  if key=='sign':y['2']['bounds'][1][0]=990
  if key=='tracking':x['fine']['history'][18]['polar'][0]['degree']=-1
  if key=='motion':x['mid']['initial_q']=0
  if key=='control':x['control']['delta']=.08
  if key=='flux':x['wide']['history'][-1]['polar'][0]['work']=[9,9]
  try:validate(x,y)
  except ValueError:continue
  raise ValueError('accepted '+key)
 print('PASS | 246 samples and 5 negative controls | fine',result['fine'])
if __name__=='__main__':main()
