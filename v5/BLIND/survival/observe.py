"""Recompute finite-window tests from saved measurements, without evolving the grid."""
import json,math,copy
from pathlib import Path
root=Path(__file__).resolve().parent
def need(test,s):
 if not test:raise ValueError(s)
def analyse(t):
 counts={72:0,73:0,74:0}
 numbers={k:0 for k in counts}
 profiles=[]
 def pct(q,key):return 100*q[key]/q['W_tot']
 for key,run in t['runs'].items():
  n=run['series']
  numbers[n]+=1
  a=run['frames']
  stop=run['stop']
  need((stop is None)==run['complete'],key)
  good=[q for q in a if stop is None or q['t']<stop]
  need(good and all(q['admissible'] and q['D_min_interframe']>=.05 and q['theta_max_interframe_deg']<=45 and q['dW_rel']<=.005 for q in good),key)
  need(all(u['t']<v['t'] for u,v in zip(a,a[1:])),key)
  if stop is not None:
   need(good[-1]['t']<stop<=a[-1]['t'] and not a[len(good)]['admissible'],key)
   continue
  counts[n]+=1
  if n!=73:continue
  start,end=a[0],a[-1]
  need(len(a)==25 and end['t']==48 and start['t']==0 and run['parameters']['L']==36,key)
  need(min(q['H_N'] for q in a)>=.994 and max(q['dW_rel'] for q in a)<2.2e-6,key)
  need(21.9<end['z_unwrapped']<22.1 and (end['dr_fb_w']>0)==key.endswith('_96'),key)
  for m,lo,hi in [('W14_cm',79,81),('W12_cm',67,69),('W14_rig',77,79)]:
   need(lo<pct(end,m)<hi and pct(end,m)+7<pct(start,m),key)
  profiles.append([key]+[round(pct(end,k),3) for k in ('W14_cm','W12_cm','W14_rig')])
 need(counts=={72:2,73:4,74:6} and numbers=={72:4,73:10,74:7},'census')
 seam=t['seam']
 v=t['runs']['V72_B_a60_OMZ25_128']['frames']
 need(len(seam)==len(v)==25 and seam[12]['t']==24 and seam[12]['J']<0<seam[12]['J1'],'seam')
 need(all(abs(x['J']-y['J_tot'][2])<.00051 and abs(x['P'][2]-y['P_tot'][2])<.00051 for x,y in zip(seam,v)),'moments')
 need(len(t['axes'])==3,'axial')
 for case in t['axes']:
  a=case['frames'];e=a[-1]
  need(len(a)==17 and abs(e['t']*.4-2*math.pi)<1e-10 and e['leak']<8e-6 and .47<e['map_dist']<.48 and .39<e['pi_dist']<.4,'cycle')
 s=t['steps']
 need([v['step']for v in s]==list(range(1051,1219)),'step sequence')
 for v in s:
  b=v['bounds']
  need(b['D']>=.05 and b['theta']<=45 and b['proj']<=2e-5 and b['jump']<5 and v.get('max_error',0)==0,'step')
  need(len(v['skin'])==4 and all(.035<m<=1 and abs(math.hypot(*a)-1)<1e-10 for a,m in v['skin']),'direction')
 idx={a['step']:a for a in t['indices']}
 need(idx[0]['peak']<math.cos(math.radians(1.5*idx[0]['theta'])) and idx[0]['values']==[0]*8,'first slice')
 need(all(idx[n]['values']==[None]*8 for n in [1302,1386,1470]),'unknown')
 ix=[1050,1092,1134,1167,1218]
 need([v['step'] for v in t['flow'] if v['step']>=1050]==ix,'samples')
 for v in t['flow']:
  n=v['step']
  if n<1050:continue
  need(idx[n]['values']==[1,-1]*4 and v['hash']==idx[n]['hash'],'links')
  if n>1050:need(s[n-1051]['max_error']==0 and s[n-1051]['sha256']==v['hash'],'state')
  need(len(v['values'])==4 and all(q['Q']<0 for q in v['values']),'sign')
 return profiles
def main():
 t=json.loads((root/'tracks.json').read_text())
 result=analyse(t)
 for k in range(5):
  x=copy.deepcopy(t)
  if k==0:x['steps'].pop(12)
  if k==1:x['steps'][5]['skin'][0][1]=0
  if k==2:x['flow'][-1]['values'][0]['Q']=1
  if k==3:x['runs'][result[0][0]]['frames'][-1]['W14_cm']=0
  if k==4:x['indices'][-1]['values']=[0]*8
  try:analyse(x)
  except ValueError:continue
  raise ValueError('mutation accepted')
 print('PASS 21 tracks, 168 step summaries, 5 negative controls',result)
if __name__=='__main__':main()
