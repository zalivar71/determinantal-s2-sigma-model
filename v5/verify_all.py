"""Local editorial checks. Python 3.10+ without additional dependencies."""
from pathlib import Path
import sys,hashlib,json,runpy,re,subprocess,collections
d=Path(__file__).resolve().parent
def get(n):return json.loads((d/n).read_text())
def req(ok,label):
 if not ok:raise ValueError(label)
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def source(k,path):
 files=get('sources.json')[k]['files']
 for name,h in files.items():
  f=path/name
  req(f.is_file() and not f.is_symlink() and f.resolve().parent==path.resolve() and sha(f)==h,name)
 print('PASS',k,len(files),'published files. No third-party code executed.')
def legacy(k,path):
 v=next(t for t in get('versions.json') if t['id']==k)
 orig=path.read_bytes()
 req(hashlib.sha256(orig).hexdigest()==v['original_sha256'],'original digest mismatch')
 lines=orig.splitlines(keepends=True)
 last=0;count=0
 for key,row in get('legacy-review.json').items():
  if not key.startswith(k+'/'):continue
  start,stop=row['original_lines']
  req((not last or start==last+1) and stop>=start and int(key[3:])==start,key)
  req(hashlib.sha256(b''.join(lines[start-1:stop])).hexdigest()==row['sha256'],key)
  last=stop;count+=1
 req(last==len(lines),k)
 print('PASS | original',k,count,'indexed spans')
def files():
 rows=(d/'SHA256SUMS').read_text().splitlines()
 expected={x.split('  ',1)[1]:x.split('  ',1)[0] for x in rows}
 present={}
 for f in d.rglob('*'):
  req(not f.is_symlink() and not f.name.startswith('.'),f)
  if not f.is_file() or f==d/'SHA256SUMS':continue
  name=f.relative_to(d).as_posix()
  req(f.name not in {'AGENTS.md','CLAUDE.md','GEMINI.md'} and f.suffix not in ('.ipynb','.zip'),name)
  present[name]=sha(f)
 req(len(rows)==len(expected) and present==expected,'digest mismatch or inventory change')
 print('PASS inventory',len(present))
def links():
 count=0
 for f in d.rglob('*.md'):
  for href in re.findall(r'\]\(([^()\s]*)\)',f.read_text()):
   if href.startswith(('http://','https://','mailto:')):continue
   path,_,frag=href.partition('#')
   if path and not re.search(r'\.(?:md|py|png|html|json|cpp)$|^(?:LICENSE|SHA256SUMS)$',path):continue
   dest=(f.parent/path).resolve() if path else f
   req(dest.is_relative_to(d) and dest.is_file(),(f.name,href))
   if frag and re.fullmatch(r'P\d+|crossings|cell|ring14|background|persistence|construction|s\d+\.\d+|p\d+|L\d+|Q\d+|review|[MT]-[\w-]+',frag):
    req('id="'+frag+'"' in dest.read_text(),(f.name,href))
   count+=1
 print('PASS local Markdown references',count)
def matrix():
 j=get('joint.json');tests=j['tests'];trials=j['trials'];keys=set(j['criteria'])
 req((len(tests),len(trials),len(keys),len(j['targets']))==(39,270,109,7),'test scope')
 req(all(set(x)<=keys and set(x.values())<={'+','-','~'} for x in trials.values()),'trial coding')
 req(all(x and set(x)<=keys for x in tests.values()),'criteria')
 def hits(t):return {k:[i for i,v in t.items() if all(v.get(c)=='+' for c in cs)] for k,cs in tests.items()}
 result=hits(trials)
 req(result==j['passes'] and {k:v for k,v in result.items() if v}=={'cleanbirth':['combinedinput'],'signedreturn':['out626'],'changingexcess':['trace030','trace025'],'axispass':['ax64','ax80','ax96','ax64half','ax64round'],'cellturn':['connected649'],'shortpair':['filtered74']},'joint test')
 for c in tests['cleanbirth']:
  split=dict(trials);split['combinedinput']=dict(trials['combinedinput']);split['combinedinput'][c]='~';split['other']={c:'+'}
  req(not hits(split)['cleanbirth'],'invalid cross-trial inference')
 for test in ('signedreturn','changingexcess','axispass','cellturn','shortpair'):
  for field in tests[test]:
   split={key:dict(row) for key,row in trials.items()}
   for candidate in result[test]:split[candidate][field]='~'
   split['other']={field:'+'}
   req(not hits(split)[test],'merged histories')
 req(not result['selfcycle'] and len(tests['selfcycle'])==6,'open cycle')
 mp=get('map.json');ids=set(mp['nodes'])
 req(len(ids)==len(mp['nodes'])==721 and len(mp['relations'])==1344 and set(trials)<=ids,'map inventory')
 req(all(x in ids and y in ids and t in ('uses','requires','contrast','counter','check') for x,t,y in mp['relations']),'edges')
 req(all(z['status']=='OPEN' and set(z['tests'])<=tests.keys() for z in j['targets'].values()),'attribution')
 print('PASS 39 intersections, rejected false joins, seven open goals')
def index():
 sec=get('BLIND/paths.json')['sections'];routes=get('routes.json');book=(d/'QUESTIONS.md').read_text()
 req(len(routes)==191 and len(sec)==190,'routes')
 for n,x in enumerate(routes,1):
  k=x['step'];s=sec[k]
  req(x['id']==f'Q{n:02d}' and x['scope']==s['boundary'] and x['previous']==s['prior'] and x['path']=='BLIND/'+s['file']+'#s'+k,k)
  req(all(x[t] in book for t in ('question','answer','scope','path','review')) and x['answer'],k)
 chart=(d/'reader.html').read_text()
 data=json.loads(chart.split('id="records">',1)[1].split('</script>',1)[0])
 motion=[{'h':k['h'],'points':[[n['t'],n['balls']['6'][0],n['cw'],[y[0]for y in n['loops']]]for n in k['states'][:19]]} for k in get('BLIND/motion/jr-recross.json')]
 req(data==[routes,motion],'offline reader data')
 series73=json.loads(chart.split('const tracks73=')[1].split(';')[0])
 req(series73=={k:v['frames'] for k,v in get('BLIND/survival/tracks.json')['runs'].items() if k.startswith('V73_B_')},'moving chart')
 series14=json.loads(chart.split('const ring14data=')[1].split(';')[0])
 raw=get('BLIND/survival/profiles.json')['series']
 req(series14=={k:dict(stop=a['first_fail_t'],rows=[[f[t] for t in ('t','W8_cm','r_mean','sig_z')]for f in a['frames'] if a['first_fail_t'] is None or f['t']<a['first_fail_t']])for k,a in raw.items() if a['series']=='cube' or k in ('axis_H375','axis_H250')},'ring evidence')
 req('One field. One action. How much of physics follows?' in chart and '<script src' not in chart,'cover')
 vv=get('versions.json');review=get('legacy-review.json');req(len(vv)==10 and len(review)==228,'legacy inventory')
 for z in vv:
  doc=(d/z['path']).read_text();before=doc.split('id="review"')[1].split('## Historical text')[0]
  req(z['doi'] in doc and z['concept'] in doc,z['id'])
  for code,rec in review.items():
   if not code.startswith(z['id']+'/'):continue
   row,=[part for part in before.splitlines() if '(#L'+code[3:]+')' in part]
   req(rec['reason'] in row and rec['treatment'] in row and '#s'+rec['step']+')' in row,code)
 bx=get('benchmarks.json')
 req(len(bx['records'])==33 and all(n['source'] in bx['sources'] for n in bx['records']),'measurements')
 print('PASS 191 routes, two data series, 228 historical spans, 33 benchmark records')
def check_markup(base):
 def inspect(text):
  fence=False;size=0;rows=0
  for no,line in enumerate(text.splitlines(),1):
   t=line.strip()
   if t.startswith("```"):
    fence=not fence;size=0;continue
   if fence:continue
   if '$$' in t or r'\operatorname' in t or r'\(' in t or t.startswith(r'\['):raise ValueError(('delimiter',no))
   if t.startswith('|') and t.endswith('|'):
    for m in re.finditer(r'\$`([^`]+)`\$',t):
     if re.search(r'(?<!\\)\|',m[1]):raise ValueError(('pipe',no))
    width=len(re.split(r'(?<!\\)\|',t))-2
    if size and size!=width:raise ValueError(('columns',no))
    rows+=1;size=width
   else:size=0
   if '$' in re.sub(r'\$`[^`]+`\$|`[^`]*`','',t):raise ValueError(('inline',no))
  if fence:raise ValueError('fence')
  return rows
 n=0
 for f in base.rglob('*.md'):
  try:n+=inspect(f.read_text())
  except ValueError as ex:raise ValueError(f.name,ex)
 inspect('| symbol | $`x`$ and $`y`$ |\n|---|---|\n| $`x`$ | $`y`$ |')
 for bad in ['| $`|x|`$ |','| x | y |\n| z |','$`x`', '```math\nx']:
  try:inspect(bad)
  except ValueError:continue
  raise ValueError('bad markup accepted')
 print('PASS source markup',n,'table lines and four rejected mutations')

if __name__=='__main__':
 subprocess.run([sys.executable,'-IBS','-O',str(d/'environment/audit.py')],check=True)
 subprocess.run([sys.executable,'-IBS','-O',str(d/'environment/check.py')],check=True)
 files()
 check_markup(Path(__file__).parent)
 if len(sys.argv)==4 and sys.argv[1] in ('--legacy','--source'):
  (legacy if sys.argv[1]=='--legacy' else source)(sys.argv[2],Path(sys.argv[3]))
 else:
  req(len(sys.argv)==1,'use --legacy ID FILE or --source ID DIRECTORY')
  links();matrix();index()
  runpy.run_path(str(d/'check_edition.py'))['check']()
  runpy.run_path(str(d/'check_reader.py'))['verify']()
  cell=json.loads((d/'CELL.html').read_text().split('id="records">')[1].split('</script>')[0])
  req(cell['cells']==get('BLIND/circulation/s649.json')['cells'],'cell coefficients')
  req(cell['test']=={key:get('BLIND/circulation/more649.json')[-1]['rows'][0][key] for key in ('L','Q')},'removal curve')
  runpy.run_path(str(d/'check_programme.py'))['main']()
  subprocess.run([sys.executable,'-IBS','-O','verify_all.py'],cwd=d/'BLIND',check=True)
  subprocess.run([sys.executable,'-IBS','-O','check.py'],cwd=d/'encounters',check=True)
  subprocess.run([sys.executable,'-IBS','-O','check.py'],cwd=d/'diversity',check=True)
  subprocess.run([sys.executable,'-IBS','-O',str(d/'reproduce.py'),'audit'],check=True)
  req(get('lineage/forms.json')==get('diversity/catalog.json'),'family source')
  subprocess.run([sys.executable,'-IBS','-O','check.py'],cwd=d/'lineage',check=True)
  subprocess.run([sys.executable,'-IBS','-O','measure.py'],cwd=d/'environment',check=True)
  subprocess.run([sys.executable,'-IBS','-O','check.py'],cwd=d/'response',check=True)
  subprocess.run([sys.executable,'-IBS','-O','check.py'],cwd=d/'memory',check=True)
  subprocess.run([sys.executable,'-IBS','-O','check.py'],cwd=d/'selection',check=True)
  subprocess.run([sys.executable,'-IBS','-O','check.py'],cwd=d/'return',check=True)
  subprocess.run([sys.executable,'-IBS','-O','check.py'],cwd=d/'transit',check=True)
  print('PASS 5.5.0 | integrity and scoped checks only')
