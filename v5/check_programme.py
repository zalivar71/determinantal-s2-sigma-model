from pathlib import Path
import json,re
root=Path(__file__).resolve().parent
def read(n):return (root/n).read_text()
def get(n):return json.loads(read(n))
def must(t):
 if not t:raise ValueError('programme consistency')
def main():
 d=get('programme.json');p=get('BLIND/paths.json')
 z=json.loads(read('FROM_FIRST_PRINCIPLES.html').split('id="data">')[1].split('</script>')[0])
 must(z['paths']==p and z['domains']==d['domains'] and len(d['domains'])==16 and len(d['ledger'])==9)
 must(z['routes']=={r['id']:{'step':r['step']}for r in get('routes.json')})
 s=p['sections'];seen=set()
 def visit(n,path):
  must(n not in path and n in s)
  if n in seen:return
  a=s[n];must(bool(a['prior'])==(n!='0.1') and set(a['regime'])<=p['regimes'].keys())
  for k in a['prior']:visit(k,path+[n])
  seen.add(n)
 for n in s:visit(n,[])
 for n,r in enumerate(d['domains'],1):
  key=r['id'];must(key==f'P{n:02d}'and r['status']=='OPEN' and r['questions'] and set(r['cost'])<=d['ledger'].keys())
  must(all('OPEN_PROBLEMS.md#'+key in read(f)for f in ['README.md','ASSUMPTIONS.md']))
  chunk=read('OPEN_PROBLEMS.md').split('id="'+key+'"')[1].split('<a id=')[0]
  must(all(r[k].lower() in chunk.lower() for k in 'name result gap limit test close positive negative'.split()))
  must(all(q in z['routes'] and 'QUESTIONS.md#'+q in chunk for q in r['questions']))
 print('PASS 16 open problems, 9 input classes, graph rooted at 0.1,',len(seen),'sections')
if __name__=='__main__':main()
