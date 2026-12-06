from search import *
from concurrent.futures import ProcessPoolExecutor
from time import monotonic
def argsr(w,s,G,J):
 for r in ['zero','p','ind']:
  if G==-64 and (Gs(w,s)==1)!=(r=='zero'):continue
  if r=='zero' and (Gs(w,s)!=1 or (w%2 and J!=0)):continue
  if r=='p' and (w%2 or J!=Gs(w,s)*G):continue
  yield r
def test(arg):
 w,s,G,J,banned,level=arg
 certs=[]
 for r in argsr(w,s,G,J):
  mo=Model(w,s,G,J,r,0,9,banned);setup(mo,level)
  rr=solve(mo)
  if rr.status!=2:return None
  p=proof(mo)
  if not p:return None
  certs.append(p)
 return {'pivot':[w,s],'certs':certs}
if __name__=='__main__':
 G,J,L=map(int,sys.argv[1:4]);where=Path(f'peel_{G}_{J}.json')
 batches=json.loads(where.read_text()) if where.exists() else []
 forbidden={tuple(p['pivot']) for b in batches for p in b}
 allbins={(w,s) for w in range(18) for s in range(25) if ok(w,s,9)}
 t0=monotonic()
 for stage in range(16):
  remain=sorted(allbins-forbidden,key=lambda x:(x[1],x[0]))
  done=[]
  for v in remain:
   result=test((*v,G,J,forbidden,L))
   if result:done.append(result)
  if not done:print('fixed point',len(remain),round(monotonic()-t0,1),flush=True);break
  batches.append(done);where.write_text(json.dumps(batches))
  forbidden.update(tuple(p['pivot']) for p in done)
  print('peel',stage,[e['pivot'] for e in done],'survive',len(allbins-forbidden),'time',round(monotonic()-t0,1),flush=True)
  if (9,9) in forbidden:break
