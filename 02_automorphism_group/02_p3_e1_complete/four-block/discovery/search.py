from math import comb,prod
from itertools import product
from functools import lru_cache
import numpy as np
from scipy.optimize import linprog
import json,sys,os
from fractions import Fraction
from pathlib import Path
def cn(n,k):return comb(n,k) if 0<=k<=n else 0
@lru_cache(None)
def K(n,h,i):return sum((-1)**j*cn(i,j)*cn(n-i,h-j) for j in range(h+1))
def ok(w,s,m):return m<=s and w<=s and 34<=3*w+s<=70 and (w+s)%2==0
def Gs(w,s):return 1-2*((3*w+s)//2%2)
class Model:
 def __init__(self,w,m,G,J,r,stage=0,md=None,ban=()):
  self.ns=ns=(w,17-w,m,24-m)
  self.ws=w,m,G,J,r,stage
  self.bins=bins=[]
  def twist(i,j,k,l):return (i+k)%2
  def admiss(t):
   i,j,k,l=t
   a,b=i+j,k+l
   if not ok(a,b,m if md is None else md) or (a,b) in ban:return False
   if stage>=1 and m==10 and (a,b)==(10,10):return False
   if r=='zero' and twist(*t):return False
   if r=='p' and twist(*t)!=a%2:return False
   if G==-64 and Gs(a,b)==1 and twist(*t):return False # isotropic iff radical, so if an evaluated vector has q=0 it is orthogonal to pivot
   return True
  for t in product(*(range(n+1) for n in ns)):
   i,j,k,l=t
   tt=(w-i,j,m-k,l)
   if t<=tt and admiss(t) and admiss(tt):bins.append((t,tt))
  self.rows={}
  def add(name,fn,tot):
   B=tot-fn((0,0,0,0))-fn((w,0,m,0)); v=[fn(x)+fn(y) for x,y in bins]
   self.rows[name]=(v,B,True)
  add('count',lambda t:1,128)
  add('p',lambda t:(-1)**((t[0]+t[1])%2),0)
  add('G',lambda t:Gs(t[0]+t[1],t[2]+t[3]),G)
  add('J',lambda t:Gs(t[0]+t[1],t[2]+t[3])*(-1)**((t[0]+t[1])%2),J)
  add('r',lambda t:(-1)**twist(*t),128 if r=='zero' else 0)
  add('pr',lambda t:(-1)**(twist(*t)+(t[0]+t[1])%2),128 if r=='p' else 0)
 def dual(self,h):
  ns=self.ns;bins=self.bins
  v=[-prod(K(n,x,z) for n,x,z in zip(ns,h,t)) for t,tt in bins]
  b=prod(cn(n,x) for n,x in zip(ns,h))
  eq=sum(h)==1 or (sum(h)==2 and (sum(h[:2])==2 or sum(h[2:])==2)) or h in [(*ns[:2],0,0),(0,0,*ns[2:])]
  return v,b,eq
 def loadd(self,h):
  k='D'+','.join(map(str,h))
  if k not in self.rows:self.rows[k]=self.dual(h)
def setup(model,level):
 ns=model.ns
 for h in product(*(range(min(n,level)+1) for n in ns)):
  if (h[0]+h[2])%2 or not 1<=sum(h)<=level:continue
  for f,g in [(0,0),(1,0),(0,1),(1,1)]:
   hh=tuple((n-i if (f if a<2 else g) else i) for a,(n,i) in enumerate(zip(ns,h)))
   if (hh[0]+hh[2])%2==0:model.loadd(hh)
def arr(model):
 rows=list(model.rows.values());M=np.array([v for v,b,e in rows],float);B=np.array([b for v,b,e in rows],float);E=np.array([e for v,b,e in rows])
 S=np.maximum(1.,np.maximum(np.abs(M).max(axis=1),np.abs(B)))
 return M/S[:,None],B/S,E,S
def solve(model):
 M,B,E,S=arr(model); ret=linprog(np.zeros(len(model.bins)),M[~E],B[~E],M[E],B[E],bounds=(0,None),method='highs')
 return ret
def proof(model):
 M,B,E,S=arr(model); L=len(M)
 A=np.vstack((M,-M[E]));b=np.concatenate((B,-B[E]));s=np.concatenate((S,S[E]))
 rr=linprog(b,A_ub=np.vstack((-A.T,np.ones(len(b)))),b_ub=[0]*len(model.bins)+[1],method='highs')
 if not rr.success or rr.fun>=0:return None
 names=list(model.rows)
 for digits in [14,19,25]:
  x=[round(v/z*10**digits) for v,z in zip(rr.x,s)]
  j=0
  for i,ee in enumerate(E):
   if ee:x[i]-=x[L+j];j+=1
  mx={n:int(z) for n,z in zip(names,x) if z}
  combo=[sum(q*model.rows[n][0][i] for n,q in mx.items()) for i in range(len(model.bins))]
  mx['count']=mx.get('count',0)+(-min(combo)+1)//2 if min(combo)<0 else mx.get('count',0)
  rhs=sum(q*model.rows[n][1] for n,q in mx.items())
  if rhs<0:return {'args':model.ws,'multipliers':mx}
if __name__=='__main__':
 from time import monotonic
 start=monotonic()
 for m,w in [(9,9),(10,8),(10,10)]:
  for G,J in [(-64,0),(-32,0),(-32,-32)]:
   for r in ['zero','p','ind']:
    if G==-64 and (Gs(w,m)==1)!=(r=='zero'):continue
    if r=='zero' and Gs(w,m)!=1:continue # q|rad=0
    if r=='p' and (w%2 or J!=Gs(w,m)*G):continue
    if r=='ind' and G==-64 and J==0 and Gs(w,m)==1:continue
    stage=int(sys.argv[2]) if len(sys.argv)>2 else 0
    if stage and (w!=8 or m!=10):continue
    model=Model(w,m,G,J,r,stage);level=int(sys.argv[1]) if len(sys.argv)>1 else 4;setup(model,level)
    ret=solve(model);print(round(monotonic()-start,1),model.ws,'nrows ncols',len(model.rows),len(model.bins),ret.status,flush=True)
    if ret.status==2:
     cert=proof(model)
     if cert:Path('cert_'+'_'.join(map(str,model.ws))+'.json').write_text(json.dumps(cert))
