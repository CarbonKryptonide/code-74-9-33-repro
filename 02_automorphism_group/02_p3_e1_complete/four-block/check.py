"""Integer-only certificate verification; no solver/search module required."""
from pathlib import Path
from itertools import product
from math import comb,prod
from functools import cache
import json
HERE=Path(__file__).resolve().parent
def sign(k):return (-1)**(k%2)
def quad(w,s):assert (w+s)%2==0;return sign((3*w+s)//2)
def ok(w,s,m):return s>=m and w<=s and (w+s)%2==0 and 34<=3*w+s<=70
def possible_r(w,s,G,J):
 out={'zero','p','ind'}
 if quad(w,s)==-1:out.discard('zero')
 if w%2 and J!=0:out.discard('zero')
 if G==-64 and quad(w,s)==1:out&={'zero'}
 if w%2 or J!=quad(w,s)*G:out.discard('p')
 return out
@cache
def kraw(n,k,x): # coefficient of (1+z)^(n-x)*(1-z)^x
 return sum(sign(i)*comb(x,i)*comb(n-x,k-i) for i in range(max(0,k-n+x),min(x,k)+1))
def check(data,mind,forbidden):
 w,s,G,J,r,*stage=data['args'];ns=w,17-w,s,24-s
 assert ok(w,s,mind) and (w,s) not in forbidden and r in possible_r(w,s,G,J)
 def invol(t):i,j,k,l=t;return (w-i,j,s-k,l)
 def accept(t):
  i,j,k,l=t; moving=i+j; fixed=k+l; bit=(i+k)%2
  return ok(moving,fixed,mind) and (moving,fixed) not in forbidden and not(
   r=='zero' and bit or r=='p' and bit!=moving%2 or G==-64 and quad(moving,fixed)==1 and bit)
 pairs=[]
 for t in product(*(range(n+1) for n in ns)):
  tt=invol(t)
  if t<=tt and accept(t) and accept(tt):pairs.append((t,tt))
 coeff=[0]*len(pairs);total=0
 origin=(0,0,0,0);pivot=(w,0,s,0)
 for name,mult in data['multipliers'].items():
  assert type(mult)==int
  if name.startswith('D'):
   h=tuple(map(int,name[1:].split(',')));assert len(h)==4 and all(0<=d<=n for d,n in zip(h,ns)) and (h[0]+h[2])%2==0
   exact=(sum(h)==1 or sum(h)==2 and (h[0]+h[1] in (0,2)) or h in [(w,17-w,0,0),(0,0,s,24-s)])
   assert exact or mult>=0
   # Summing both messages gives twice the same value; divide *entire*
   # Fourier equation by 2. Terms from 0,pivot restore the binomial.
   for i,(t,_) in enumerate(pairs):
    coeff[i]-=mult*prod(kraw(n,d,x) for n,d,x in zip(ns,h,t))
   total+=mult*prod(comb(n,d) for n,d in zip(ns,h))
  else:
   f,tar={
    'count':(lambda t:1,128),'p':(lambda t:sign(t[0]+t[1]),0),
    'r':(lambda t:sign(t[0]+t[2]),128 if r=='zero' else 0),
    'pr':(lambda t:sign(t[1]+t[2]),128 if r=='p' else 0),
    'G':(lambda t:quad(t[0]+t[1],t[2]+t[3]),G),
    'J':(lambda t:quad(t[0]+t[1],t[2]+t[3])*sign(t[0]+t[1]),J)}[name]
   total+=mult*(tar-f(origin)-f(pivot))
   for i,(t,tt) in enumerate(pairs):coeff[i]+=mult*(f(t)+f(tt))
 assert min(coeff,default=0)>=0 and total<0,(data['args'],min(coeff),total)
 return len(coeff),total
def peel():
 assert __debug__, 'Run without -O'
 expected={(w,s) for w in range(18) for s in range(25) if ok(w,s,9)}
 assert len(expected)==77
 for p in [HERE/'peel_-64_0.json',HERE/'peel_-32_-32.json',HERE/'peel_-32_0.json']:
  G,J=map(int,p.stem.split('_')[1:]);forb=set();n=0
  for seq,batch in enumerate(json.loads(p.read_text())):
   new=set()
   for case in batch:
    w,s=case['pivot'];assert (w,s) not in forb|new
    rr=possible_r(w,s,G,J);seen=set()
    for cert in case['certs']:
     u,v,g,j,r,*_=cert['args'];assert (u,v,g,j)==(w,s,G,J) and r not in seen
     check(cert,9,forb);seen.add(r);n+=1
    assert rr==seen,(case['pivot'],rr,seen)
    new.add((w,s))
   forb|=new
   print('verified peeling',G,J,'layer',seq,'new exclusions',len(new),'total',len(forb))
  assert forb==expected, ('incomplete covering of pivot types', expected-forb)
  print('PASS',G,J,n,'certificates: all 77 pivot types are impossible')
if __name__=='__main__':
 peel()
