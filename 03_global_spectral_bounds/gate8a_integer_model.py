"""Exact, unprojected integer feasibility for any Gate 8A genus, in quantifier-free Presburger arithmetic.

--h 7 --g0 -256 --t 0 --seconds 10 [--b3 0] [--wmax 50]
--demo replays the integer B3=0 witness, then searches the full unpinned genus.
The solver time limit starts after model generation/parsing. --wmax means exact maximum.
"""
from collections import Counter,defaultdict
from itertools import combinations,combinations_with_replacement
from math import comb,gcd
from pathlib import Path
import argparse,json,sys,time
import gate8a_planes as pl
import gate8a_cosets as cs

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'gate8a_z3'))
import z3

W=pl.WEIGHTS
OUT=ROOT/'gate8a_integer_model.json'

def add(items):
    terms=[str(k) for k in items if str(k)!='0']
    return ('(+ '+' '.join(terms)+')' if len(terms)>1 else terms[0] if terms else '0')

def lin(terms,const=0):
    return add([str(const)]+[str(k) if a==1 else f'(* {a} {k})'
                            for k,a in terms if a and k!='0'])

def swap(z,r):
    lo=sum(1<<i for i in range(0,r,2))
    return ((z&lo)<<1)|((z>>1)&lo)

class IntegerModel:
    def __init__(self,h,g0,t,b3=None,wmax=None):
        if h not in (1,3,5,7) or g0 not in (0,1<<((9+h)//2),-(1<<((9+h)//2))):
            raise ValueError('Invalid hull or quadratic sum')
        if wmax is not None and wmax not in W:raise ValueError('Invalid maximum weight')
        self.h,self.g0,self.t=h,g0,t
        self.nh=1<<h
        self.size=1<<(9-h)
        self.text=[];self.names=set();self.nconstraints=0
        self.X={};self.columns={}
        self.triples=[tr for tr in combinations_with_replacement(W,3) if pl.triple_ok(75,tr)]
        if not 0<=t<=cs.tmax(h):
            self.enforce('false')
            return
        for w in W:self.var(pl.A(w),lo=0,hi=511)
        for tr in self.triples:self.var(pl.P(tr),lo=0,hi=43435)
        for rows in (pl.base_rows(),pl.split_rows()):
            for _,co,sense,b in rows:
                self.row(co,sense,b)
        if b3 is not None:
            self.row({pl.A(w):pl.kt(75)[3][w] for w in W},'eq',512*b3-comb(75,3))
        if wmax is not None:
            self.row({pl.A(wmax):1},'ge',1)
            self.row({pl.A(w):1 for w in W if w>wmax},'eq',0)
        self.pairs()
        self.split_divisibility()
        self.quotients()
        if h==1 and 75-t in W and cs.hull_ok(h,g0,t,75-t):
            self.distinguished_mark()

    def enforce(self,s):
        self.text.append('(assert '+s+')');self.nconstraints+=1

    def var(self,key,lo=None,hi=None,boolean=False):
        if key in self.names:return key
        self.names.add(key)
        self.text.append(f'(declare-const {key} '+('Bool)' if boolean else 'Int)'))
        if lo is not None:self.enforce(f'(>= {key} {lo})')
        if hi is not None:self.enforce(f'(<= {key} {hi})')
        return key

    def define(self,key,expr):
        self.var(key);self.enforce(f'(= {key} {expr})')
        return key

    def row(self,co,sense,b):
        op='=' if sense in ('eq','=') else '>='
        self.enforce(f'({op} {lin(co.items())} {b})')

    def divisible(self,co,b,m):
        # gcd and small residues shorten the exact congruence.
        b%=m
        co={k:(v+m//2)%m-m//2 for k,v in co.items() if v%m and k!='0'}
        g=gcd(m,b,*co.values())
        if g==m:return
        e=lin(((k,v//g) for k,v in co.items()),b//g)
        self.enforce(f'(= (mod {e} {m//g}) 0)')

    def pairs(self):
        bits={}
        for w in W:
            bits[w]=[self.var(f'b{w}_{j}',boolean=True) for j in range(9)]
            self.enforce(f'(= {pl.A(w)} '+add(f'(ite {b} {1<<j} 0)' for j,b in enumerate(bits[w]))+')')
        pc=defaultdict(Counter)
        for tr in self.triples:
            for uv in combinations(tr,2):pc[uv][pl.P(tr)]+=1
        for u,v in combinations_with_replacement(W,2):
            # A_u*A_v, with one constant-bounded Boolean disjunction per bit.
            prod=add(f'(ite {bit} (* {1<<j} {pl.A(v)}) 0)' for j,bit in enumerate(bits[u]))
            count=lin(pc[u,v].items())
            lhs=f'(+ (* 2 {count}) {pl.A(u)})' if u==v else count
            self.enforce(f'(= {lhs} {prod})')

    def split_divisibility(self):
        for w,terms in pl.terms().items():
            for i in range(9):
                for j in range(9-i):
                    m=512>>(i+j)
                    co={k:mult*(comb(a,i)+comb(w-a,i))*comb(b,j) for k,mult,a,b in terms}
                    co[pl.A(w)]=(int(i==0)+comb(w,i))*int(j==0)
                    self.divisible(co,0,m)
        # In the bivariate binomial expansion each (i,j) moment enters with
        # a factor (-2)^(i+j); higher total degrees are automatically 0 mod 512.

    def fourier(self,base,tag):
        # Hadamard butterflies produce all ordinary dot-character sums.
        prev=list(base);r=9-self.h
        for k in range(r):
            new=['0']*self.size
            for z in range(self.size):
                if z&(1<<k):continue
                a,b=prev[z],prev[z+(1<<k)]
                if b=='0':
                    new[z]=new[z+(1<<k)]=a
                else:
                    new[z]=self.define(f'F{tag}_{k}_{z}',f'(+ {a} {b})')
                    new[z+(1<<k)]=self.define(f'F{tag}_{k}_{z+(1<<k)}',f'(- {a} {b})')
            prev=new
        return [prev[swap(b,r)] for b in range(self.size)]

    def quotients(self):
        h,g0,t,nh,size=self.h,self.g0,self.t,self.nh,self.size
        r=9-h
        c=['0']
        for b in range(1,size):
            v=self.var(f'c{b}',boolean=True)
            self.columns[b]=v
            c.append(f'(ite {v} 1 0)')
        self.enforce(f'(= {add(c)} {t})')
        first=self.fourier(c,'c')
        for z in range(size):
            for w in W:
                if (z==0 and not cs.hull_ok(h,g0,t,w)) or (g0 and w//2%2!=cs.q(z,r,g0<0)):
                    continue
                v=self.var(f'X{z}_{w}',lo=0,hi=nh)
                self.X[z,w]=v
            support={w:v for w in W if (v:=self.X.get((z,w)))}
            self.row({v:1 for v in support.values()},'eq',nh-int(z==0))
            if not g0:self.row({v:1 for w,v in support.items() if w%4==2},'eq',nh//2)
            if z and 34 in support:self.enforce(f'(=> c{z} (= {support[34]} 0))')
            mean=lin(((v,75-2*w) for w,v in support.items()),75*int(z==0))
            self.enforce(f'(= {mean} (* {nh} {first[z]}))')
        spec={}
        for w in W:
            col=[self.X.get((z,w),'0') for z in range(size)]
            self.enforce(f'(= {pl.A(w)} {add(col)})')
            self.enforce(f'(= {lin(pl.marked_syndrome_row(w,0).items())} (* 512 {col[0]}))')
            selected=add(f'(ite c{z} {col[z]} 0)' for z in range(1,size) if col[z]!='0')
            self.enforce(f'(= {lin(pl.marked_syndrome_row(w,1).items())} (* 512 {selected}))')
            spec[w]=self.fourier(col,'w'+str(w))
        for b in range(size):
            # Fourier of X[z,0]=delta(z,0) is identically 1.
            for j in range(2,38):
                e=lin(((spec[w][b],pl.kt(75)[j][w]) for w in W),comb(75,j))
                self.enforce(f'(>= {e} 0)')
                if j==2:self.enforce(f'(<= {e} {512*37 if b else 0})')
            for j in range(9):
                self.divisible({spec[w][b]:comb(w,j) for w in W if spec[w][b]!='0'},int(j==0),512>>j)
        n=75-t
        hull={w:v for (z,w),v in self.X.items() if not z}
        for j in range(1,n//2+1):
            e=lin(((v,pl.kt(n)[j][w]) for w,v in hull.items()),comb(n,j))
            self.enforce(f'(>= {e} 0)')
        for j in range(h):
            self.divisible({v:comb(w,j) for w,v in hull.items()},int(j==0),nh>>j)

    def distinguished_mark(self):
        from gate8a_discrete import cells,hullrows
        t=self.t;s=75-t
        for a,b,key in cells(t):self.var(key,lo=0,hi=255)
        for _,co,sense,rhs in hullrows(t):self.row(co,sense,rhs)
        # Integrality of the individual hull mark transform; subtract from the
        # integral aggregate to obtain integrality of the remaining marks.
        for i in range(9):
            for j in range(9-i):
                co={v:(comb(a,i)+comb(s-a,i))*comb(b,j) for a,b,v in cells(t)}
                self.divisible(co,(int(i==0)+comb(s,i))*int(j==0),512>>(i+j))

def pin(m,rec):
    A={int(w):n for w,n in rec['parent_weights'].items()}
    P={pl.P((i,j,k)):n for i,j,k,n in rec['planes']}
    Q=[{int(w):n for w,n in row.items()} for row in rec['quotient']]
    sel=set(rec.get('selected',[]))
    for w in W:m.enforce(f'(= {pl.A(w)} {A.get(w,0)})')
    for t in m.triples:
        v=pl.P(t);m.enforce(f'(= {v} {P.get(v,0)})')
    for (z,w),v in m.X.items():m.enforce(f'(= {v} {Q[z].get(w,0)})')
    for b,v in m.columns.items():m.enforce(v if b in sel else '(not '+v+')')

def run(h,g0,t,seconds,b3=None,wmax=None,replay=None):
    start=time.monotonic()
    model=IntegerModel(h,g0,t,b3,wmax)
    if replay:pin(model,replay)
    solver=z3.SolverFor('QF_LIA')
    solver.set(timeout=round(1000*seconds))
    solver.from_string('\n'.join(model.text))
    t0=time.monotonic()
    status=solver.check()
    out=dict(h=h,G0=g0,t=t,b3_filter=b3,wmax_filter=wmax,pinned=bool(replay),solver='Z3 '+z3.get_version_string(),
             status=str(status).upper(),constraints=model.nconstraints,variables=len(model.names),
             setup_seconds=round(t0-start,3),solver_seconds=round(time.monotonic()-t0,3),limit_seconds=seconds)
    if status==z3.unknown:out['reason']=solver.reason_unknown()
    if status==z3.sat:
        from gate8a_integral_verify import pack,verify_record
        ans=solver.model()
        def value(name):return ans.eval(z3.Int(name),model_completion=True).as_long()
        E=[{} for _ in range(model.size)];E[0][0]=1
        for (z,w),v in model.X.items():
            n=value(v)
            if n:E[z][w]=n
        selected=[b for b,v in model.columns.items() if z3.is_true(ans.eval(z3.Bool(v)))]
        values={pl.P(tr):value(pl.P(tr)) for tr in model.triples}
        record=pack(h,g0,E,values,selected)
        if h==1:
            # The distinguished mark refines the projected table. Native-grid
            # recheck in all genera plus these outside the named catalog.
            from gate8a_discrete import check_mark,cells
            from fractions import Fraction
            vals={k:Fraction(value(k)) for k in model.names if k.startswith(('T','A','P'))}
            check_mark(vals,t,integral=True)
            record['hull_mark_cells']=[[a,b,int(vals[v])] for a,b,v in cells(t) if vals[v]]
        out['plane_verification']=verify_record(record)
        out['witness']=record
    return out

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--h',type=int,default=7);ap.add_argument('--g0',type=int,default=-256)
    ap.add_argument('--t',type=int,default=0);ap.add_argument('--b3',type=int);ap.add_argument('--wmax',type=int)
    ap.add_argument('--seconds',type=float,default=10);ap.add_argument('--demo',action='store_true')
    ap.add_argument('--replay',action='store_true',help='Bind the known h=7, G0=-256, t=0 B3=0 witness')
    opt=ap.parse_args()
    if opt.seconds<=0:ap.error('--seconds must be positive')
    if opt.replay and (opt.h,opt.g0,opt.t)!=(7,-256,0):ap.error('--replay uses the h=7 anisotropic witness')
    witness=json.loads((ROOT/'gate8a_lattice_b3zero.json').read_text()) if opt.demo or opt.replay else None
    if opt.demo:
        runs=[run(7,-256,0,max(60,opt.seconds),replay=witness),run(7,-256,0,opt.seconds)]
        # Exercise selected, non-symmetric cosets in a second positive control.
        catalog=json.loads((ROOT/'gate8a_integral_catalog.json').read_text())
        case=next(r for r in catalog if r['h']==3 and r['g0']==-64 and r['t']==1)
        case['parent_weights']=dict(sum((Counter(q) for q in case['quotient']),Counter()))
        runs.append(run(3,-64,1,max(20,opt.seconds),replay=case))
        OUT.write_text(json.dumps(runs,indent=2)+'\n',encoding='utf8')
        print([{k:v for k,v in r.items() if k!='witness'} for r in runs])
    else:print(json.dumps(run(opt.h,opt.g0,opt.t,opt.seconds,opt.b3,opt.wmax,witness),indent=2))
