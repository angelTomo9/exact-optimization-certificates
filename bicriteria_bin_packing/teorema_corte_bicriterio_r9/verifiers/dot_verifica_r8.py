#!/usr/bin/env python3
"""Ronda 8: verificación independiente, Python 3.10+ sin dependencias.

Unidades enteras exactas; admite entradas racionales escalando a enteros.
El motor no recibe r ni M; calcula el perfil por b a partir de las piezas.
El JSON contiene frentes y resultados brutos. La prueba general está en el informe.
"""
from argparse import ArgumentParser
from bisect import bisect_right
from collections import Counter
from decimal import Decimal
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement, product
from math import lcm
from random import Random
from time import perf_counter_ns
import json
import platform
import sys

SEED = 16122026
INF = 10**15
# Entradas cap, X, Y. Los tipos (color,longitud) no se fusionan entre colores.
def integral(cap, x, y):
    if not x or not y or cap <= 0 or any(not 0 < w <= cap for w in (*x,*y)):
        raise ValueError('Capacidad positiva, dos colores no vacíos; longitudes en (0,L].')
    den = lcm(*(Fraction(w).denominator for w in (cap,*x,*y)))
    return int(den*cap), tuple(int(den*w) for w in x), tuple(int(den*w) for w in y)

class Counts:
    """Patrones factibles de una barra. DP por vector de cantidades.
    Guarda todos los números de barras alcanzables con su mínimo de mixtas."""
    def __init__(self, cap, x, y):
        cap,x,y=integral(cap,x,y)
        d=Counter([(0,w) for w in x]+[(1,w) for w in y])
        self.keys=tuple(sorted(d,key=lambda k:(-k[1],k[0])))
        self.count=tuple(d[k] for k in self.keys)
        self.n=len(x)+len(y)
        s=len(self.keys)
        self.pats=[[] for i in range(s)]
        def gen(i,left,v,cols,first):
            if i==s:
                if first is not None:
                    self.pats[first].append((v,cols==3))
                return
            c,w=self.keys[i]
            for z in range(min(left//w,self.count[i])+1):
                gen(i+1,left-w*z,v+(z,),cols|((1<<c) if z else 0),
                    (i if first is None else first) if z else first)
        gen(0,cap,(),0,None)
        self.parent={}
        @lru_cache(maxsize=None)
        def dp(rem):
            N=sum(rem)
            if not N: return (0,)
            i=next(i for i,v in enumerate(rem) if v)
            vals=[INF]*(N+1)
            for p,mi in self.pats[i]:
                rest=tuple(a-b for a,b in zip(rem,p))
                if min(rest)<0: continue
                prev=dp(rest)
                for k,v in enumerate(prev,1):
                    if v+mi<vals[k]:
                        vals[k]=v+mi
                        self.parent[rem,k]=p
            return tuple(vals)
        self.dp=dp
    def frontier(self):
        f=[];best=INF
        for b,m in enumerate(self.dp(self.count)):
            if m<best:f.append((b,m));best=m
        return tuple(f[::-1])
    def plan(self,b):
        rem=self.count
        ans=[]
        while any(rem):
            p=self.parent[rem,b]
            ans.append(tuple((('Y' if c else 'X'), w) for z,(c,w) in zip(p,self.keys) for _ in range(z)))
            rem=tuple(a-d for a,d in zip(rem,p));b-=1
        assert b==0
        return tuple(ans)

class Labels:
    """Otro algoritmo: DP de subconjuntos de piezas etiquetadas.
    El estado registra cuántos pares (b,m) son alcanzables. No usa Counts."""
    def __init__(self,cap,x,y):
        cap,x,y=integral(cap,x,y)
        weights=x+y
        n=len(weights); B=(1<<n)-1; X=(1<<len(x))-1; Y=B^X
        load=[0]*(B+1)
        patterns=[[] for i in range(n)]
        mixed=[0]*(B+1)
        for mask in range(1,B+1):
            p=mask&-mask;idx=p.bit_length()-1
            L=load[mask]=load[mask^p]+weights[idx]
            if L<=cap:
                patterns[idx].append(mask)
                mixed[mask]=int(bool(X&mask) and bool(Y&mask))
        @lru_cache(maxsize=None)
        def f(rem):
            if not rem:return (1,)
            i=(rem&-rem).bit_length()-1
            vals=[0]*(rem.bit_count()+1)
            for p in patterns[i]:
                if p&rem!=p:continue
                for b,S in enumerate(f(p^rem),1):vals[b]|=S<<mixed[p]
            return tuple(vals)
        self.f=f;self.full=B
    def frontier(self):
        out=[];best=INF
        for b,S in enumerate(self.f(self.full)):
            if S:
                m=(S&-S).bit_length()-1
                if m<best:out.append((b,m));best=m
        return tuple(out[::-1])

def supported(front):
    # Intersección de las desigualdades b+lambda*m<=B+lambda*M,
    # incluidas las fronteras cerradas e intervalos degenerados.
    out={}
    for b,m in front:
        lo=max([Fraction(0)]+[Fraction(b-B,M-m) for B,M in front if M>m])
        hi=min([Fraction(B-b,m-M) for B,M in front if M<m],default=None)
        if hi is None or lo<=hi:out[b,m]=(lo,hi)
    return out

def supported_by_sweep(front):
    # Independiente: todas las ponderaciones de cruce, el 0 y un punto
    # de cada intervalo abierto, incluido el intervalo no acotado.
    crit=sorted({Fraction(0)}|{Fraction(b-B,M-m) for b,m in front for B,M in front if M>m and b>B})
    sweep=crit+[(x+y)/2 for x,y in zip(crit,crit[1:])]+[crit[-1]+1]
    out=set()
    for c in sweep:
        vals={p:p[0]+c*p[1] for p in front};lo=min(vals.values())
        out.update(p for p,v in vals.items() if v==lo)
    return out

def u_max(n):return max(0,(n-6)//5)
def r_max(n,M):return max(0,min((n-6)//5,(M-1)//2,n-2*M-2))
def ratio_max(n,M):
    R=r_max(n,M)
    return 1+Fraction(R,max(M+2,2*R+4))

def profile(n,front,sweep=False):
    assert front[0][1]==0
    assert all(1<=b<=n and 0<=m<=b and b+m<=n for b,m in front)
    assert all(b-B==1 and M-m>=(1 if j==0 else 2) for j,((b,m),(B,M)) in enumerate(zip(front,front[1:])))
    ws=supported(front)
    if sweep:assert ws.keys()==supported_by_sweep(front)
    U=len(front)-len(ws)
    assert U<=u_max(n)
    out={}
    for M in range(n+1):
        star=min(b for b,m in front if m<=M)
        bS=min(b for b,m in ws if m<=M)
        r=bS-star
        assert 0<=r<=min(U,r_max(n,M))
        assert Fraction(bS,star)<=ratio_max(n,M)
        if r:
            assert M>=2*r+1 and star>=max(M+2,2*r+4)
            assert n>=max(5*r+6,2*M+r+2)
        out[M]=(star,bS,r)
    return U,out

def family(M,r):
    assert r>=1 and M>=2*r+1
    t=r+1;C=max(M+1,2*t+1)
    return 2*t+3,(1,)*t+(t+1,)*(C-1),(t+2,)*(C-1)+(t+3,)

def pad(ins,h):
    L,x,y=ins
    return (h+1)*L+h,tuple((h+1)*w for w in x)+(1,)*h,tuple((h+1)*w for w in y)

def direct(ins,sweep=False,labels=False):
    L,x,y=ins;n=len(x)+len(y); solver=Counts(L,x,y); f=solver.frontier()
    if labels:assert Labels(L,x,y).frontier()==f,(L,x,y,f)
    U,pr=profile(n,f,sweep)
    return n,f,U,pr,solver

def timed(fn):
    a=perf_counter_ns(); res=fn()
    return (perf_counter_ns()-a)//1_000_000,res

def family_grid():
    raw=[]; reached={}
    for r in range(1,9):
        for M in range(2*r+1,25):
            for h in range(5):
                ins=pad(family(M,r),h)
                t=r+1;C=max(M+1,2*t+1);k=C-1-2*t;s=(k+1)//2
                n,f,u,pr,_=direct(ins,sweep=True,labels=False)
                assert n==max(5*r+6,2*M+r+2)+h
                expected=tuple((C+t+s-q,max(0,k-2*(s-q)) if q<=s else k+2*(q-s)+1) for q in range(s+t+1))
                assert f==expected and list(supported(f))==list(expected[:s+1])+[expected[-1]]
                assert pr[M]==(C+1,C+t,r)
                assert Fraction(pr[M][1],pr[M][0])==1+Fraction(r,max(M+2,2*r+4))
                reached.setdefault((n,M),set()).add(r)
                raw.append(dict(n=n,M=M,r=r,h=h,k=k,L=ins[0],x=ins[1],y=ins[2],U=u,
                                f=f,profile=pr[M]))
    controls={}
    for n,M,R in [(21,7,3),(21,8,3),(21,9,1),(21,10,0),(11,3,1),(12,4,1),(12,5,0)]:
        assert r_max(n,M)==R
        if R:
            ins=pad(family(M,R),n-len(family(M,R)[1])-len(family(M,R)[2]))
            _,f,u,p,_=direct(ins,sweep=True,labels=n<=12)
            assert p[M][2]==R and Fraction(p[M][1],p[M][0])==ratio_max(n,M)
        else:
            ins=(1,(1,),(1,)*(n-1));_,f,u,p,_=direct(ins)
            assert p[M][2]==0
        controls[f'{n},{M}']=dict(r=R,ratio=str(ratio_max(n,M)),f=f,profile=p[M],instance=ins)
    return dict(cases=len(raw),different_n_M=len(reached),max_n=max(x['n'] for x in raw),
                covers_all_formula_losses_in_range=sum(
                    set(range(1,r_max(n,M)+1))<=rs for (n,M),rs in reached.items()),
                cases_raw=raw,controls=controls)

def exhaustive():
    # Todas las parejas de multiconjuntos, módulo intercambio X/Y.
    # No etiqueta como diferentes instancias las permutaciones de las piezas.
    summary=[];wit={};raw=[]
    for L,N in [(3,9),(4,9),(5,9),(6,9),(7,8)]:
        C={j:list(combinations_with_replacement(range(1,L+1),j)) for j in range(1,N)}
        hist=Counter();tot=0
        for n in range(2,N+1):
            for i in range(1,n//2+1):
                # Si los tamaños de X/Y son distintos se fija el pequeño en X.
                for ia,x in enumerate(C[i]):
                    for y in C[n-i][ia if 2*i==n else 0:]:
                        sz,f,u,pr,_=direct((L,x,y))
                        tot+=1;hist[n,u]+=1
                        if u:wit.setdefault((L,n),dict(x=x,y=y,f=f,pr=pr))
                        raw.append([L,n,x,y,f])
        summary.append(dict(L=L,max_n=N,count=tot,hist=[[*p,k] for p,k in sorted(hist.items())]))
    return dict(summary=summary,raw=raw)

def random_checks():
    rng=Random(SEED);raw=[];pos=[]
    for i in range(2400):
        n=rng.randrange(2,15);j=rng.randrange(1,n)
        if i%2:
            L=rng.randrange(8,15)
            w=tuple(rng.choice((L//3,L//3+1,L//2+1,L-1)) for _ in range(n))
        else:
            L=rng.randrange(3,30)
            w=tuple(rng.randint(1,L) for _ in range(n))
        ins=L,w[:j],w[j:]
        _,f,U,pr,_=direct(ins,sweep=True,labels=i<650 or i>=2300)
        row=dict(i=i,L=L,x=w[:j],y=w[j:],f=f,U=U,
                 supports=[list(p) for p in supported(f)],
                 losses=[(M,b,B,r) for M,(b,B,r) in pr.items() if r])
        raw.append(row)
        if U:pos.append(row)
    return dict(seed=SEED,count=len(raw),double=750,positive=len(pos),raw=raw)

def adversaries():
    cases={
        '11_original':(11,(3,3,4,4,4,4),(5,7,7,7,7)),
        'corte_mm':(6000,(503,)*4+(2723,)*8,(3253,)*8+(3953,)),
        'empates':(10,(4,)*4,(6,)*4),
        'racionales':(Fraction(11,3),(Fraction(1),)*2+(Fraction(4,3),)*4,(Fraction(5,3),)+(Fraction(7,3),)*4),
        'impar':family(12,2),
        'par':family(13,2),
    }
    out={}
    for key,ins in cases.items():
        n,f,u,p,S=direct(ins,sweep=True,labels=len(ins[1])+len(ins[2])<=14)
        L,x,y=integral(*ins)
        w=supported(f)
        row=dict(n=n,U=u,instance=dict(L=L,x=x,y=y),frontier=f,profile=p,
                 supported=[dict(point=[b,m],lo=str(l),hi=str(a) if a is not None else 'inf') for (b,m),(l,a) in w.items()])
        for m,(b,B,r) in p.items():
            if not r:continue
            pp=S.plan(b); qq=S.plan(B)
            for plan,s,capm in [(pp,b,m),(qq,B,m)]:
                assert len(plan)==s
                assert Counter((c,z) for bar in plan for c,z in bar)==Counter([('X',z) for z in x]+[('Y',z) for z in y])
                assert all(sum(z for c,z in bar)<=L for bar in plan)
                assert sum(len({c for c,w0 in bar})==2 for bar in plan)<=capm
            if 'plans' not in row:row['plans']={}
            row['plans'][m]=dict(optimo=pp,soportado=qq)
        out[key]=row
    assert out['corte_mm']['profile'][7]==(10,13,3)
    assert out['11_original']['frontier']==out['racionales']['frontier']
    assert len(out['empates']['supported'])==3
    return out

def main():
    a=ArgumentParser(description=__doc__)
    a.add_argument('--mode',choices=('all','quick'),default='all')
    a.add_argument('--output',default=None,help='Ruta del JSON detallado; sin ella se escribe en stdout.')
    options=a.parse_args()
    meta=dict(python=sys.version.split()[0],platform=platform.platform(),seed=SEED,modo=options.mode)
    design=[('adversarios',adversaries),('familia',family_grid)]
    if options.mode=='all':design.extend([('aleatorias',random_checks),('exhaustivas',exhaustive)])
    out=dict(meta=meta,results={})
    for key,fn in design:
        ms,blob=timed(fn)
        out['results'][key]=dict(milliseconds=ms,data=blob)
        print(f'{key}: OK en {ms/1000:.3f} s',file=sys.stderr,flush=True)
    js=json.dumps(out,ensure_ascii=False,separators=(',',':'),sort_keys=True)
    if options.output:
        with open(options.output,'w',encoding='utf-8') as f:f.write(js+'\n')
    else:print(js)

if __name__=='__main__':main()
