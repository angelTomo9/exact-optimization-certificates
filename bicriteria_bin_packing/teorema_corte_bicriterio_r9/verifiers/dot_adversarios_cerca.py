#!/usr/bin/env python3
"""Perturbaciones de testigos, excluyendo toda la familia de igualdad y su relleno."""
from dot_verifica_r8 import direct,family,SEED
from random import Random
from math import gcd
from functools import reduce
from time import perf_counter_ns
from fractions import Fraction
import json

def normalize(L,x,y):
    d=reduce(gcd,(L,*x,*y));p,q=sorted((tuple(sorted(w//d for w in x)),tuple(sorted(w//d for w in y))))
    return L//d,p,q

def run():
    starts=[(11,(3,3,4,4,4,4),(5,7,7,7,7)),family(7,3),family(9,1),family(10,2),
            (6000,(503,)*4+(2723,)*8,(3253,)*8+(3953,))]
    rng=Random(SEED+1);records=[];seen=set();wit={}
    t0=perf_counter_ns()
    while len(records)<240:
        L,x,y=rng.choice(starts); x=list(x);y=list(y)
        for _ in range(rng.choice((1,1,1,2,3))):
            i=rng.randrange(len(x)+len(y)); a,j=(x,i) if i<len(x) else (y,i-len(x))
            change=rng.choice((-1,1)) if L<100 else rng.choice((-12,-4,4,12))
            a[j]=min(L,max(1,a[j]+change))
        g=normalize(L,x,y)
        if g in seen:continue
        # En la construcción normalizada existen exactamente dos tamaños
        # originales por color; el relleno, si no es vacío, añade solo 1 a X,
        # L+1 es múltiplo del factor y las demás longitudes también.
        # Un Y con >=3 tipos excluye todas las instancias de (6) y (8).
        if min(len(set(x)),len(set(y)))<3:continue
        seen.add(g);n,f,U,profile,S=direct(g,sweep=True,labels=len(records)<40 and len(x)+len(y)<=16)
        raw=dict(L=g[0],x=g[1],y=g[2],f=f,U=U,
                 losses=[(M,b,B,r) for M,(b,B,r) in profile.items() if r],
                 label_dp=len(records)<40 and len(x)+len(y)<=16)
        records.append(raw)
        for pt in raw['losses']:
            wit.setdefault(str((n,pt[0],pt[-1])),raw)
    return dict(seed=SEED+1,cases=len(records),positive=sum(v['U']>0 for v in records),
                double=sum(v['label_dp'] for v in records),milliseconds=(perf_counter_ns()-t0)//1_000_000,
                max_loss=max((u[-1] for v in records for u in v['losses']),default=0),witnesses=wit,raw=records)

if __name__=='__main__':print(json.dumps(run(),ensure_ascii=False,separators=(',',':'),sort_keys=True))
