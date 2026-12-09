#!/usr/bin/env python3
"""Exact primal-dual certificate that SEP + a_max has value 56.

Requires verify_kdonut4_32combs_exact.py beside this file. Standard library only.
"""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import importlib.util
BASE=Path(__file__).with_name('verify_kdonut4_32combs_exact.py')
spec=importlib.util.spec_from_file_location('k4',BASE);k4=importlib.util.module_from_spec(spec);spec.loader.exec_module(k4)
N,_,metric,_,pid=k4.build_support();MAPS=k4.automorphisms(k4.K,N,pid);ORB=k4.edge_orbits(N,MAPS);EDGES=list(combinations(range(N),2))
zero={1,33,36,37,38,39};one={0,2,11,12,13,16,31,32,34,35,40,41,55,57,58}
cc=[2]*63
for j in zero:cc[j]=0
for j in one:cc[j]=1
edgec={e:cc[j] for j,O in enumerate(ORB) for e in O}
# Primal
z=[F(0)]*63
for j,v in {0:F(1,2),1:F(1,4),32:F(1,8),33:F(1),36:F(1,8),37:F(7,8)}.items():z[j]=v
x={e:z[j] for j,O in enumerate(ORB) for e in O}
deg=[F(0)]*N
for (u,v),q in x.items():deg[u]+=q;deg[v]+=q
assert deg==[F(2)]*N
obj=sum(F(metric[u][v])*x[(u,v)] for u,v in EDGES);assert obj==56
cut=sum(edgec[e]*x[e] for e in EDGES);assert cut==6
mc=F(k4.stoer_wagner_min_cut_int(range(N),[(u,v,int(q*8)) for (u,v),q in x.items() if q]),8);assert mc==2
# Symmetry orbits of four 10-cycle SECs and one 5-set SEC.
cycles=[{0,36,35,34,13,15,37,38,39,2},{1,3,19,20,21,6,4,18,17,16},
        {5,7,25,26,27,10,8,24,23,22},{9,11,31,32,33,14,12,30,29,28}]
def canon(S):return min(tuple(sorted(S)),tuple(sorted(set(range(N))-set(S))) )
cycle_orbit={canon({p[v] for v in cycles[0]}) for p in MAPS}
S={7,10,25,26,27}
small_orbit={canon({p[v] for v in S}) for p in MAPS}
assert len(cycle_orbit)==4 and len(small_orbit)==8
secs=[set(q) for q in sorted(cycle_orbit|small_orbit)]
assert all(sum(x[(u,v)] for u,v in EDGES if ((u in T)!=(v in T)))==2 for T in secs)
# Dual: y=1 on the second 16-vertex orbit; a_max multiplier 2;
# 1/2 on each of the 4 cycle SECs and each of the 8 5-set SECs.
un=set(range(N));vos=[]
while un:
 v=min(un);O=sorted({p[v] for p in MAPS});vos.append(O);un-=set(O)
y=[F(0)]*N
for v in vos[1]:y[v]=F(1)
for u,v in EDGES:
 rc=F(metric[u][v])-y[u]-y[v]-2*edgec[(u,v)]-F(1,2)*sum(((u in T)!=(v in T)) for T in secs)
 assert rc>=0,((u,v),rc)
 if x[(u,v)]>0:assert rc==0,((u,v),rc)
dual=2*sum(y)+6*2+2*F(1,2)*len(secs)
assert dual==56
print('PASS: SEP + a_max = 56 exactly.')
print('Primal nonzero z:',[(j,str(q)) for j,q in enumerate(z) if q])
print('Primal objective=',obj,'a_max=',cut,'min SEC=',mc)
print('Dual contributions: degree=32, a_max=12, 4 cycle SECs=4, 8 five-set SECs=8.')
print('Dual objective=',dual,'all 780 reduced costs >=0.')
