#!/usr/bin/env python3
"""Exact certificate that the symmetric optimum face after a_max has dimension 4.

Requires verify_kdonut4_32combs_exact.py beside this file. The script uses
Fraction arithmetic for all primal checks and exact SEC min-cuts. SymPy is used
only for an exact rational rank calculation of five points / the active system.
"""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import importlib.util
import sympy as sp
BASE=Path(__file__).with_name('verify_kdonut4_32combs_exact.py')
spec=importlib.util.spec_from_file_location('k4',BASE);k4=importlib.util.module_from_spec(spec);spec.loader.exec_module(k4)
N,_,metric,_,pid=k4.build_support();MAPS=k4.automorphisms(k4.K,N,pid);ORB=k4.edge_orbits(N,MAPS);EDGES=list(combinations(range(N),2))
A,B=k4.base_combs(k4.K,N,pid);C1=(0x10000300,0xA00,0x30000000,0xFC0FFFA5FF);C2=(2411728288,2560,6442450944,1082600171007);T=(A,B,C1,C2)
def canon_comb(C,p):
 H,*ts=C;return (k4.transform_mask(H,p),)+tuple(sorted(k4.transform_mask(t,p) for t in ts))
CO=[{canon_comb(C,p) for p in MAPS} for C in T]
assert list(map(len,CO))==[16,8,16,16] and sum(map(len,CO))==56
ZERO={1,33,36,37,38,39};ONE={0,2,11,12,13,16,31,32,34,35,40,41,55,57,58}
cc=[2]*63
for j in ZERO:cc[j]=0
for j in ONE:cc[j]=1
# Orbits with zero reduced cost in the LP dual.
J=[0,1,13,31,32,33,36,37,38,55]
# Vertex orbits.
un=set(range(N));VORBS=[]
while un:
 v=min(un);O=sorted({p[v] for p in MAPS});VORBS.append(O);un-=set(O)
assert [len(V) for V in VORBS]==[16,16,8]
# The six independent active equalities in the symmetric 10-variable support:
rows=[];rhs=[];labels=[]
for i,V in enumerate(VORBS):
 v=V[0]
 rows.append([sum(1 for u,w in ORB[j] if u==v or w==v) for j in J]);rhs.append(2);labels.append('degree orbit '+str(i))
rows.append([sum(k4.comb_edge_coefficient(B,u,v) for u,v in ORB[j]) for j in J]);rhs.append(10);labels.append('B-comb orbit')
rows.append([len(ORB[j])*cc[j] for j in J]);rhs.append(6);labels.append('a_max')
S={7,10,25,26,27}
def canon_set(S):return min(tuple(sorted(S)),tuple(sorted(set(range(N))-set(S))))
SEC_ORB={canon_set({p[v] for v in S}) for p in MAPS}
assert len(SEC_ORB)==8
Srep=set(next(iter(SEC_ORB)))
rows.append([sum(1 for u,v in ORB[j] if ((u in Srep)!=(v in Srep))) for j in J]);rhs.append(2);labels.append('SEC 5-set orbit')
Aeq=sp.Matrix(rows)
assert Aeq.rank()==6
assert len(J)-Aeq.rank()==4
# Explicit affine parametrization, free variables t=z36,u=z37,v=z38,w=z55:
# z0=2t+2u+v+w-11/8; z1=3/8-2t; z13=1-t-u-v/2-w;
# z31=u-15/16; z32=1-u; z33=31/16-u-v/2; z36=t; z37=u; z38=v; z55=w.
# Five exact feasible points in this affine space.
POINTS=[
 {0:F(9,16),1:F(3,8),32:F(1,16),33:F(1),37:F(15,16),55:F(1,16)},
 {0:F(5,8),1:F(1,4),32:F(1,16),33:F(1),36:F(1,16),37:F(15,16)},
 {0:F(5,8),1:F(3,8),31:F(1,16),33:F(15,16),37:F(1)},
 {0:F(5,8),1:F(3,8),32:F(1,16),33:F(15,16),37:F(15,16),38:F(1,8)},
 {0:F(1,2),1:F(3,8),13:F(1,16),32:F(1,16),33:F(1),37:F(15,16)},
]
POINT_VECS=[]
for qi,P in enumerate(POINTS):
 z=[F(0)]*63
 for j,v in P.items():z[j]=v
 assert all(F(0)<=v<=F(1) for v in z)
 x={e:z[j] for j,O in enumerate(ORB) for e in O}
 deg=[F(0)]*N
 for (u,v),q in x.items():deg[u]+=q;deg[v]+=q
 assert deg==[F(2)]*N
 obj=sum(F(metric[u][v])*x[(u,v)] for u,v in EDGES);assert obj==57
 cut=sum(len(ORB[j])*cc[j]*z[j] for j in range(63));assert cut==6
 for orbit in CO:
  for C in orbit:
   lhs=sum(F(k4.comb_edge_coefficient(C,u,v))*x[(u,v)] for u,v in EDGES)
   assert lhs>=10,(qi,C,lhs)
 D=16
 caps=[(u,v,int(q*D)) for (u,v),q in x.items() if q>0]
 assert k4.stoer_wagner_min_cut_int(range(N),caps)>=2*D
 POINT_VECS.append([sp.Rational(z[j].numerator,z[j].denominator) for j in J])
# Five affinely independent feasible points prove dimension >=4.
base=sp.Matrix(POINT_VECS[0])
DIFF=sp.Matrix.hstack(*(sp.Matrix(v)-base for v in POINT_VECS[1:]))
assert DIFF.rank()==4
# Complementary slackness: 53 positive reduced-cost orbits are fixed at zero;
# the 10 zero-RC orbits above and rank-6 active equalities give dimension <=4.
print('Zero reduced-cost orbit indices:',J)
print('Positive reduced-cost orbit count:',63-len(J))
print('Active equality rank:',Aeq.rank(),'among',len(J),'variables; dimension upper bound',len(J)-Aeq.rank())
print('Five feasible rational points:',POINTS)
print('Affine rank of the five points:',DIFF.rank())
print('Exact result: dimension of the symmetric optimal face = 4.')
