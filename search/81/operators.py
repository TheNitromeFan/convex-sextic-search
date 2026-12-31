"""Exact rational local operators for the 81-variable positivity certificate."""
import os,sys,itertools,math,json
from fractions import Fraction as F
from collections import defaultdict
ROOT=os.path.dirname(__file__)
def clean(p):return tuple(sorted(tuple(sorted(e)) for e in p))
def matchings(items):
 if not items:yield ();return
 a=items[0]
 for b in items[1:]:
  for p in matchings(tuple(x for x in items if x not in (a,b))):yield clean(((a,b),)+p)
PP=tuple(matchings(tuple(range(8))));PI={p:i for i,p in enumerate(PP)}
def sign(p):return (-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
def loops(p,q,n=8):
 par=list(range(n))
 def rt(a):
  while par[a]!=a:par[a]=par[par[a]];a=par[a]
  return a
 for a,b in p+q:par[rt(a)]=rt(b)
 return len({rt(i) for i in range(n)})
def contract(edges,external=8,total=10):
 par=list(range(total))
 def rt(a):
  while par[a]!=a:par[a]=par[par[a]];a=par[a]
  return a
 for a,b in edges:par[rt(a)]=rt(b)
 groups=defaultdict(list)
 for i in range(external):groups[rt(i)].append(i)
 if any(len(v)!=2 for v in groups.values()):raise RuntimeError(groups)
 return clean(groups.values()),len({rt(i) for i in range(total)})-len(groups)
PAIRS=tuple(itertools.combinations(range(4),2));CAPS=tuple(matchings(tuple(range(4))))
I=clean([(i,4+i) for i in range(4)])
# A, S: trace on the chosen pair, and a skew/symmetric-traceless two-tensor on the rest.
def unit(t,r,s):
 out=defaultdict(F)
 if t==0:
  out[clean(CAPS[r]+tuple((a+4,b+4) for a,b in CAPS[s]))]=F(1)
 elif t in (1,2):
  a=PAIRS[r];b=PAIRS[s];u=[i for i in range(4) if i not in a];v=[i+4 for i in range(4) if i not in b]
  caps=(a,(b[0]+4,b[1]+4))
  out[clean(caps+((u[0],v[0]),(u[1],v[1])))]+=F(1,2)
  out[clean(caps+((u[0],v[1]),(u[1],v[0])))]+=F(-1 if t==1 else 1,2)
  if t==2:out[clean(caps+(tuple(u),tuple(v)))]+=-F(1,3)
 elif t==3:
  a=PAIRS[r];b=tuple(i+4 for i in PAIRS[s]);u=[i for i in range(4) if i not in a];v=[i for i in range(4,8) if i not in b]
  # Internal8,9 are the contracted indices of the two epsilon tensors.
  left=(8,*u);right=(9,*v);hp=[]
  for p in itertools.permutations(range(3)):hp.append((tuple((left[i],right[p[i]]) for i in range(3)),F(1,6)))
  for ab in itertools.combinations(range(3),2):
   for cd in itertools.combinations(range(3),2):
    aa=3-sum(ab);bb=3-sum(cd)
    hp.append((((left[ab[0]],left[ab[1]]),(right[cd[0]],right[cd[1]]),(left[aa],right[bb])),F(-1,15)))
  el=(*a,8);er=(*b,9)
  for p in itertools.permutations(range(3)):
   ep=tuple((el[i],er[p[i]]) for i in range(3))
   for h,w in hp:
    key,nl=contract(ep+h);out[key]+=sign(p)*w*3**nl
 else:
  for p in itertools.permutations(range(4)):out[clean((i,4+p[i]) for i in range(4))]+=F(1,24)
  for a in PAIRS:
   for b in PAIRS:
    u=[i for i in range(4) if i not in a];v=[i+4 for i in range(4) if i not in b]
    for w in (v,v[::-1]):out[clean((a,(b[0]+4,b[1]+4),(u[0],w[0]),(u[1],w[1])))]+=-F(1,84)
  for a in CAPS:
   for b in CAPS:out[clean(a+tuple((i+4,j+4) for i,j in b))]+=F(1,105)
 return {PI[p]:c for p,c in out.items() if c}
SIZES=(3,6,6,6,1);DIMS=(1,3,5,7,9)
UNITS={t:[[unit(t,r,s) for s in range(SIZES[t])] for r in range(SIZES[t])] for t in range(5)}
