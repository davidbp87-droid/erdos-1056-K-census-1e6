#!/usr/bin/env python3
"""Independent checks for Erdős #1056 K(p) census (stdlib only).
K(p)=max multiplicity of a residue among 0!,1!,...,(p-1)! mod p."""
from collections import Counter
import sys

def primes(N):
    c=bytearray(b"\x01")*(N+1); c[0:2]=b"\x00\x00"; r=[]
    for i in range(2,N+1):
        if c[i]:
            r.append(i)
            if i*i<=N: c[i*i:N+1:i]=b"\x00"*len(range(i*i,N+1,i))
    return r

def K_direct(p):
    f=1; cnt=Counter()
    for n in range(p):
        if n>1: f=f*n%p
        cnt[f]+=1
    return max(cnt.values())

def K_reflection(p):
    # Wilson reflection, candidate residues incl. those absent from half walk
    if p==2: return 2
    m=(p-1)//2; ce=Counter(); co=Counter(); f=1
    for n in range(m):
        if n>0: f=f*n%p
        (co if n&1 else ce)[f]+=1
    fm=f*m%p; K=0
    cand=set(ce)|set(co)|{fm}
    for a in list(cand):
        ai=pow(a,-1,p); cand.add(ai); cand.add((-ai)%p)
    for a in cand:
        ai=pow(a,-1,p)
        full=ce[a]+co[a]+ce[(-ai)%p]+co[ai]+(1 if a==fm else 0)
        K=max(K,full)
    return K

# 1) brute distribution to 1000 and reflection agreement to 5000
dist=Counter(K_direct(p) for p in primes(1000))
assert dist==Counter({2:2,3:9,4:30,5:76,6:34,7:10,8:6,9:1}), dist
for p in primes(5000):
    assert K_direct(p)==K_reflection(p), p
assert K_direct(1229)==6  # regression: max residue absent from half walk
print("brute dist<=1000 OK; reflection agreement p<=5000 OK")

# 2) hardcoded table to 10^5 (agreed by census.c and verify2.c)
exp={2:2,3:9,4:30,5:181,6:1132,7:4799,8:2905,9:467,10:58,11:8,12:0,13:1}
assert sum(exp.values())==9592
assert sum(k*v for k,v in exp.items())==69565
assert sum(k*k*v for k,v in exp.items())==511681
print("table <=10^5 internal sums OK (pi=9592, sumK=69565, sumK2=511681)")

# 3) witness p=52163, K=13: indices of the maximal residue class,
#    consecutive intervals have product 1 mod p
p=52163; f=1; pos={}
for n in range(p):
    if n>1: f=f*n%p
    pos.setdefault(f,[]).append(n)
res,idx=max(pos.items(),key=lambda kv:len(kv[1]))
assert len(idx)==13, (res,idx)
bounds=[i+1 for i in idx]
for a,b in zip(bounds,bounds[1:]):
    prod=1
    for x in range(a,b): prod=prod*x%p
    assert prod==1,(a,b)
print(f"witness p=52163 residue={res} indices={idx} 12 unit intervals OK")

# 4) negative controls: perturbed boundary / wrong prime must fail
a,b=bounds[0],bounds[1]+1; prod=1
for x in range(a,b): prod=prod*x%p
assert prod!=1
kprev=K_direct(52153)  # previous prime
assert kprev<13, kprev
print("negative controls OK: shifted boundary fails; K(52153)=",kprev)
print("ALL CHECKS PASSED")
