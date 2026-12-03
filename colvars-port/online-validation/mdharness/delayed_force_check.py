#!/usr/bin/env python3
"""Compare the delayed distance axis of the 2D 'mixed' scenario with the analytic system force."""
import sys, re, math
kT=0.001987191*300; h,r0,w=3.0,4.0,1.0
def F_true(r):
    s=(r-r0)/w; return -(2*h*(s*s-1)*2*(r-r0)/(w*w)) + 2*kT/r
txt=open(sys.argv[1]).read()
m=re.search(r'fk_estimator_pool \{\n(.*?)\n\}',txt,re.S); L=m.group(1).split('\n')
snap=int(L[0].split()[4]); rows=[list(map(float,x.split())) for x in L[2+snap:] if x.strip()]
# id c_phi c_r mu_phi mu_r s_phi s_r Nk alpha
num=den=0.0; bias=0.0
for r in rows:
    Nk=r[7]
    if Nk<20: continue
    d=r[4]-F_true(r[2]); num+=Nk*d*d; den+=Nk; bias+=Nk*d
print(f"{sys.argv[2]:28s} kernels(Nk>=20)={sum(1 for r in rows if r[7]>=20):4d}  weighted mean(mu_r - F_true)={bias/den:+.4f}  RMS={math.sqrt(num/den):.4f} kcal/mol/A")
