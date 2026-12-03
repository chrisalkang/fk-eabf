#!/usr/bin/env python3
"""Net winding of the first colvar (a dihedral in degrees) in fkmd trajectories: lambda and z."""
import sys, math
def turns(path, col):
    prev=None; tot=0.0; last={}
    for line in open(path):
        f=line.split(); last[int(f[0])]=float(f[col])
    steps=sorted(last)
    for s in steps:
        x=last[s]
        if prev is not None:
            dx=x-prev; dx-=360.0*math.floor(dx/360.0+0.5); tot+=dx
        prev=x
    return tot/360.0, (steps[-1]-steps[0])
for p in sys.argv[1:]:
    tl,ns=turns(p,3); tz,_=turns(p,4)
    print(f"{p}: lambda {tl:+.2f} turns, z {tz:+.2f} turns over {ns} steps ({tl/ns*1e6:+.2f} turns/ns)")
