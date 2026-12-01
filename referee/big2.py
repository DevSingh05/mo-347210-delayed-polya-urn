import numpy as np, time
from vc import Vconst
for d,mult in [(300,80),(1000,80),(2000,48)]:
    t0=time.time(); n=mult*d
    V=Vconst(1,2,d,n); e2=2*V[n]-V[n//2]; e2h=2*V[n//2]-V[n//4]; e3=(4*e2-e2h)/3
    print("d=%d n=%d  2pt %.5f  3pt %.5f (d*Var/pq)  C-3pt=%.5f [%.0fs]"%(d,n,d*e2/0.25,d*e3/0.25,1.785131-d*e3/0.25,time.time()-t0),flush=True)
