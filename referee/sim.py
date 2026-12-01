# direct Monte Carlo from the question's definition
import numpy as np, time, sys
from vc import Vconst
rng=np.random.default_rng(347210)
def sim_const(r,s,d,T,reps):
    hist=np.zeros((reps,d),dtype=np.int32)  # ring of cumulative red-drawn counts R_k, k=i-d..i-1
    R=np.zeros(reps,dtype=np.int32)
    for i in range(1,T+1):
        b=max(i-d,0)
        Rb=hist[:,b%d] if b>0 else 0   # cumulative reds among draws 1..b
        y=rng.random(reps)*(s+b) < (r+Rb)
        R=R+y
        hist[:,i%d]=R
    return (r+R)/(s+T)
def stats(z,p):
    n=len(z); v=z.var(ddof=1); c=z-z.mean(); k=np.mean(c**4)/v**2; sk=np.mean(c**3)/v**1.5
    return z.mean(), z.std(ddof=1)/np.sqrt(n), v, v*np.sqrt((k-1)/n), sk, k-3
for (r,s,d,T,reps) in [(1,2,2,2000,400000),(1,2,10,2000,400000),(1,3,5,2000,400000),(1,2,100,4000,200000),(1,2,300,12000,60000)]:
    t0=time.time(); z=sim_const(r,s,d,T,reps); m,se,v,sev,sk,ek=stats(z,r/s)
    ex=Vconst(r,s,d,T)[T]
    print("const d=%d r=%d s=%d T=%d reps=%d: mean %.5f(se %.5f) simVar %.6f (se %.6f) exact V_T %.6f  z=%.2f  skew %.3f exkurt %.3f [%.0fs]"%(d,r,s,T,reps,m,se,v,sev,ex,(v-ex)/sev,sk,ek,time.time()-t0),flush=True)
# geometric(1/2) delays on {1,2,...}: draw at time i, copy available from draw i+X_i on
def sim_geom(r,s,T,reps,q=0.5,K=128):
    addR=np.zeros((reps,K),dtype=np.int16); addN=np.zeros((reps,K),dtype=np.int16)
    R=np.full(reps,r,dtype=np.int64); N=np.full(reps,s,dtype=np.int64); idx=np.arange(reps)
    for i in range(1,T+1):
        c=i%K
        R+=addR[:,c]; N+=addN[:,c]; addR[:,c]=0; addN[:,c]=0
        y=rng.random(reps)*N < R
        X=np.minimum(rng.geometric(q,reps),K-1)
        slot=(i+X)%K
        addR[idx,slot]+=y; addN[idx,slot]+=1
    return R/N
t0=time.time(); z=sim_geom(1,2,3000,300000); m,se,v,sev,sk,ek=stats(z,.5)
print("geom(1/2) r=1 s=2 T=3000: mean %.5f(se %.5f) Var %.6f (se %.6f); Henry 0.07096; Polya 1/12=0.08333; const d=2 0.06606 [%.0fs]"%(m,se,v,sev,time.time()-t0),flush=True)
# heavy tail infinite mean: P(X>=k)=k^{-1/2}
def sim_heavy(r,s,T,reps,alpha=0.5):
    out=np.empty(reps)
    for a in range(reps):
        X=np.ceil(rng.random(T)**(-1/alpha)).astype(np.int64)
        arr=np.arange(1,T+1)+X
        u=rng.random(T)
        addR=np.zeros(T+2,dtype=np.int64); addN=np.zeros(T+2,dtype=np.int64)
        R=r;N=s
        for i in range(1,T+1):
            R+=addR[i]; N+=addN[i]
            y=u[i-1]*N<R
            if arr[i-1]<=T: addN[arr[i-1]]+=1; addR[arr[i-1]]+=y
        out[a]=(R/N)
    return out
for T in [2000,20000]:
    t0=time.time(); z=sim_heavy(1,2,T,3000); m,se,v,sev,sk,ek=stats(z,.5)
    print("heavy tail alpha=1/2 T=%d: mean %.4f(se %.4f) Var %.5f (se %.5f) [%.0fs]"%(T,m,se,v,sev,time.time()-t0),flush=True)
