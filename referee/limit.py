import numpy as np, mpmath as mp, time
# ---- constant C ----
def Cconst(h=0.02,L=45.0):
    x=np.arange(-L,L+h/2,h); t=np.exp(x)
    Ein=np.array([float(mp.e1(v)+mp.log(v)+mp.euler) if v<700 else float(mp.log(v)+mp.euler) for v in t])
    f=np.exp(-Ein)*t   # phi(t) t
    C=0.0
    for a in range(len(t)):
        C+=f[a]*np.sum(f/(t[a]+t))
    return C*h*h
for h,L in [(0.04,40),(0.02,45),(0.01,50)]:
    print("C(h=%g,L=%g) ="%(h,L),Cconst(h,L),flush=True)

# ---- exact V_n for constant delay via referee's covariance recursion (ring buffer) ----
def Vconst(r,s,d,n):
    p=r/s; pq=p*(1-p)
    ring=np.zeros((d+1,n+1)); diag=np.zeros(n+1)   # ring[j%(d+1)] = c[j,:]
    for j in range(1,n+1):
        b=max(j-d,0)
        prev=ring[(j-1)%(d+1)]; rb=ring[b%(d+1)] if b>0 else None
        new=prev.copy()                       # c[j,k]=c[j-1,k]+c[b,k]/(s+b) for k<j
        if b>0:
            # c[b,k] for k<j: row b holds c[b,k] for k<=b only; for k>b need c[k,b] -> use symmetric column store
            new[:j]+=col[b][:j]/(s+b)
        # diagonal
        cbj1 = (col[b][j-1] if b>0 else 0.0)
        dj=diag[j-1]+2*cbj1/(s+b)+pq
        new[j]=dj; diag[j]=dj
        ring[j%(d+1)]=new
        # maintain col[m][k]=c[m,k] for all k (k up to current j) for m in recent window
        col[j]=np.zeros(n+1); col[j][:j+1]=new[:j+1]
        for m in range(max(1,j-d),j):
            col[m][j]=new[m]
        if j-d-1 in col: del col[j-d-1]
    return diag/(s+np.arange(n+1))**2
col={}
def run(r,s,d,mult):
    global col; col={}
    n=mult*d if d>1 else 4000
    n=max(n,4000)
    V=Vconst(r,s,d,n)
    ext=2*V[n]-V[n//2]
    return n,V[n],ext
p=0.5
for d in [1,2,3,10,30,100,300]:
    t0=time.time()
    n,Vn,ext=run(1,2,d,40)
    print("r=1,s=2 d=%d n=%d V_n=%.6f Var(L_d)~%.6f  d*Var/(pq)=%.5f  [%.1fs]"%(d,n,Vn,ext,d*ext/0.25,time.time()-t0),flush=True)
for (r,s) in [(1,3),(5,10)]:
    for d in [10,100]:
        n,Vn,ext=run(r,s,d,40); pq=r/s*(1-r/s)
        print("r=%d,s=%d d=%d Var(L_d)~%.6f d*Var/(pq)=%.5f"%(r,s,d,ext,d*ext/pq),flush=True)
