import numpy as np, time, sys
def Vconst(r,s,d,n):
    p=r/s; pq=p*(1-p)
    R=np.zeros((d+1,n+1)); diag=np.zeros(n+1)  # R[m%(d+1)][k]=c[m,k], kept symmetric-complete for m in window
    for j in range(1,n+1):
        b=max(j-d,0)
        new=R[(j-1)%(d+1)].copy()
        cb=R[b%(d+1)] if b>0 else None
        if b>0: new[:j]+=cb[:j]/(s+b)
        dj=diag[j-1]+2*(cb[j-1] if b>0 else 0.0)/(s+b)+pq
        new[j]=dj; diag[j]=dj
        lo=max(1,j-d)
        ms=np.arange(lo,j)
        R[j%(d+1)]=new
        if len(ms): R[ms%(d+1),j]=new[ms]
    return diag/(s+np.arange(n+1))**2
