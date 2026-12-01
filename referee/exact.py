# Referee's own computation. Model straight from the MO question:
# draw i at time i from urn = seed + copies of draws k with k + X_k <= i ... (constant delay d: copies of draws <= i-d)
import numpy as np, sys, itertools
from fractions import Fraction as F

def brute(r,s,d,n):
    """exact law of red count after n draws all added (enumerate colour histories), constant delay d"""
    # state: tuple of colours of draws
    tot=F(0); m2=F(0); m1=F(0)
    def rec(i,cols,w):
        nonlocal tot,m1,m2
        if i>n:
            z=F(r+sum(cols),s+n); m1+=w*z; m2+=w*z*z; return
        k=max(i-d,0)
        pr=F(r+sum(cols[:k]),s+k)
        rec(i+1,cols+[1],w*pr); rec(i+1,cols+[0],w*(1-pr))
    rec(1,[],F(1))
    return m1, m2-m1*m1

def cov_rec(r,s,d,n):
    """Independent second-moment recursion (not the note's weight formula).
    S_j = sum_{i<=j}(Y_i-p). c[j,k]=E[S_j S_k]. Y_i mean given past: Z_{b_i}; 
    E[S_j S_k] for k<j: E[S_{j-1}S_k] + E[(Z_{b_j}-p) S_k] = c[j-1,k] + c[b_j,k]/(s+b_j)
    E[S_j^2] = c[j-1,j-1] + 2 c[b_j,j-1]/(s+b_j) + E[(Y_j-p)^2]=pq."""
    p=r/s; pq=p*(1-p)
    c=np.zeros((n+1,n+1))
    for j in range(1,n+1):
        b=max(j-d,0)
        c[j,:j]=c[j-1,:j]+c[b,:j]/(s+b)
        c[:j,j]=c[j,:j]
        c[j,j]=c[j-1,j-1]+2*c[b,j-1]/(s+b)+pq
    return np.array([c[j,j]/(s+j)**2 for j in range(n+1)])

def note_rec(r,s,bfun,n):
    """the note's recursion V_j = sum_i w_ji^2 (pq - V_{b_i})"""
    p=r/s; pq=p*(1-p)
    W=np.zeros((n+1,n+1)); V=np.zeros(n+1); b=[0]+[bfun(j) for j in range(1,n+1)]
    fac=np.zeros(n+1)
    for j in range(1,n+1):
        W[j,:j]=((s+j-1)*W[j-1,:j]+W[b[j],:j])/(s+j); W[j,j]=1/(s+j)
        fac[j]=pq-V[b[j]]
        V[j]=np.sum(W[j,1:j+1]**2*fac[1:j+1])
    return V,W

if __name__=="__main__":
    for (r,s,d,n) in [(1,2,2,12),(1,3,3,12),(1,2,5,13)]:
        m1,v=brute(r,s,d,n)
        v2=cov_rec(r,s,d,n)[n]; v3=note_rec(r,s,lambda j:max(j-d,0),n)[0][n]
        print(r,s,d,n,"mean",m1,"brute var",float(v),"covrec",v2,"note",v3)
