import numpy as np, sys
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import mesh9  # mesh9.py in the same folder
from collections import deque
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import reverse_cuthill_mckee
l,b=0.3212,0.0605
def perms(D,seed=1):
    X,Tri,Seg,Smk=mesh9.build([(-b/2,0),(-b/2,-l),(b/2,-l),(b/2,0)],0.2,D); N=len(X)
    arc0=sorted(set(np.array([s for s,m in zip(Seg,Smk) if m==2]).ravel()))
    nb=[set() for _ in range(N)]
    for t in Tri:
        for a in t: nb[a].update(t)
    arc=sorted(arc0,key=lambda i: np.arctan2(X[i,1],X[i,0]))
    order=list(arc); seen=set(arc); q=deque(arc)
    while q:
        v=q.popleft()
        for u in sorted(nb[v]-seen,key=lambda u: len(nb[u])): seen.add(u); order.append(u); q.append(u)
    I=[];J=[]
    for t in Tri:
        for a in t:
            for c in t: I.append(a);J.append(c)
    A=coo_matrix((np.ones(len(I)),(I,J)),shape=(N,N)).tocsr()
    P=[('隨機',np.random.default_rng(seed).permutation(N)),('三角化程式的原始編號',np.arange(N)),
       ('依 y 座標排序',np.argsort(-X[:,1],kind='stable')),('RCM（半圓節點不集中）',np.array(reverse_cuthill_mckee(A,symmetric_mode=True))),
       ('CM，半圓節點為第一層（本章）',np.array(order)),('上一列倒序（RCM，半圓節點在最後）',np.array(order[::-1]))]
    return X,Tri,arc0,P
def stats(X,Tri,arc0,p):
    N=len(X); new=np.empty(N,int); new[p]=np.arange(N); T=new[Tri]
    first=np.arange(N)
    for t in T: first[t]=np.minimum(first[t],t.min())
    a=new[arc0]; first[a]=np.minimum(first[a],a.min())
    m=np.arange(N)-first
    return int(m.max()), int(np.sum(m+1)), float(np.sum(m*(m+1)/2.0)), first, T, new
if __name__=='__main__':
    for D in (0.008,0.004):
        X,Tri,arc0,P=perms(D); N=len(X); full=N*(N+1)//2
        print('D',D,'N',N,'E',len(Tri),'arc',len(arc0),'full',full,'fullops',N**3/6)
        for name,p in P:
            bw,env,ops,*_=stats(X,Tri,arc0,p)
            print('%-28s b=%6d env=%10d (%5.1f%%) ops=%.3e'%(name,bw,env,100*env/full,ops))
