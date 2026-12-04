"""mesh9.py -- mesh generator for harbor_fem.f90 (Python + triangle).
Builds the finite region (harbour + half disk r < R0), numbers the nodes level by level from the
semicircle inwards (Cuthill-McKee; semicircle nodes first) and writes the mesh file:
  N            then N lines:  x  y  h
  E            then E lines:  n1 n2 n3        (counter-clockwise)
  NA           then NA lines: a  c            (segments on the semicircle)
  NW           then NW lines: a  c  alpha     (wall / coast segments, alpha = absorption coefficient)
Usage (as a module):  write_mesh(fname, harbour_vertices, R0, hmax, depth(x,y), alpha(x,y)=None)"""
import numpy as np, triangle
from collections import deque
def build(harbour, R0, hmax):
    ns=max(24,int(np.ceil(np.pi*R0/hmax))); th=np.linspace(0,np.pi,ns+1)
    pts=[(R0*np.cos(t),R0*np.sin(t)) for t in th]+list(harbour)
    n=len(pts); seg=[(i,(i+1)%n) for i in range(n)]; mk=[2]*ns+[1]*(n-ns)
    T=triangle.triangulate(dict(vertices=np.array(pts,float),segments=np.array(seg),segment_markers=np.array(mk)),
                           'pq30a%.12fQ'%(hmax**2*np.sqrt(3)/4))
    return T['vertices'],T['triangles'],T['segments'],T['segment_markers'].ravel()
def renumber(X,Tri,Seg,Smk):
    N=len(X); nb=[set() for _ in range(N)]
    for t in Tri:
        for a in t: nb[a].update(t)
    arc=sorted(set(np.array([s for s,m in zip(Seg,Smk) if m==2]).ravel()),key=lambda i: np.arctan2(X[i,1],X[i,0]))
    order=list(arc); seen=set(arc); q=deque(arc)
    while q:
        v=q.popleft()
        for u in sorted(nb[v]-seen,key=lambda u: len(nb[u])):
            seen.add(u); order.append(u); q.append(u)
    new=np.empty(N,int); new[order]=np.arange(N)
    return X[order],new[Tri],new[Seg],Smk,len(arc)
def profile(Tri,N,na):
    first=np.arange(N)
    for t in Tri:
        m=t.min(); first[t]=np.minimum(first[t],m)
    first[:na]=0
    return int(np.sum(np.arange(N)-first+1))
def write_mesh(fname,harbour,R0,hmax,depth,alpha=None):
    X,Tri,Seg,Smk=build(harbour,R0,hmax); X,Tri,Seg,Smk,na=renumber(X,Tri,Seg,Smk)
    h=depth(X[:,0],X[:,1]); arc=[s for s,m in zip(Seg,Smk) if m==2]; wall=[s for s,m in zip(Seg,Smk) if m==1]
    with open(fname,'w') as f:
        f.write('%d\n'%len(X)); [f.write('%.6f %.6f %.6f\n'%(x,y,hh)) for (x,y),hh in zip(X,h)]
        f.write('%d\n'%len(Tri)); [f.write('%d %d %d\n'%tuple(t+1)) for t in Tri]
        f.write('%d\n'%len(arc)); [f.write('%d %d\n'%(a+1,c+1)) for a,c in arc]
        f.write('%d\n'%len(wall))
        for a,c in wall:
            xm=(X[a]+X[c])/2; al=0.0 if alpha is None else float(alpha(xm[0],xm[1])); f.write('%d %d %.4f\n'%(a+1,c+1,al))
    print('%s: %d nodes, %d elements, %d semicircle nodes, envelope %d entries'%(fname,len(X),len(Tri),na,profile(Tri,len(X),na)))
    return X,Tri
if __name__=='__main__':
    # example 9-1: rectangular harbour of Ippen and Goda (1963), element size 4 mm
    l,b,hh=0.3212,0.0605,0.2573
    write_mesh('ex9_1.msh',[(-b/2,0),(-b/2,-l),(b/2,-l),(b/2,0)],0.2,0.004,lambda x,y: hh+0*x)
    # example 9-2: 1000 m x 200 m harbour, depth 10 m at the mouth -> 4 m at the back wall; constant-depth companion
    L,B,h0,he=1000.,200.,10.,4.
    hb=[(-B/2,0),(-B/2,-L),(B/2,-L),(B/2,0)]
    write_mesh('ex9_2.msh',hb,400.,15.,lambda x,y: np.where(y>=0,h0,h0+(he-h0)*(-y/L)))
    write_mesh('ex9_2_flat.msh',hb,400.,15.,lambda x,y: h0+0*x)
