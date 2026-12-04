# 圖 3-13、3-14：三角形與四邊形元素格網（矩形渠道中的圓柱，顏色為理想流的勢函數）
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation
from matplotlib.collections import PolyCollection
plt.rcParams.update({'font.family':'Noto Serif CJK TC','mathtext.fontset':'dejavuserif','font.size':10})
a=1.0; Lx=4.0; Ly=2.0
def phi(x,y):                                    # 圓柱繞流（無限域）的勢函數，只用來上色
    r2=x*x+y*y; return x*(1+a*a/r2)
# ---- quadrilateral O-grid: rays from circle to rectangle ----
nt=48; nr=10
th=np.linspace(0,2*np.pi,nt,endpoint=False)
def rect_perim(f):                               # point on rectangle at perimeter fraction f, from (Lx,0) ccw
    s=f*2*(2*Lx+2*Ly)
    segs=[((Lx,0),(Lx,Ly),Ly),((Lx,Ly),(-Lx,Ly),2*Lx),((-Lx,Ly),(-Lx,-Ly),2*Ly),((-Lx,-Ly),(Lx,-Ly),2*Lx),((Lx,-Ly),(Lx,0),Ly)]
    for p0,p1,l in segs:
        if s<=l+1e-12: r=s/l; return p0[0]+r*(p1[0]-p0[0]),p0[1]+r*(p1[1]-p0[1])
        s-=l
    return Lx,0
def rect_hit(t):                                 # ray from origin hits rectangle |x|<=Lx,|y|<=Ly
    c,s=np.cos(t),np.sin(t); tx=Lx/abs(c) if abs(c)>1e-12 else 1e9; ty=Ly/abs(s) if abs(s)>1e-12 else 1e9
    d=min(tx,ty); return d*c,d*s
P=np.zeros((nr+1,nt,2))
for j,t in enumerate(th):
    x0,y0=a*np.cos(t),a*np.sin(t); x1,y1=rect_perim(j/nt)
    for i in range(nr+1):
        s=(i/nr)**1.5
        P[i,j]=[x0+s*(x1-x0),y0+s*(y1-y0)]
quads=[];vals=[]
for i in range(nr):
    for j in range(nt):
        q=[P[i,j],P[i,(j+1)%nt],P[i+1,(j+1)%nt],P[i+1,j]]; quads.append(q); c=np.mean(q,0); vals.append(phi(*c))
# ---- triangles: same nodes, irregular Delaunay of scattered points ----
def hsize(x,y): return 0.16+0.12*(np.hypot(x,y)-a)
bnd=[]
for tt in np.linspace(0,2*np.pi,40,endpoint=False): bnd.append([a*np.cos(tt),a*np.sin(tt)])
for x in np.linspace(-Lx,Lx,21): bnd+= [[x,-Ly],[x,Ly]]
for y in np.linspace(-Ly,Ly,11)[1:-1]: bnd+= [[-Lx,y],[Lx,y]]
bnd=np.array(bnd)
inn=[]
h0=0.2
for iy,y in enumerate(np.arange(-Ly+h0,Ly-0.05,h0*0.866)):
    for x in np.arange(-Lx+h0+(iy%2)*h0/2,Lx-0.05,h0):
        r=np.hypot(x,y)
        if r<a+0.12: continue
        hs=hsize(x,y)
        if np.random.default_rng(int(1000*(x+9)*(y+9))%2**31).uniform()<(h0/hs)**2: inn.append([x,y])
inn=np.array(inn)
for it in range(40):                              # Laplacian smoothing of interior nodes
    P0=np.vstack([bnd,inn]); TT=Triangulation(P0[:,0],P0[:,1]); cc=P0[TT.triangles].mean(1)
    ok=np.hypot(cc[:,0],cc[:,1])>=a; tri=TT.triangles[ok]
    nb=len(bnd); acc=np.zeros_like(P0); cnt=np.zeros(len(P0))
    for tr in tri:
        for i in tr:
            acc[i]+=P0[tr].sum(0)-P0[i]; cnt[i]+=2
    m=cnt[nb:]>0; inn[m]=0.5*inn[m]+0.5*acc[nb:][m]/cnt[nb:][m,None]
    r=np.hypot(inn[:,0],inn[:,1]); bad=r<a+0.05; inn[bad]*=((a+0.05)/r[bad])[:,None]
    inn[:,0]=np.clip(inn[:,0],-Lx+0.05,Lx-0.05); inn[:,1]=np.clip(inn[:,1],-Ly+0.05,Ly-0.05)
pts=list(np.vstack([bnd,inn]))
pts=np.array(pts); T=Triangulation(pts[:,0],pts[:,1])
cen=pts[T.triangles].mean(1); T.set_mask(np.hypot(cen[:,0],cen[:,1])<a)
for name,kind in [('fig3_13','tri'),('fig3_14','quad')]:
    fig,ax=plt.subplots(figsize=(6.0,3.2))
    if kind=='tri':
        v=phi(cen[:,0],cen[:,1])
        ax.tripcolor(T,facecolors=v,cmap='coolwarm',edgecolors='k',linewidth=0.35,alpha=0.85)
    else:
        pc=PolyCollection(quads,array=np.array(vals),cmap='coolwarm',edgecolors='k',linewidths=0.35,alpha=0.85); ax.add_collection(pc)
    ax.add_patch(plt.Circle((0,0),a,fc='white',ec='k',lw=0.8,hatch='////'))
    ax.set_xlim(-Lx,Lx); ax.set_ylim(-Ly,Ly); ax.set_aspect('equal'); ax.axis('off')
    fig.savefig(name+'.png',dpi=300,bbox_inches='tight')
print(len(quads), (~T.mask).sum())
