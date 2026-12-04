# 圖 E3-2(b)(c)：練習問題 3-2 以 fem2d.f90、8x4 格計算的等水頭線與流速；圖 3-19：16x8 與 64x32 格
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation
plt.rcParams.update({'font.family':'Noto Serif CJK TC','mathtext.fontset':'dejavuserif','font.size':9})
def load(n):
    N=np.loadtxt(f'../e3_2_{n}_nodes.txt'); L=open(f'../e3_2_{n}.msh').read().split('\n')
    i=[k for k,l in enumerate(L) if l.startswith('ELEMENTS')][0]; ne=int(L[i].split()[1])
    E=np.array([list(map(int,l.split()))[1:] for l in L[i+1:i+1+ne]])-1
    return Triangulation(N[:,1],N[:,2],E),N[:,3],np.loadtxt(f'../e3_2_{n}_elems.txt')
def deco(ax):
    ax.plot([1000,1920],[1500,0],'--',color='#1f5fbf',lw=1.4)
    ax.plot([1000,1900],[670,900],'ko',ms=3.5)
    ax.text(880,520,'井 1',fontsize=8,ha='center'); ax.text(2010,980,'井 2',fontsize=8); ax.text(1330,1180,'河川',fontsize=8,color='#1f5fbf')
    ax.set_xlim(0,3000); ax.set_ylim(0,1500); ax.set_aspect('equal'); ax.set_xlabel('x (m)'); ax.set_ylabel('y (m)')
T,u,El=load(8)
fig,ax=plt.subplots(figsize=(6.2,3.4)); ax.triplot(T,color='0.6',lw=0.5,ls=':')
cs=ax.tricontour(T,u,levels=np.arange(160,200,5),colors='k',linewidths=0.9); ax.clabel(cs,fmt='%d',fontsize=7.5)
deco(ax); fig.tight_layout(); fig.savefig('figE3_2b.png',dpi=300)
fig,ax=plt.subplots(figsize=(6.2,3.4)); ax.triplot(T,color='0.6',lw=0.5,ls=':')
ax.quiver(El[:,1],El[:,2],El[:,3],El[:,4],color='k',width=0.003,scale=14)
deco(ax); fig.tight_layout(); fig.savefig('figE3_2c.png',dpi=300)
fig,axs=plt.subplots(2,1,figsize=(6.4,6.6))
for ax,n,t in zip(axs,[16,64],['(a) 16 × 8 格（256 個元素，h = 187.5 m）','(b) 64 × 32 格（4096 個元素，h = 46.9 m）']):
    T,u,El=load(n)
    if n==16: ax.triplot(T,color='0.75',lw=0.4)
    lev=np.arange(130,200,5); cs=ax.tricontour(T,u,levels=lev,colors='k',linewidths=0.8)
    ax.clabel(cs,levels=[l for l in lev if l>=160],fmt='%d',fontsize=7); deco(ax); ax.set_title(t,fontsize=9,loc='left')
fig.tight_layout(); fig.savefig('fig3_19.png',dpi=300)
print('ok')
