# 圖 3-19：練習問題 3-2 以 fem2d 計算的等水頭線（8x4 與 64x32 網格）
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation
plt.rcParams.update({'font.family':'Noto Serif CJK TC','mathtext.fontset':'dejavuserif','font.size':8.5})
def load(n):
    N=np.loadtxt(f'../e3_2_{n}_nodes.txt'); L=open(f'../e3_2_{n}.msh').read().split('\n')
    i=[k for k,l in enumerate(L) if l.startswith('ELEMENTS')][0]; ne=int(L[i].split()[1])
    E=np.array([list(map(int,l.split()))[1:] for l in L[i+1:i+1+ne]])-1
    El=np.loadtxt(f'../e3_2_{n}_elems.txt')
    return Triangulation(N[:,1],N[:,2],E),N[:,3],El
fig,axs=plt.subplots(2,1,figsize=(6.4,6.6))
for ax,n,t in zip(axs,[8,64],['(a) 8 × 4 格（64 個元素，h = 375 m）','(b) 64 × 32 格（4096 個元素，h = 46.9 m）']):
    T,u,El=load(n)
    if n==8: ax.triplot(T,color='0.75',lw=0.5)
    lev=np.arange(130,200,5)
    cs=ax.tricontour(T,u,levels=lev,colors='k',linewidths=0.8)
    ax.clabel(cs,levels=[l for l in lev if l>=160],fmt='%d',fontsize=7)
    if n==8: ax.quiver(El[:,1],El[:,2],El[:,3],El[:,4],color='#1f5fbf',width=0.003,scale=14)
    ax.plot([1000,1920],[1500,0],'--',color='#1f5fbf',lw=1.2)
    ax.plot([1000,1900],[670,900],'ko',ms=3.5)
    ax.text(880,520,'井 1',fontsize=7.5,ha='center'); ax.text(2060,1000,'井 2',fontsize=7.5); ax.text(1350,1180,'河川',fontsize=7.5,color='#1f5fbf')
    ax.set_xlim(0,3000); ax.set_ylim(0,1500); ax.set_aspect('equal'); ax.set_title(t,fontsize=9,loc='left')
    ax.set_xlabel('x (m)'); ax.set_ylabel('y (m)')
fig.tight_layout(); fig.savefig('fig3_19.png',dpi=300)
