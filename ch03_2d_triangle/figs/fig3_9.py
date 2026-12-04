# 圖 3-9：二維通式問題示意圖（重畫）
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.path import Path
from matplotlib.patches import PathPatch, Polygon
from scipy.interpolate import splprep, splev
plt.rcParams.update({'font.family':'Noto Serif CJK TC','mathtext.fontset':'dejavuserif','font.size':11})
def smooth(pts, n=400):
    p=np.array(pts+[pts[0]]).T
    tck,u=splprep(p,s=0,per=True); return np.array(splev(np.linspace(0,1,n),tck)).T
outer=smooth([(1.0,3.6),(2.2,4.3),(3.6,4.0),(4.4,3.0),(4.2,1.6),(3.2,0.6),(1.8,0.4),(0.8,1.0),(0.9,2.0),(0.6,2.8)])
fig,ax=plt.subplots(figsize=(5.6,4.6)); ax.set_aspect('equal'); ax.axis('off')
# interface Gamma: curve across the domain
gx=np.linspace(0.75,4.35,200); gy=2.05+0.35*np.sin((gx-0.75)*1.6)-0.05*(gx-2)
# region below interface (Omega_1): clip outer by y<gamma
from matplotlib.path import Path as MP
P=MP(outer)
X,Y=np.meshgrid(np.linspace(0.3,4.7,500),np.linspace(0.2,4.5,500))
inside=P.contains_points(np.c_[X.ravel(),Y.ravel()]).reshape(X.shape)
below=Y<np.interp(X,gx,gy)
ax.contourf(X,Y,(inside&below).astype(float),levels=[0.5,1.5],colors='none',hatches=['////'])
ax.contourf(X,Y,(inside&~below).astype(float),levels=[0.5,1.5],colors=['#eef3fb'])
ax.plot(outer[:,0],outer[:,1],'k-',lw=1.2)
m=P.contains_points(np.c_[gx,gy]); ax.plot(gx[m],gy[m],'k-',lw=1.0)
# essential boundary (hatched wall) on left-upper part
i0,i1=300,400
seg=np.vstack([outer[i0:],outer[:20]])
ax.plot(seg[:,0],seg[:,1],'-',color='#1f5fbf',lw=3,alpha=0.6)
# small region omega with point source
th=np.linspace(0,2*np.pi,100); wx,wy=3.2+0.32*np.cos(th),3.05+0.22*np.sin(th)
ax.fill(wx,wy,color='#c9c9c9',ec='k',lw=0.8); ax.plot(3.2,3.05,'ko',ms=3)
ax.text(3.27,3.0,'$P_0$',fontsize=10); ax.text(3.57,3.22,r'$\partial\omega$',fontsize=11); ax.text(3.05,3.33,r'$\omega$',fontsize=11)
ax.text(2.4,3.2,r'$\Omega_2$'+'\n'+r'$k=k_2(x,y)$',ha='center',fontsize=11)
ax.text(2.2,1.25,r'$\Omega_1$'+'\n'+r'$k=k_1(x,y)$',ha='center',fontsize=11,bbox=dict(fc='white',ec='none',pad=1))
ax.text(1.45,1.75,r'$\Gamma$',fontsize=12,bbox=dict(fc='white',ec='none',pad=0.5))
# normal on Gamma
xp=3.0; yp=np.interp(xp,gx,gy); dy=np.gradient(gy,gx)[np.argmin(abs(gx-xp))]
nv=np.array([-dy,1]); nv/=np.linalg.norm(nv)
ax.annotate('',xy=(xp+0.45*nv[0],yp+0.45*nv[1]),xytext=(xp,yp),arrowprops=dict(arrowstyle='->',lw=1))
ax.plot(xp,yp,'ko',ms=3); ax.text(xp-0.1,yp-0.42,'$P_i$',fontsize=10,bbox=dict(fc='white',ec='none',pad=0.3)); ax.text(xp+0.5*nv[0]+0.05,yp+0.5*nv[1],r'$\hat{n}$',fontsize=11)
# outward normal on outer boundary
c0=outer.mean(0); k=int(np.argmax(outer[:,0])); r=outer[k]-c0; on=r/np.linalg.norm(r)
ax.annotate('',xy=outer[k]+0.45*on,xytext=outer[k],arrowprops=dict(arrowstyle='->',lw=1)); ax.text(*(outer[k]+0.5*on+np.array([0,0.05])),'$n$',fontsize=11)
ax.text(0.15,3.5,r'$\partial\Omega_1$'+'\n（必要邊界）',fontsize=9.5,color='#1f5fbf')
ax.annotate(r'$\partial\Omega_2$（自然邊界）',xy=(4.15,1.5),xytext=(4.45,0.9),fontsize=9.5,arrowprops=dict(arrowstyle='-',lw=0.7))
ax.text(3.0,0.05,r'$\partial\Omega:\ x=x(s),\ y=y(s)$',fontsize=10)
ax.annotate('',xy=(0.3,4.5),xytext=(0.3,-0.1),arrowprops=dict(arrowstyle='->',lw=0.8)); ax.text(0.2,4.45,'$y$')
ax.annotate('',xy=(5.0,-0.1),xytext=(0.3,-0.1),arrowprops=dict(arrowstyle='->',lw=0.8)); ax.text(5.0,-0.25,'$x$')
ax.set_xlim(0,5.6); ax.set_ylim(-0.3,4.6)
fig.savefig('fig3_9.png',dpi=300,bbox_inches='tight')
