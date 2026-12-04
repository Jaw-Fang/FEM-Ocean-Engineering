# 第五章 樑的示意圖（重畫）：圖 5-2、5-3、5-9～5-14
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Arc, FancyArrowPatch, Polygon, Rectangle
plt.rcParams.update({'font.family':'Noto Serif CJK TC','mathtext.fontset':'dejavuserif','font.size':11})
BL='#1f5fbf'
def new(w,h,xl,yl):
    fig,ax=plt.subplots(figsize=(w,h)); ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(*xl); ax.set_ylim(*yl); return fig,ax
def arr(ax,p0,p1,c='k',lw=1.1,ms=10):
    ax.add_patch(FancyArrowPatch(p0,p1,arrowstyle='-|>',mutation_scale=ms,color=c,lw=lw))
def moment(ax,c,r,ccw=True,col='k',t1=-70,t2=70,lw=1.1):
    """curved arrow centred at c; ccw: arrow head at t2 going counter-clockwise"""
    th=np.radians(np.linspace(t1,t2,40)); x=c[0]+r*np.cos(th); y=c[1]+r*np.sin(th)
    if not ccw: x,y=x[::-1],y[::-1]
    ax.plot(x[:-3],y[:-3],color=col,lw=lw); arr(ax,(x[-4],y[-4]),(x[-1],y[-1]),c=col,lw=lw)
def save(fig,name): fig.savefig(name,dpi=300,bbox_inches='tight'); plt.close(fig)
def element(ax,x0,x1,yb=0.0,h=0.5,load='up',n=7):
    ax.add_patch(Rectangle((x0,yb),x1-x0,h,fc='#e6e6e6',ec='k',lw=1))
    xs=np.linspace(x0+0.08,x1-0.08,n)
    if load=='up':
        for x in xs: arr(ax,(x,yb-0.45),(x,yb-0.02),lw=0.8,ms=7)
        ax.plot([x0,x1],[yb-0.45,yb-0.45],'k-',lw=0.8)
    else:
        for x in xs: arr(ax,(x,yb+h+0.45),(x,yb+h+0.02),lw=0.8,ms=7)
        ax.plot([x0,x1],[yb+h+0.45,yb+h+0.45],'k-',lw=0.8)
# ---------- 圖 5-2：剪力、彎矩、外力（作用力 f 向上）----------
fig,ax=new(4.6,2.6,(-1.6,3.6),(-1.0,1.9))
element(ax,0,2,0,0.6,'up'); ax.text(1.0,-0.75,'$f(x)$',ha='center')
arr(ax,(-0.15,-0.2),(-0.15,0.75)); ax.text(-0.45,0.2,'$V$')
moment(ax,(-0.15,0.3),0.6,True,t1=250,t2=110); ax.text(-1.05,0.9,'$M$')
arr(ax,(2.15,0.8),(2.15,-0.15)); ax.text(1.55,-0.75,'$V+dV$')
moment(ax,(2.15,0.3),0.6,True,t1=-70,t2=70); ax.text(2.6,1.05,'$M+dM$')
ax.annotate('',xy=(2,1.5),xytext=(0,1.5),arrowprops=dict(arrowstyle='<->',lw=0.8)); ax.text(1.0,1.6,'$dx$',ha='center')
arr(ax,(-1.5,-0.9),(-0.9,-0.9),lw=0.8); ax.text(-0.85,-0.95,'$x$')
save(fig,'fig5_2.png')
# ---------- 圖 5-3：樑元素的變數 ----------
fig,axs=plt.subplots(2,1,figsize=(5.4,4.4))
for ax,kind in zip(axs,['ess','nat']):
    ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-1.4,4.4); ax.set_ylim(-1.3,1.6)
    ax.plot([0,3],[0,0],'k-',lw=2.2); ax.plot(0,0,'ko',ms=5); ax.plot(3,0,'ko',ms=5,mfc='white')
    ax.text(0,-0.35,'1',ha='center'); ax.text(3,-0.35,'2',ha='center')
    if kind=='ess':
        arr(ax,(0,0.05),(0,1.0),c=BL); ax.text(0.08,1.0,r'$w_1=u_1^e$',color=BL)
        arr(ax,(3,0.05),(3,1.0),c=BL); ax.text(3.08,1.0,r'$w_2=u_3^e$',color=BL)
        moment(ax,(0,0),0.5,True,col=BL,t1=200,t2=100); ax.text(-1.35,0.55,r'$u_2^e=\theta_1$',color=BL)
        moment(ax,(3,0),0.5,True,col=BL,t1=20,t2=-80); ax.text(3.45,-0.75,r'$u_4^e=\theta_2$',color=BL)
        ax.text(-1.35,1.35,'(a) 一般化位移（必要邊界條件）',fontsize=10)
        ax.text(1.5,-1.15,r'$\theta=-\,dw/dx$',ha='center',fontsize=10)
    else:
        arr(ax,(0,-1.0),(0,-0.05)); ax.text(0.08,-0.95,r'$Q_1^e$')
        arr(ax,(3,-1.0),(3,-0.05)); ax.text(3.08,-0.95,r'$Q_3^e$')
        moment(ax,(0,0),0.5,True,t1=200,t2=100); ax.text(-1.0,0.55,r'$Q_2^e$')
        moment(ax,(3,0),0.5,True,t1=20,t2=-80); ax.text(3.45,-0.55,r'$Q_4^e$')
        ax.annotate('',xy=(3,0.75),xytext=(0,0.75),arrowprops=dict(arrowstyle='<->',lw=0.8)); ax.text(1.5,0.85,'$h_e$',ha='center')
        ax.text(-1.35,1.35,'(b) 一般化力（自然邊界條件）',fontsize=10)
        ax.text(0,-1.25,'$x_e$',ha='center',fontsize=10); ax.text(3,-1.25,'$x_{e+1}$',ha='center',fontsize=10)
fig.tight_layout(); save(fig,'fig5_3.png')
# ---------- 圖 5-9：曲率正負號 ----------
fig,axs=plt.subplots(1,2,figsize=(5.4,2.2))
for ax,s,lab,t in zip(axs,[1,-1],['正曲率','負曲率'],['(a)','(b)']):
    ax.axis('off'); x=np.linspace(-1,1,50); ax.plot(x,0.6*s*x**2+(0.3 if s>0 else 1.1),'k-',lw=1.3)
    ax.text(0,0.55 if s>0 else 0.55,lab,ha='center'); ax.text(0,-0.25,t,ha='center')
    ax.annotate('',xy=(1.4,0),xytext=(-1.3,0),arrowprops=dict(arrowstyle='->',lw=0.8)); ax.text(1.42,-0.05,'$x$')
    ax.annotate('',xy=(-1.3,1.5),xytext=(-1.3,0),arrowprops=dict(arrowstyle='->',lw=0.8)); ax.text(-1.27,1.45,'$y$')
    ax.set_xlim(-1.5,1.6); ax.set_ylim(-0.4,1.6)
fig.tight_layout(); save(fig,'fig5_9.png')
# ---------- 圖 5-10：樑受彎矩作用 ----------
fig,ax=new(6.0,2.6,(-1.2,7.4),(-1.4,1.9))
ax.add_patch(Rectangle((0,-0.7),5,1.4,fc='#eeeeee',ec='k',lw=1))
ax.plot([0,5],[0,0],'k--',lw=0.8); ax.text(0.08,0.06,'$s$'); ax.text(4.82,0.06,'$s$')
for x,a,b in [(1.6,'m','n'),(3.2,'p','q')]:
    ax.plot([x,x],[-0.7,0.7],'k-',lw=0.8); ax.text(x,0.78,f'${a}$',ha='center'); ax.text(x,-0.98,f'${b}$',ha='center')
ax.plot([1.6,3.2],[0.4,0.4],'k-',lw=0.8); ax.text(1.45,0.43,'$e$'); ax.text(3.27,0.43,'$f$')
ax.annotate('',xy=(2.9,0.4),xytext=(2.9,0),arrowprops=dict(arrowstyle='->',lw=0.7)); ax.text(2.95,0.15,'$y$',fontsize=10)
ax.text(2.4,0.08,'$dx$',ha='center',fontsize=10); ax.text(0,0.8,'A'); ax.text(4.95,0.8,'B')
moment(ax,(-0.15,0),0.55,True,t1=250,t2=110); ax.text(-0.95,0.5,'$M$')
moment(ax,(5.15,0),0.55,True,t1=-70,t2=70); ax.text(5.6,0.5,'$M$')
ax.annotate('',xy=(-0.9,1.5),xytext=(-0.9,0),arrowprops=dict(arrowstyle='->',lw=0.8)); ax.text(-0.85,1.45,'$y$')
ax.text(-1.15,-0.1,'$O$'); ax.annotate('',xy=(5.8,-1.2),xytext=(-0.9,-1.2),arrowprops=dict(arrowstyle='->',lw=0.6)); ax.text(5.85,-1.25,'$x$')
ax.text(2.5,-1.38,'(a)',ha='center',fontsize=10)
P=np.array([[6.35,-0.7],[7.15,-0.7],[6.95,0.7],[6.55,0.7]]); ax.add_patch(Polygon(P,fc='#d9d9d9',ec='k',lw=1))
ax.plot([6.3,7.2],[0,0],'k--',lw=0.6); ax.annotate('',xy=(6.75,1.35),xytext=(6.75,-0.9),arrowprops=dict(arrowstyle='->',lw=0.7)); ax.text(6.8,1.3,'$y$')
ax.annotate('',xy=(6.05,0),xytext=(6.75,0),arrowprops=dict(arrowstyle='->',lw=0.7)); ax.text(5.9,0.05,'$z$'); ax.text(6.8,-0.25,'$O$',fontsize=10)
ax.text(6.75,-1.38,'(b)',ha='center',fontsize=10)
save(fig,'fig5_10.png')
# ---------- 圖 5-11：樑受彎矩變形 ----------
fig,ax=new(4.6,4.2,(-3.2,3.2),(-0.6,6.0))
R=5.0; O=(0,5.2)
def arcpt(r,deg): t=np.radians(deg); return O[0]+r*np.sin(t),O[1]-r*np.cos(t)
for r,ls in [(R-0.6,'-'),(R+0.6,'-'),(R,'--')]:
    d=np.linspace(-28,28,80); p=np.array([arcpt(r,x) for x in d]); ax.plot(p[:,0],p[:,1],'k'+ls,lw=1 if ls=='-' else 0.8)
for deg in [-28,28]:
    a=arcpt(R-0.6,deg); b=arcpt(R+0.6,deg); ax.plot([a[0],b[0]],[a[1],b[1]],'k-',lw=1)
for deg,(u,l) in [(-7,('m','n')),(7,('p','q'))]:
    a=arcpt(R-0.6,deg); b=arcpt(R+0.6,deg); ax.plot([a[0],b[0]],[a[1],b[1]],'k-',lw=0.8)
    ax.plot([O[0],a[0]],[O[1],a[1]],':',color='0.5',lw=0.7)
    ax.text(*arcpt(R-0.78,deg),f'${u}$',ha='center'); ax.text(*arcpt(R+0.85,deg),f'${l}$',ha='center')
d=np.linspace(-7,7,20); p=np.array([arcpt(R-0.3,x) for x in d]); ax.plot(p[:,0],p[:,1],'k-',lw=0.8)
ax.text(*arcpt(R-0.3,-9.5),'$e$',ha='center'); ax.text(*arcpt(R-0.3,9.5),'$f$',ha='center')
ax.text(*arcpt(R+0.15,0),'$dx$',ha='center',fontsize=10); ax.text(*arcpt(R-0.15,3),'$y$',fontsize=9)
ax.plot(*O,'ko',ms=3); ax.text(O[0]+0.1,O[1]+0.1,"$O'$")
ax.add_patch(Arc(O,1.6,1.6,theta1=-97,theta2=-83,lw=0.8)); ax.text(0.15,4.15,r'$d\theta$',fontsize=10)
ax.annotate('',xy=arcpt(R,-20),xytext=O,arrowprops=dict(arrowstyle='->',lw=0.7)); ax.text(-1.2,2.6,r'$\rho$')
ax.text(*arcpt(R-0.95,-27),'A'); ax.text(*arcpt(R-0.95,25),'B')
ax.text(*arcpt(R,-31),'$s$'); ax.text(*arcpt(R,29.5),'$s$')
moment(ax,arcpt(R,-31.5),0.55,True,t1=250,t2=120); ax.text(-3.15,1.6,'$M$')
moment(ax,arcpt(R,31.5),0.55,True,t1=-60,t2=60); ax.text(2.95,1.6,'$M$')
save(fig,'fig5_11.png')
# ---------- 圖 5-12：正向應力分佈 ----------
fig,ax=new(3.4,3.0,(-1.6,2.4),(-1.6,1.7))
ax.add_patch(Rectangle((-1.3,-1.2),1.3,2.4,fc='#eeeeee',ec='k',lw=1)); ax.plot([-1.3,0.2],[0,0],'k--',lw=0.7)
ax.plot([0,0.9],[1.2,1.2],'k-',lw=0.8); ax.plot([0,0.9],[-1.2,-1.2],'k-',lw=0.8); ax.plot([0.9,0,0.9],[1.2,0,-1.2],'k-',lw=0.8)
for y in np.linspace(-1.1,1.1,9):
    if abs(y)<0.05: continue
    x=0.75*abs(y); arr(ax,(x,y),(0,y),lw=0.7,ms=6) if y>0 else arr(ax,(0,y),(x,y),lw=0.7,ms=6)
ax.text(0.95,1.05,r'$\sigma_x$'); moment(ax,(0.3,0),0.75,True,t1=-60,t2=60); ax.text(1.15,0.55,'$M$')
ax.annotate('',xy=(0,1.6),xytext=(0,-1.4),arrowprops=dict(arrowstyle='->',lw=0.8)); ax.text(0.05,1.55,'$y$')
ax.annotate('',xy=(2.2,0),xytext=(0,0),arrowprops=dict(arrowstyle='->',lw=0.8)); ax.text(2.22,-0.05,'$x$'); ax.text(-0.22,-0.2,'$O$',fontsize=10)
save(fig,'fig5_12.png')
# ---------- 圖 5-13：斷面與微小面積 ----------
fig,ax=new(3.2,3.2,(-2.0,1.8),(-1.6,1.8))
P=np.array([[-1.0,-1.2],[1.0,-1.2],[0.5,1.1],[-0.5,1.1]]); ax.add_patch(Polygon(P,fc='#d9d9d9',ec='k',lw=1))
ax.plot([-1.3,1.3],[0,0],'k--',lw=0.6)
ax.annotate('',xy=(0,1.65),xytext=(0,-1.4),arrowprops=dict(arrowstyle='->',lw=0.8)); ax.text(0.05,1.6,'$y$')
ax.annotate('',xy=(-1.6,0),xytext=(0,0),arrowprops=dict(arrowstyle='->',lw=0.8)); ax.text(-1.85,0.03,'$z$'); ax.text(0.05,-0.22,'$O$',fontsize=10)
ax.add_patch(Rectangle((0.15,0.45),0.15,0.15,fc='k')); ax.annotate('$dA$',xy=(0.3,0.55),xytext=(0.7,0.9),arrowprops=dict(arrowstyle='-',lw=0.6))
ax.annotate('',xy=(0.55,0.52),xytext=(0.55,0),arrowprops=dict(arrowstyle='<->',lw=0.6)); ax.text(0.6,0.2,'$y$',fontsize=10)
ax.annotate('',xy=(-1.15,1.1),xytext=(-1.15,0),arrowprops=dict(arrowstyle='<->',lw=0.6)); ax.text(-1.45,0.5,'$c_1$')
ax.annotate('',xy=(-1.15,-1.2),xytext=(-1.15,0),arrowprops=dict(arrowstyle='<->',lw=0.6)); ax.text(-1.45,-0.65,'$c_2$')
save(fig,'fig5_13.png')
# ---------- 圖 5-14：剪力與彎矩（分佈載重 q 向下）----------
fig,ax=new(4.6,2.6,(-1.6,3.6),(-1.0,2.1))
element(ax,0,2,0,0.9,'down'); ax.text(1.0,1.5,'$q$',ha='center')
arr(ax,(-0.15,-0.2),(-0.15,0.95)); ax.text(-0.45,0.3,'$V$')
moment(ax,(-0.15,0.45),0.65,True,t1=250,t2=110); ax.text(-1.1,1.05,'$M$')
arr(ax,(2.15,1.0),(2.15,-0.15)); ax.text(2.25,-0.55,'$V+dV$')
moment(ax,(2.15,0.45),0.65,True,t1=-70,t2=70); ax.text(2.6,1.2,'$M+dM$')
ax.text(1.0,0.35,'$dx$',ha='center'); arr(ax,(-1.5,-0.8),(-0.9,-0.8),lw=0.8); ax.text(-0.85,-0.85,'$x$')
save(fig,'fig5_14.png')
print('ok')
# ---------- 圖 5-8：樑彎曲（懸臂樑受端點力 P 及其撓曲線）----------
fig,axs=plt.subplots(2,1,figsize=(4.6,5.0),gridspec_kw=dict(height_ratios=[1,2.4]))
ax=axs[0]; ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-0.6,5.2); ax.set_ylim(-0.7,1.0)
ax.add_patch(Rectangle((-0.25,-0.45),0.25,0.9,fc='white',ec='k',hatch='////',lw=0.8))
ax.add_patch(Rectangle((0,-0.1),4.4,0.2,fc='#e6e6e6',ec='k',lw=1)); ax.text(0.08,0.18,'A'); ax.text(4.25,0.18,'B')
arr(ax,(4.4,0.0),(4.4,0.85)); ax.text(4.5,0.75,'$P$'); ax.text(2.2,-0.62,'(a)',ha='center',fontsize=10)
ax=axs[1]; ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-0.6,4.0); ax.set_ylim(-1.6,4.4)
ax.add_patch(Rectangle((-0.25,-0.45),0.25,0.9,fc='white',ec='k',hatch='////',lw=0.8))
Rc=3.6; L=3.0; x=np.linspace(0,L,100); v=Rc-np.sqrt(Rc**2-x**2)
ax.plot(x,v,'k-',lw=1.6); ax.plot([0,L+0.5],[0,0],'k-',lw=0.6); ax.plot([L,L],[0,v[-1]],'k--',lw=0.8)
ax.text(0.08,0.12,'A'); ax.text(L+0.02,v[-1]+0.1,'B')
x1,x2=1.5,2.1; f=lambda s: Rc-np.sqrt(Rc**2-s**2)
fp=lambda s: s/np.sqrt(Rc**2-s**2)
pts=[];ns=[]
for s,lab in [(x1,'$m_1$'),(x2,'$m_2$')]:
    ax.plot(s,f(s),'ko',ms=3); n=np.array([-fp(s),1]); n/=np.linalg.norm(n); pts.append(np.array([s,f(s)])); ns.append(n)
    ax.text(s-0.35,f(s)+0.12,lab); ax.plot([s,s],[f(s),-0.9],':',color='0.5',lw=0.7)
A_=np.array([ns[0],-ns[1]]).T; tt=np.linalg.solve(A_,pts[1]-pts[0]); O=pts[0]+tt[0]*ns[0]
for p in pts: ax.plot([p[0],O[0]],[p[1],O[1]],'k-',lw=0.7)
ax.plot(*O,'ko',ms=3); ax.text(O[0]+0.1,O[1]+0.1,"$O'$"); ax.text((pts[0][0]+O[0])/2-0.35,(pts[0][1]+O[1])/2,r'$\rho$')
a0=np.degrees(np.arctan2(*(pts[0]-O)[::-1])); a1=np.degrees(np.arctan2(*(pts[1]-O)[::-1]))
ax.add_patch(Arc(O,1.2,1.2,theta1=min(a0,a1),theta2=max(a0,a1),lw=0.8)); ax.text(O[0]+0.45,O[1]-0.75,r'$d\theta$',fontsize=10)
ax.set_ylim(-1.6,O[1]+0.5)
ax.annotate('$ds$',xy=((x1+x2)/2,f((x1+x2)/2)),xytext=(2.6,-0.5),arrowprops=dict(arrowstyle='-',lw=0.6))
ax.annotate('',xy=(x1,-0.95),xytext=(0,-0.95),arrowprops=dict(arrowstyle='<->',lw=0.7)); ax.text(x1/2,-0.85,'$x$',ha='center')
ax.annotate('',xy=(x2,-1.2),xytext=(x1,-1.2),arrowprops=dict(arrowstyle='<->',lw=0.7)); ax.text(x2+0.1,-1.3,'$dx$')
ax.annotate('',xy=(0,1.5),xytext=(0,0.5),arrowprops=dict(arrowstyle='->',lw=0.8)); ax.text(0.05,1.45,'$y$')
arr(ax,(0.2,-0.35),(0.9,-0.35),lw=0.8); ax.text(0.95,-0.42,'$x$')
ax.text(1.5,-1.55,'(b)',ha='center',fontsize=10)
fig.tight_layout(); save(fig,'fig5_8.png')
# ---------- 圖 5-1：懸臂樑受外力作用（分佈力 f(x)、端點集中力 F0、彎矩 M0）----------
fig,ax=new(5.6,2.6,(-0.8,6.6),(-1.3,2.3))
ax.add_patch(Rectangle((-0.3,-0.7),0.3,1.4,fc='white',ec='k',hatch='////',lw=0.8))
ax.add_patch(Rectangle((0,-0.12),5,0.24,fc='#e6e6e6',ec='k',lw=1))
xs=np.linspace(0.2,4.8,12); fx=0.55+0.12*np.sin(xs*1.7)
for x,h in zip(xs,fx): arr(ax,(x,0.14),(x,0.14+h),lw=0.8,ms=7)
ax.plot(xs,0.14+fx,'k-',lw=0.8); ax.text(2.4,1.0,'$f(x)$',ha='center')
arr(ax,(5,0.12),(5,1.45),lw=1.3); ax.text(5.08,1.4,'$F_0$')
moment(ax,(5.35,0),0.5,True,t1=-80,t2=80); ax.text(5.9,0.45,'$M_0$')
ax.annotate('',xy=(0,1.9),xytext=(0,0.8),arrowprops=dict(arrowstyle='->',lw=0.8)); ax.text(0.06,1.85,'$w$')
ax.annotate('',xy=(6.4,0),xytext=(5.0,0),arrowprops=dict(arrowstyle='->',lw=0.8)); ax.text(6.42,-0.05,'$x$')
ax.annotate('',xy=(5,-0.9),xytext=(0,-0.9),arrowprops=dict(arrowstyle='<->',lw=0.8)); ax.text(2.5,-1.2,'$L$',ha='center')
save(fig,'fig5_1.png')
