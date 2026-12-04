# 圖 4-14：兩個方向各 3 點的高斯積分點（9 點）與加權因子
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Noto Serif CJK TC','mathtext.fontset':'dejavuserif','font.size':10})
g=np.sqrt(0.6); pts=[-g,0,g]; w=['5/9','8/9','5/9']; wf=[[25,40,25],[40,64,40],[25,40,25]]
fig,ax=plt.subplots(figsize=(5.6,5.0)); ax.set_aspect('equal'); ax.axis('off')
ax.plot([-1,1,1,-1,-1],[-1,-1,1,1,-1],'k-',lw=1)
ax.annotate('',xy=(1.35,0),xytext=(-1.0,0),arrowprops=dict(arrowstyle='->',lw=0.8)); ax.text(1.38,-0.04,r'$\xi$')
ax.annotate('',xy=(0,1.35),xytext=(0,-1.0),arrowprops=dict(arrowstyle='->',lw=0.8)); ax.text(0.04,1.36,r'$\eta$')
l=0
for m,eta in enumerate(pts):
    for n,xi in enumerate(pts):
        l+=1
        ax.plot(xi,eta,'x',color='#1f5fbf',ms=8,mew=1.6)
        ax.text(xi,eta+0.1,f'$l={l}$',ha='center',fontsize=8.5,bbox=dict(fc='white',ec='none',pad=0.5))
        ax.text(xi,eta-0.17,rf'$\bar w_{l}={wf[m][n]}/81$',ha='center',fontsize=8.5,bbox=dict(fc='white',ec='none',pad=0.5))
    ax.text(-1.15,eta,rf'$\eta_{m+1}={["-\\sqrt{3/5}","0","\\sqrt{3/5}"][m]}$'+'\n'+rf'$w_{m+1}={w[m]}$',ha='right',va='center',fontsize=8.5)
for n,xi in enumerate(pts):
    ax.text(xi,-1.18,rf'$\xi_{n+1}={["-\\sqrt{3/5}","0","\\sqrt{3/5}"][n]}$'+'\n'+rf'$w_{n+1}={w[n]}$',ha='center',va='top',fontsize=8.5)
ax.text(0.55,1.12,r'$\bar w_l=w_m\,w_n$',fontsize=9.5)
ax.set_xlim(-1.9,1.5); ax.set_ylim(-1.55,1.45)
fig.savefig('fig4_14.png',dpi=300,bbox_inches='tight')
