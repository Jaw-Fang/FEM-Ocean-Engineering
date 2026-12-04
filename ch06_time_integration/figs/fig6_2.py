# 圖 6-2：一維波動方程式線性元素的數值頻率（(6-26)(6-27) 式）
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Noto Serif CJK TC','mathtext.fontset':'dejavuserif','font.size':9})
q=np.linspace(1e-4,np.pi,400)            # k dx
wl=2*np.sin(q/2)                          # omega_h dx / c
wc=np.sqrt(6*(1-np.cos(q))/(2+np.cos(q)))
wa=np.sqrt(12*(1-np.cos(q))/(5+np.cos(q)))
def cd(w,cr):                             # central difference: sin(om dt/2) = (dt/2) w
    s=np.clip(cr*w/2,-1,1); return 2*np.arcsin(s)/cr
fig,axs=plt.subplots(1,2,figsize=(7.0,3.0))
ax=axs[0]
ax.plot(q,wc/q,'-',color='#d62728',label='一致質量')
ax.plot(q,wl/q,'-',color='#1f5fbf',label='集中質量')
ax.plot(q,wa/q,'-',color='k',label='平均')
ax.axhline(1,color='0.6',lw=0.6)
ax.set_xlabel(r'$k\Delta x$'); ax.set_ylabel(r'$\omega_h/\omega$'); ax.set_xlim(0,np.pi); ax.set_ylim(0.6,1.4)
ax.set_title('(a) 空間離散（時間連續）',fontsize=9,loc='left'); ax.legend(fontsize=8,frameon=False)
ax=axs[1]
for cr,ls in [(0.5,'--'),(1.0,'-')]:
    ax.plot(q,cd(wl,cr)/q,ls,color='#1f5fbf',label=f'集中質量 Cr = {cr}')
ax.plot(q,cd(wc,0.5)/q,'--',color='#d62728',label='一致質量 Cr = 0.5')
ax.axhline(1,color='0.6',lw=0.6)
ax.set_xlabel(r'$k\Delta x$'); ax.set_xlim(0,np.pi); ax.set_ylim(0.6,1.4)
ax.set_title('(b) 加上中央差分（顯式法）',fontsize=9,loc='left'); ax.legend(fontsize=8,frameon=False)
fig.tight_layout(); fig.savefig('fig6_2.png',dpi=300)
