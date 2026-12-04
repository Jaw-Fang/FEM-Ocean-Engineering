import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
plt.rcParams.update({'font.family':'Noto Serif CJK TC','mathtext.fontset':'dejavuserif','font.size':8.5})
fig=plt.figure(figsize=(7.2,4.6))
# (a) mesh and assembly
ax=fig.add_axes([0.0,0.40,1.0,0.58]); ax.set_xlim(-0.3,10.3); ax.set_ylim(0.7,5.2); ax.axis('off')
ax.text(-0.2,5.0,'(a) 元素的節點號碼 conn(e,1:2) 與累加到 [K]',fontsize=9)
xs=[0.3+0.9*i for i in range(5)]
ax.plot([xs[0],xs[-1]],[4.0,4.0],'k-',lw=1)
for i,x in enumerate(xs):
    ax.plot(x,4.0,'ko',ms=4); ax.text(x,3.65,str(i+1),ha='center',fontsize=8)
for e in range(4):
    xc=(xs[e]+xs[e+1])/2
    ax.add_patch(Rectangle((xc-0.15,4.15),0.3,0.32,fill=False,lw=0.7,ec='#1f5fbf' if e==1 else 'k'))
    ax.text(xc,4.31,str(e+1),ha='center',va='center',fontsize=8,color='#1f5fbf' if e==1 else 'k')
ax.text(xs[0],3.25,'x = 0',ha='center',fontsize=7.5); ax.text(xs[-1],3.25,'x = 1',ha='center',fontsize=7.5)
# conn table
ty=2.75
ax.text(0.2,ty,'e',fontsize=8); ax.text(0.8,ty,'conn(e,1)',fontsize=8); ax.text(2.1,ty,'conn(e,2)',fontsize=8)
for e in range(4):
    c='#1f5fbf' if e==1 else 'k'
    ax.text(0.22,ty-0.45*(e+1),str(e+1),fontsize=8,color=c); ax.text(1.2,ty-0.45*(e+1),str(e+1),fontsize=8,color=c); ax.text(2.5,ty-0.45*(e+1),str(e+2),fontsize=8,color=c)
# element matrix
ex=4.6; ey=2.3; s=0.55
ax.text(ex+0.55,ey+1.55,'元素 2 的 [k]',ha='center',fontsize=8,color='#1f5fbf')
for i in range(2):
    for j in range(2):
        ax.add_patch(Rectangle((ex+j*s,ey+(1-i)*s),s,s,fc='#dbe6f7',ec='#1f5fbf',lw=0.7))
        ax.text(ex+j*s+s/2,ey+(1-i)*s+s/2,'k$_{%d%d}$'%(i+1,j+1),ha='center',va='center',fontsize=7.5)
ax.text(ex-0.25,ey+1.5*s,'2',fontsize=7,color='0.4',ha='center'); ax.text(ex-0.25,ey+0.5*s,'3',fontsize=7,color='0.4',ha='center')
ax.text(ex+0.5*s,ey+2*s+0.12,'2',fontsize=7,color='0.4',ha='center'); ax.text(ex+1.5*s,ey+2*s+0.12,'3',fontsize=7,color='0.4',ha='center')
# global matrix
gx=7.4; gy=1.0; g=0.5
ax.text(gx+2.5*g,gy+5*g+0.35,'整個問題的 [K]（5×5）',ha='center',fontsize=8)
for i in range(5):
    for j in range(5):
        band=abs(i-j)<=1
        fc='#dbe6f7' if (i in (1,2) and j in (1,2)) else ('0.92' if band else 'white')
        ax.add_patch(Rectangle((gx+j*g,gy+(4-i)*g),g,g,fc=fc,ec='0.5',lw=0.5))
        if not band: ax.text(gx+j*g+g/2,gy+(4-i)*g+g/2,'0',ha='center',va='center',fontsize=7,color='0.6')
for i in range(5):
    ax.text(gx-0.2,gy+(4-i)*g+g/2,str(i+1),fontsize=7,color='0.4',ha='center',va='center')
    ax.text(gx+i*g+g/2,gy+5*g+0.1,str(i+1),fontsize=7,color='0.4',ha='center')
ax.annotate('',xy=(gx+0.5*g,gy+3*g),xytext=(ex+2*s+0.1,ey+s),arrowprops=dict(arrowstyle='->',lw=0.8,color='#1f5fbf'))
ax.text(5.8,1.45,'K(node(i),node(j))\n  += k(i,j)',fontsize=7.5,color='#1f5fbf',ha='center')
# (b) flow
bx=fig.add_axes([0.0,0.0,1.0,0.38]); bx.set_xlim(0,10); bx.set_ylim(0.6,4); bx.axis('off')
bx.text(0.05,3.8,'(b) fem1d.f90 的計算順序（括號為 2.5 節的項目）與建立步驟',fontsize=9)
st=[('(1)(2)(3)\n節點、元素','步驟 1'),('(4) 元素矩陣\n(2-29)(2-32)','步驟 2'),('(4) 累加\n[K]、{F}','步驟 3'),('(5) Delta 函數','步驟 5'),('(6) 邊界條件\n(7) 求解','步驟 4'),('(8) 結果、通量\n(2-105)(2-106)','步驟 5')]
for j,(t,s_) in enumerate(st):
    x=0.1+j*1.65
    bx.add_patch(FancyBboxPatch((x,1.4),1.38,1.7,boxstyle='round,pad=0.04,rounding_size=0.12',fc='white',ec='k',lw=0.8))
    bx.text(x+0.69,2.45,t,ha='center',va='center',fontsize=7.8)
    bx.text(x+0.69,1.7,s_,ha='center',va='center',fontsize=7.5,color='#1f5fbf')
    if j<5: bx.annotate('',xy=(x+1.63,2.25),xytext=(x+1.43,2.25),arrowprops=dict(arrowstyle='->',lw=0.8))
bx.text(0.1,0.9,'每個步驟完成後先執行並檢查，再進行下一個步驟（表 2-2）。',fontsize=8)
fig.savefig('fig2_10.png',dpi=300,bbox_inches='tight')
