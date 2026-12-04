# 圖 E2-1、E2-2：練習問題 2-1、2-2 的結果（fem1d.f90 的輸出）
import numpy as np, subprocess, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Noto Serif CJK TC','mathtext.fontset':'dejavuserif','font.size':10})
def run(args):
    out=subprocess.run(['../fem1d']+args,capture_output=True,text=True).stdout.split('\n')
    rows=[l.split() for l in out if l.strip()[:1].isdigit() and len(l.split())==5]
    a=np.array([[float(v) for v in r] for r in rows]); return a[:,1],a[:,2]
def exact(x,fh=0,xd=0.5):
    u=x-np.sinh(x)/np.sinh(1)
    if fh: lo=np.minimum(x,xd); hi=np.maximum(x,xd); u=u+fh*np.sinh(lo)*np.sinh(1-hi)/np.sinh(1)
    return u
xs=np.linspace(0,1,401)
for name,args,fh in [('figE2_1',['4'],0),('figE2_2',['20','0.08','0.5'],0.08)]:
    x,u=run(args)
    fig,ax=plt.subplots(figsize=(5.2,3.4))
    ax.plot(xs,exact(xs,fh),'-',color='#d62728',lw=1.2,label='理論解')
    ax.plot(x,u,'o-',color='#1f5fbf',ms=4,lw=1.0,label=f'數值解（{len(x)-1} 個元素）')
    ax.set_xlabel('$x$'); ax.set_ylabel('$u$'); ax.set_xlim(0,1); ax.set_ylim(0,None)
    ax.legend(frameon=False,fontsize=9); fig.tight_layout(); fig.savefig(name+'.png',dpi=300)
print('ok')
