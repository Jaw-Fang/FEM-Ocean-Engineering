import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from renumber_compare import perms, stats
plt.rcParams.update({'font.family':'Noto Serif CJK TC','mathtext.fontset':'dejavuserif','font.size':9,'axes.unicode_minus':False})
B='#1f5fbf'; O='#e6550d'
X,Tri,arc0,P=perms(0.025); N=len(X); print('N',N)
sel=[1,2,3,4]; titles=['(a) 三角化程式的原始編號','(b) 依 $y$ 座標排序','(c) RCM（半圓節點不集中）','(d) 本章：半圓節點為第一層']
fig,ax=plt.subplots(1,4,figsize=(7.2,2.6),gridspec_kw=dict(wspace=0.25))
for a,k,tt in zip(ax,sel,titles):
    bw,env,ops,first,T,new=stats(X,Tri,arc0,P[k][1])
    for i in range(N): a.plot([first[i],i],[i,i],color=B,lw=0.5,alpha=0.8)
    nz=set()
    for t in T:
        for p in t:
            for q in t: nz.add((p,q))
    Q=np.array(list(nz)); a.plot(Q[:,1],Q[:,0],'s',color='k',ms=0.5,mew=0)
    an=new[arc0]; G=np.array([(p,q) for p in an for q in an])
    a.plot(G[:,1],G[:,0],'s',color=O,ms=0.5,mew=0)
    a.set_xlim(0,N); a.set_ylim(N,0); a.set_aspect('equal'); a.set_xticks([0,N]); a.set_yticks([0,N]); a.tick_params(labelsize=7)
    a.set_title('%s\n$b$ = %d，輪廓 %d 個'%(tt,bw,env),fontsize=7.5)
    print(tt,bw,env,ops)
fig.savefig('fig9A_1.png',dpi=300,bbox_inches='tight')
