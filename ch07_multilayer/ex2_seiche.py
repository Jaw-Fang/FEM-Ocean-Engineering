import numpy as np, sys
from mlfem import Model, rect_mesh
l, W, h, a0, L = 3400.0, 200.0, 7.0, 0.6, 7
e = 0.9; nx = int(sys.argv[1]) if len(sys.argv)>1 else 11; C = None if (len(sys.argv)>2 and sys.argv[2]=='none') else 70.0
dt = float(sys.argv[3]) if len(sys.argv)>3 else 13.0
NL = not (len(sys.argv)>4 and sys.argv[4]=='lin')
X, Tr = rect_mesh(l, W, nx, 1)
m = Model(X, Tr, h, L=L, C=C, e=e)
x, y = X[:, 0], X[:, 1]
m.fix_u = np.isclose(x, 0) | np.isclose(x, l); m.fix_v = np.isclose(y, 0) | np.isclose(y, W)
k = np.pi/l; c = np.sqrt(9.81*h); om = k*c; T = 2*np.pi/om
m.eta = a0*np.cos(k*x)
xg = 927.27; i = m.nearest(xg, 0)
ts=[]; U=[]; Wv=[]; E=[]
nst = int(round(3*T/dt))
for s in range(nst):
    m.step(dt, nonlinear=NL); ts.append(m.t); U.append(m.u[:, i].copy()); Wv.append(m._wbar(m.u, m.v)[:, i].copy()); E.append(m.eta[i])
ts=np.array(ts); U=np.array(U); Wv=np.array(Wv); E=np.array(E)
print('T analytic %.1f s  node x=%.1f' % (T, X[i,0]))
ua = a0*np.sqrt(9.81/h)*np.sin(k*X[i,0])*np.sin(om*ts)
z1 = -(0.5*h/L); wa = -(h + z1)*a0*np.sqrt(9.81/h)*k*np.cos(k*X[i,0])*np.sin(om*ts)
for p in range(3):
    s=(ts>p*T)&(ts<=(p+1)*T)
    print('period %d: u1 max %.4f (analytic %.4f) | u7 max %.4f | w1 max %.2e (analytic %.2e) | eta max %.3f'%(p+1,U[s,0].max(),ua[s].max(),U[s,-1].max(),Wv[s,0].max(),wa[s].max(),E[s].max()))
np.savez('ex2_nx%d_%s%s.npz'%(nx,'C70' if C else 'noC','' if NL else '_lin'),t=ts,U=U,W=Wv,E=E,ua=ua,wa=wa,T=T)
