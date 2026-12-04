import numpy as np, sys
from mlfem import Model, rect_mesh
Lx, Ly, h, a, T = 109000.0, 37000.0, 36.6, 1.31, 12.4*3600
nx, ny = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv)>2 else (9, 3)
dt = float(sys.argv[3]) if len(sys.argv)>3 else 200.0
X, Tr = rect_mesh(Lx, Ly, nx, ny)
m = Model(X, Tr, h, L=1, e=0.9)
x, y = X[:, 0], X[:, 1]
top = np.isclose(y, Ly); op = top & (x <= 72666.7)
m.fix_eta = op; m.fix_u = np.isclose(x, 0) | np.isclose(x, Lx); m.fix_v = np.isclose(y, 0) | (top & ~op)
m.eta_bc = lambda t, P: a*(1-np.cos(2*np.pi*t/T))*np.ones(len(P))
iE = m.nearest(109000, 12333); iV = m.nearest(36333, 37000)
ts=[];E=[];V=[]; snaps={}
for s in range(int(round(3.5*T/dt))):
    m.step(dt); ts.append(m.t); E.append(m.eta[iE]); V.append(m.v[0, iV])
    for tt in (2.5, 2.75, 3.0, 3.25):
        if abs(m.t-tt*T) < dt/2: snaps[tt]=(m.eta.copy(), m.u[0].copy(), m.v[0].copy())
ts=np.array(ts);E=np.array(E);V=np.array(V); s=ts>2*T
print('mesh',nx,ny,'node E',X[iE],'node V',X[iV])
print('eta at end: max %.3f min %.3f (mouth 0..2.62) | v at mouth: max %.3f min %.3f'%(E[s].max(),E[s].min(),V[s].max(),V[s].min()))
np.savez('ex3_%dx%d.npz'%(nx,ny),t=ts,E=E,V=V,X=X,T=Tr,**{('s%.2f'%k):np.array(v) for k,v in snaps.items()})
