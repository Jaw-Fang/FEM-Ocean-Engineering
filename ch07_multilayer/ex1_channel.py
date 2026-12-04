import numpy as np, sys
from mlfem import Model, rect_mesh
l, W, h, a, T = 200.0, 100.0, 4.0, 0.1, 200.0
e = float(sys.argv[1]) if len(sys.argv) > 1 else 0.9
dt = float(sys.argv[2]) if len(sys.argv) > 2 else 2.5
X, Tr = rect_mesh(l, W, 4, 2)
m = Model(X, Tr, h, L=1, e=e)
x, y = X[:, 0], X[:, 1]
m.fix_eta = np.isclose(x, 0); m.fix_u = np.isclose(x, l); m.fix_v = np.isclose(y, 0) | np.isclose(y, W)
w = 2*np.pi/T; m.eta_bc = lambda t, P: a*np.sin(w*t)*np.ones(len(P))
iE = m.nearest(l, W/2); iM = m.nearest(0, W/2)
nst = int(round(20*T/dt)); ts = []; eE = []; uM = []
for s in range(nst):
    m.step(dt); ts.append(m.t); eE.append(m.eta[iE]); uM.append(m.u[0, iM])
ts, eE, uM = map(np.array, (ts, eE, uM))
k = w/np.sqrt(9.81*h)
print('kl', k*l, ' analytic: end amp %.4f  mouth u amp %.4f' % (a/np.cos(k*l), a*np.sqrt(9.81/h)*np.tan(k*l)))
for p0 in (5, 10, 15, 19):
    s = (ts > p0*T) & (ts <= (p0+1)*T)
    print('period %2d-%2d: end eta max %.4f min %.4f | mouth u max %.4f min %.4f' % (p0, p0+1, eE[s].max(), eE[s].min(), uM[s].max(), uM[s].min()))
np.savez('ex1_e%.2f.npz' % e, t=ts, eE=eE, uM=uM)
