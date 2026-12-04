"""ex4: wind-driven circulation in a closed basin (steady state), quadratic interfacial shear (eqs. 15-16)"""
import numpy as np, sys
from scipy.optimize import brentq
from mlfem import Model, rect_mesh
g, rho = 9.81, 1000.0
l, W, h, lam, C, taus = 5000.0, 200.0, 10.0, 0.25, 50.0, 0.1
def analytic(nz=4000):
    z = np.linspace(-h, 0, nz+1)
    def prof(S):
        tau = taus + rho*g*S*z                             # tau(z), linear in z in the steady state
        uz = np.sign(tau)*np.sqrt(np.abs(tau)/(rho*lam))
        tb = tau[0]; ub = np.sign(tb)*np.sqrt(abs(tb)*C**2/(rho*g))
        u = ub + np.concatenate([[0], np.cumsum(0.5*(uz[1:]+uz[:-1])*np.diff(z))])
        return u
    flux = lambda S: np.trapezoid(prof(S), z)
    S = brentq(flux, 1e-9, 10*taus/(rho*g*h)); return z, prof(S), S
def run(L, nx=20, dt=5.0, tend=60000.0):
    X, Tr = rect_mesh(l, W, nx, 1)
    m = Model(X, Tr, h, L=L, lam=lam, C=C, e=0.9)
    x, y = X[:, 0], X[:, 1]
    m.fix_u = np.isclose(x, 0) | np.isclose(x, l); m.fix_v = np.isclose(y, 0) | np.isclose(y, W)
    Tr_ = 3000.0; m.tau_s = lambda t: (taus*min(1.0, t/Tr_), 0.0)
    i = m.nearest(l/2, 0); hist = []
    while m.t < tend - 1e-9:
        m.step(dt)
        if int(round(m.t/dt)) % 200 == 0: hist.append((m.t, m.u[0, i], m.u[-1, i]))
    slope = np.polyfit(x[np.isclose(y, 0)], m.eta[np.isclose(y, 0)], 1)[0]
    return m.u[:, i], slope, np.array(hist)
if __name__ == '__main__':
    z, ua, S = analytic()
    print('analytic: surface slope %.3e (3 tau/(2 rho g h) for const. viscosity would be %.3e); u(0) %.4f u(-h) %.4f' % (S, 1.5*taus/(rho*g*h), ua[-1], ua[0]))
    res = {}
    for L in [int(a) for a in (sys.argv[1:] or ['5', '10', '20'])]:
        uk, sl, hist = run(L)
        zc = -h*(np.arange(L)+0.5)/L
        ua_k = np.array([np.mean(ua[(z <= -h*k/L) & (z >= -h*(k+1)/L)]) for k in range(L)])
        print('L=%2d slope %.3e | layer means FEM vs analytic: top %.4f/%.4f  bottom %.4f/%.4f  max diff %.4f | change in last 10000 s: %.1e'
              % (L, sl, uk[0], ua_k[0], uk[-1], ua_k[-1], np.abs(uk-ua_k).max(), abs(hist[-1, 1]-hist[-11, 1]) if len(hist) > 11 else -1))
        res[L] = (zc, uk, hist)
    np.savez('ex4.npz', z=z, ua=ua, S=S, **{('L%d_z' % L): r[0] for L, r in res.items()}, **{('L%d_u' % L): r[1] for L, r in res.items()}, **{('L%d_h' % L): r[2] for L, r in res.items()})
