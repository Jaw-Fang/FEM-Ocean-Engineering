"""mlfem.py -- finite element multi-layer depth-integrated flow model
(reconstruction of Lee & Kuo, 1989, Proc. 11th Ocean Eng. Conf. in Taiwan, pp. 383-400)

Linear triangles, Galerkin method, hydrostatic pressure, L layers of constant thickness,
two-step explicit time integration with selective lumping (Kawahara et al., 1978).
L = 1 gives the depth-averaged (single-layer) shallow-water model.

Unknowns at the nodes: u[k], v[k] (layer means, k = 0..L-1 from the surface down), eta.
Equation numbers (eq.) refer to the 1989 paper.
"""
import numpy as np
import scipy.sparse as sp


# --------------------------------------------------------------------- mesh
def rect_mesh(Lx, Ly, nx, ny, pattern='chevron'):
    """structured triangles on [0,Lx]x[0,Ly]; nx, ny cells; returns X (N,2), T (E,3)"""
    xs = np.linspace(0, Lx, nx+1); ys = np.linspace(0, Ly, ny+1)
    X = np.array([[x, y] for x in xs for y in ys])
    nid = lambda i, j: i*(ny+1)+j
    T = []
    for i in range(nx):
        for j in range(ny):
            a, b, c, d = nid(i, j), nid(i+1, j), nid(i+1, j+1), nid(i, j+1)
            diag = (j % 2 == 0) if pattern == 'chevron' else True
            if diag: T += [[a, b, c], [a, c, d]]
            else:    T += [[a, b, d], [b, c, d]]
    return X, np.array(T)


class Model:
    def __init__(self, X, T, h, L=1, f=0.0, A=0.0, lam=0.0, C=None, rho=1000.0, g=9.81, e=0.9):
        """h: still-water depth (scalar); L: number of layers; f: Coriolis parameter;
        A: horizontal eddy viscosity (Pa s, eqs. 12-14); lam: interfacial shear coefficient
        (m^2, eqs. 15-16); C: Chezy coefficient (m^0.5/s, eqs. 18-19), None = no bottom friction;
        e: selective-lumping parameter (1 = lumped mass on both sides).
        Wind stress at the surface (generalising eq. 17): set self.tau_s = lambda t: (tau_sx, tau_sy) in Pa."""
        self.X, self.T = X, T; self.N = len(X); self.L = L
        self.h = h; self.hk = np.full(L, h/L)          # constant layer thickness
        self.f, self.A, self.lam, self.C, self.rho, self.g, self.e = f, A, lam, C, rho, g, e
        self._element_matrices()
        N = self.N; self.u = np.zeros((L, N)); self.v = np.zeros((L, N)); self.eta = np.zeros(N)
        self.t = 0.0
        self.fix_u = np.zeros(N, bool); self.fix_v = np.zeros(N, bool); self.fix_eta = np.zeros(N, bool)
        self.eta_bc = None                                # function t -> eta at fix_eta nodes
        self.tau_s = None                                 # surface wind stress, function of t

    # ------------------------------------------------ element coefficients, eqs. (44)-(56)
    def _element_matrices(self):
        X, T = self.X, self.T
        x = X[T, 0]; y = X[T, 1]                         # (E,3)
        D = (x[:, 1]-x[:, 0])*(y[:, 2]-y[:, 0]) - (x[:, 2]-x[:, 0])*(y[:, 1]-y[:, 0])   # 2 * area
        assert (D > 0).all(), 'elements must be counter-clockwise'
        a = D/2
        l, m, n = [0, 1, 2], [1, 2, 0], [2, 0, 1]
        b = (y[:, m]-y[:, n])/D[:, None]                 # dPhi_l/dx   (eq. 55)
        c = (x[:, n]-x[:, m])/D[:, None]                 # dPhi_l/dy   (eq. 56)
        self.a, self.b, self.c = a, b, c
        E = len(T); I = np.repeat(T, 3, axis=1).ravel(); J = np.tile(T, (1, 3)).ravel()
        Me = a[:, None, None]*(np.ones((3, 3))+np.eye(3))/12           # eq. (44)
        self.Mc = sp.csr_matrix((Me.ravel(), (I, J)), shape=(self.N,)*2)          # consistent mass
        self.ML = np.asarray(self.Mc.sum(axis=1)).ravel()                           # lumped mass
        Nx = np.broadcast_to((a[:, None, None]/3)*b[:, None, :], (E, 3, 3)); Ny = np.broadcast_to((a[:, None, None]/3)*c[:, None, :], (E, 3, 3))   # eqs. (48)-(49)
        self.Nx = sp.csr_matrix((Nx.ravel(), (I, J)), shape=(self.N,)*2)
        self.Ny = sp.csr_matrix((Ny.ravel(), (I, J)), shape=(self.N,)*2)
        bb = b[:, :, None]*b[:, None, :]; cc = c[:, :, None]*c[:, None, :]
        bc = b[:, :, None]*c[:, None, :]; cb = c[:, :, None]*b[:, None, :]
        mk = lambda Q: sp.csr_matrix(((a[:, None, None]*Q).ravel(), (I, J)), shape=(self.N,)*2)
        self.Sxx = mk(2*bb+cc); self.Syy = mk(bb+2*cc)                   # eqs. (50)-(51)
        self.Sxy = mk(bc); self.Syx = mk(cb)                             # eqs. (52)-(53)
        self.Me, self.Tel = Me, T

    def _Mbar(self, q):
        """selective lumping on the right-hand side: e*ML + (1-e)*Mc"""
        return self.e*self.ML*q + (1-self.e)*(self.Mc@q)

    def _advect(self, ue, ve, q):
        """Galerkin advection term  sum K^x u_b q_g + K^y v_b q_g  (eqs. 46-47), element by element"""
        T = self.Tel; Me = self.Me
        qx = np.einsum('ek,ek->e', self.b, q[T]); qy = np.einsum('ek,ek->e', self.c, q[T])   # gradients (const.)
        r = np.einsum('eab,eb->ea', Me, ue[T])*qx[:, None] + np.einsum('eab,eb->ea', Me, ve[T])*qy[:, None]
        out = np.zeros(self.N); np.add.at(out, T, r); return out

    def _wbar(self, u, v):
        """layer-mean vertical velocity, eqs. (41)-(42) (lumped mass)"""
        L = self.L; hk = self.hk; w = np.zeros((L, self.N))
        div = np.array([(self.Nx@(hk[k]*u[k]) + self.Ny@(hk[k]*v[k])) for k in range(L)])
        below = np.zeros(self.N)
        for k in range(L-1, -1, -1):
            w[k] = -(below + 0.5*div[k])/self.ML
            below += div[k]
        return w

    # ------------------------------------------------ right-hand sides, eqs. (24)-(26)
    def rhs(self, u, v, eta, nonlinear=True, t=0.0):
        L, hk, g, rho = self.L, self.hk, self.g, self.rho
        Fu = np.zeros_like(u); Fv = np.zeros_like(v)
        w = self._wbar(u, v) if (L > 1 and nonlinear) else None
        # interfacial shear (eqs. 15-17) and bottom friction (eqs. 18-19): tau at interfaces 0..L
        tx = np.zeros((L+1, self.N)); ty = np.zeros((L+1, self.N))
        if self.lam > 0 and L > 1:
            for k in range(L-1):
                dz = 0.5*(hk[k]+hk[k+1]); uz = (u[k]-u[k+1])/dz; vz = (v[k]-v[k+1])/dz
                s = np.sqrt(uz**2+vz**2); tx[k+1] = rho*self.lam*uz*s; ty[k+1] = rho*self.lam*vz*s
        if self.tau_s is not None:
            sx, sy = self.tau_s(t); tx[0] = sx; ty[0] = sy
        if self.C is not None:
            s = np.sqrt(u[-1]**2+v[-1]**2); tx[L] = rho*g/self.C**2*u[-1]*s; ty[L] = rho*g/self.C**2*v[-1]*s
        for k in range(L):
            fu = -g*(self.Nx@eta) + self.f*self._Mbar(v[k])
            fv = -g*(self.Ny@eta) - self.f*self._Mbar(u[k])
            if nonlinear:
                fu -= self._advect(u[k], v[k], u[k]); fv -= self._advect(u[k], v[k], v[k])
                if w is not None:                       # w du/dz, centred (third term of eq. 24)
                    up = u[k-1] if k > 0 else u[k]; dn = u[k+1] if k < L-1 else u[k]
                    vp = v[k-1] if k > 0 else v[k]; vd = v[k+1] if k < L-1 else v[k]
                    fac = 2*hk[k] if 0 < k < L-1 else hk[k]  # one-sided at top and bottom layer
                    fu -= self.ML*w[k]*(up-dn)/fac; fv -= self.ML*w[k]*(vp-vd)/fac
            if self.A > 0:
                fu -= self.A/rho*(self.Sxx@u[k] + self.Syx@v[k])
                fv -= self.A/rho*(self.Sxy@u[k] + self.Syy@v[k])
            # tau|_{z(k)}^{z(k-1)} = tau(top of layer) - tau(bottom of layer); index k (top), k+1 (bottom)
            Tx = tx[k]-tx[k+1]; Ty = ty[k]-ty[k+1]
            fu += self._Mbar(Tx)/(rho*hk[k]); fv += self._Mbar(Ty)/(rho*hk[k])
            Fu[k] = fu; Fv[k] = fv
        Fe = -sum(self.Nx@(hk[m]*u[m]) + self.Ny@(hk[m]*v[m]) for m in range(L))   # eq. (26), m = 1..L
        return Fu, Fv, Fe

    # ------------------------------------------------ two-step explicit scheme, eqs. (57)-(62)
    def _apply_bc(self, u, v, eta, t):
        u[:, self.fix_u] = 0.0; v[:, self.fix_v] = 0.0
        if self.eta_bc is not None: eta[self.fix_eta] = self.eta_bc(t, self.X[self.fix_eta])

    def step(self, dt, nonlinear=True):
        u, v, eta, t = self.u, self.v, self.eta, self.t
        ML = self.ML
        Fu, Fv, Fe = self.rhs(u, v, eta, nonlinear, t)
        uh = (self._Mbar_all(u) + 0.5*dt*Fu)/ML; vh = (self._Mbar_all(v) + 0.5*dt*Fv)/ML
        eh = (self._Mbar(eta) + 0.5*dt*Fe)/ML
        self._apply_bc(uh, vh, eh, t+0.5*dt)
        Fu, Fv, Fe = self.rhs(uh, vh, eh, nonlinear, t+0.5*dt)
        un = (self._Mbar_all(u) + dt*Fu)/ML; vn = (self._Mbar_all(v) + dt*Fv)/ML
        en = (self._Mbar(eta) + dt*Fe)/ML
        self._apply_bc(un, vn, en, t+dt)
        self.u, self.v, self.eta, self.t = un, vn, en, t+dt

    def _Mbar_all(self, q):
        return np.array([self._Mbar(q[k]) for k in range(self.L)])

    def nearest(self, x, y):
        return int(np.argmin((self.X[:, 0]-x)**2+(self.X[:, 1]-y)**2))
