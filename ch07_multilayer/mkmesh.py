"""mkmesh.py : mesh files and namelists for the four examples of Chapter 7
   python mkmesh.py  -> ex1_channel, ex2_seiche, ex3_wind, ex4_harbour (mesh_*.txt, *.nml)"""
import numpy as np
def rect(Lx, Ly, nx, ny):
    xs = np.linspace(0, Lx, nx+1); ys = np.linspace(0, Ly, ny+1)
    X = np.array([[x, y] for x in xs for y in ys]); nid = lambda i, j: i*(ny+1)+j; T = []
    for i in range(nx):
        for j in range(ny):
            a, b, c, d = nid(i, j), nid(i+1, j), nid(i+1, j+1), nid(i, j+1)
            T += [[a, b, c], [a, c, d]] if j % 2 == 0 else [[a, b, d], [b, c, d]]
    return X, np.array(T)
def write(name, X, T, code):
    with open('mesh_%s.txt' % name, 'w') as f:
        f.write('%d\n' % len(X)); [f.write('%14.4f %14.4f %d\n' % (x, y, c)) for (x, y), c in zip(X, code)]
        f.write('%d\n' % len(T)); [f.write('%d %d %d\n' % tuple(t+1)) for t in T]
def nml(name, **kw):
    s = "&run\n meshfile='mesh_%s.txt', out='%s',\n" % (name, name)
    for k, v in kw.items():
        if isinstance(v, bool): v = '.true.' if v else '.false.'
        elif isinstance(v, (list, tuple)): v = ', '.join('%g' % q for q in v)
        s += ' %s = %s,\n' % (k, v)
    open(name+'.nml', 'w').write(s+'/\n')
iso = np.isclose
# example 7-1: channel 200 m x 100 m, open at x = 0
X, T = rect(200, 100, 4, 2); x, y = X.T
code = 1*iso(x, 200) + 2*(iso(y, 0) | iso(y, 100)) + 4*iso(x, 0)
write('ex1_channel', X, T, code)
nml('ex1_channel', nlayer=1, h=4.0, e=0.9, dt=2.5, tend=8000.0, nout=1, amp=0.1, period=200.0, tide_type=0,
    ngauge=2, gx=[200, 0], gy=[50, 50])
# example 7-2: basin seiche 3400 m x 200 m, 7 layers
X, T = rect(3400, 200, 11, 1); x, y = X.T
code = 1*(iso(x, 0) | iso(x, 3400)) + 2*(iso(y, 0) | iso(y, 200))
write('ex2_seiche', X, T, code)
nml('ex2_seiche', nlayer=7, h=7.0, chezy=70.0, e=0.9, dt=13.0, tend=2470.0, nout=1, eta0=0.6, lx0=3400.0,
    ngauge=2, gx=[927.27, 0], gy=[0, 0])
# example 7-3: wind-driven closed basin 5000 m x 200 m, 10 layers
X, T = rect(5000, 200, 20, 1); x, y = X.T
code = 1*(iso(x, 0) | iso(x, 5000)) + 2*(iso(y, 0) | iso(y, 200))
write('ex3_wind', X, T, code)
nml('ex3_wind', nlayer=10, h=10.0, lam=0.25, chezy=50.0, e=0.9, dt=5.0, tend=60000.0, nout=200, taus=0.1, tramp=3000.0,
    ngauge=1, gx=[2500], gy=[0])
# example 7-4: rectangular harbour 109 km x 37 km, entrance on y = 37 km for x <= 72.666 km
X, T = rect(109000, 37000, 9, 3); x, y = X.T
top = iso(y, 37000); op = top & (x <= 72667)
code = 1*(iso(x, 0) | iso(x, 109000)) + 2*(iso(y, 0) | (top & ~op)) + 4*op
write('ex4_harbour', X, T, code)
nml('ex4_harbour', nlayer=1, h=36.6, e=0.9, dt=200.0, tend=156240.0, nout=1, amp=1.31, period=44640.0, tide_type=1,
    ngauge=2, gx=[109000, 36333], gy=[12333, 37000])
print('mesh and namelist files written')
