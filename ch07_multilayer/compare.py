import sys, numpy as np, re
from mlfem import Model
def readmesh(f):
    L = open(f).read().split('\n'); n = int(L[0]); P = np.array([[float(v) for v in l.split()] for l in L[1:1+n]])
    ne = int(L[1+n]); T = np.array([[int(v) for v in l.split()] for l in L[2+n:2+n+ne]])-1
    return P[:, :2], T, P[:, 2].astype(int)
def nml(f):
    d = {}
    for k, v in re.findall(r"(\w+)\s*=\s*([^=]+?),\s*\n", open(f).read()):
        v = v.strip().strip("'")
        try: d[k] = [float(q) for q in v.split(',')] if ',' in v else float(v)
        except ValueError: d[k] = v
    return d
for c in ['ex1_channel', 'ex2_seiche', 'ex3_wind', 'ex4_harbour']:
    p = nml(c+'.nml'); X, T, code = readmesh('mesh_%s.txt' % c); L = int(p.get('nlayer', 1))
    m = Model(X, T, p['h'], L=L, lam=p.get('lam', 0), C=p.get('chezy') or None, e=p['e'])
    m.fix_u = (code & 1) > 0; m.fix_v = (code & 2) > 0; m.fix_eta = (code & 4) > 0
    if p.get('amp'):
        a, P, tt = p['amp'], p['period'], p.get('tide_type', 0)
        m.eta_bc = (lambda t, Q, a=a, P=P: a*np.sin(2*np.pi*t/P)*np.ones(len(Q))) if tt < .5 else (lambda t, Q, a=a, P=P: a*(1-np.cos(2*np.pi*t/P))*np.ones(len(Q)))
    if p.get('eta0'): m.eta = p['eta0']*np.cos(np.pi*X[:, 0]/p['lx0'])
    if p.get('taus'): m.tau_s = lambda t, s=p['taus'], r=p['tramp']: (s*min(1.0, t/r), 0.0)
    gx = np.atleast_1d(p['gx']); gy = np.atleast_1d(p['gy']); ig = [m.nearest(a, b) for a, b in zip(gx, gy)]
    nout = int(p['nout']); rows = []
    for s in range(int(round(p['tend']/p['dt']))):
        m.step(p['dt'])
        if (s+1) % nout == 0: rows.append(np.concatenate([[m.t]]+[np.concatenate([[m.eta[i]], m.u[:, i], m.v[:, i]]) for i in ig]))
    py = np.array(rows); fo = np.loadtxt(c+'_gauges.txt')
    print('%-12s rows %d/%d  max |Fortran - Python| = %.2e  (max |value| %.2e)' % (c, len(fo), len(py), np.abs(fo-py).max(), np.abs(py[:, 1:]).max()))
