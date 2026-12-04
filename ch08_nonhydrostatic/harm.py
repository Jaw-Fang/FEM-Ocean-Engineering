"""harm.py -- least-squares harmonic analysis of nhflume gauge output (Chapter 8)
usage: python3 harm.py out_gauges.txt period nper [x1 x2 k1 k2]
  fits eta = a0 + sum_{n=1..3} [A_n cos(n w t) + B_n sin(n w t)] over the last nper periods,
  prints |eta_1|, |eta_2| at every gauge; with x1 x2 k1 k2 also splits the second harmonic
  into a bound part exp(2i k1 x) and a free part exp(i k2 x) for x1 <= x <= x2."""
import sys, numpy as np
fn, T, nper = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
d = np.loadtxt(fn); t = d[:, 0]; E = d[:, 2:]
x = np.array(open(fn).readlines()[1].split('=')[1].split(), float)
w = 2*np.pi/T; m = t > t[-1]-nper*T-1e-9; tt = t[m]
G = np.column_stack([np.ones_like(tt)]+[f(n*w*tt) for n in (1, 2, 3) for f in (np.cos, np.sin)])
c, *_ = np.linalg.lstsq(G, E[m], rcond=None)
e1 = c[1]+1j*c[2]; e2 = c[3]+1j*c[4]
print('#      x       mean        |eta1|       |eta2|')
for i in range(len(x)): print('%8.3f %12.5e %12.5e %12.5e' % (x[i], c[0, i], abs(e1[i]), abs(e2[i])))
if len(sys.argv) > 7:
    x1, x2, k1, k2 = map(float, sys.argv[4:8]); s = (x >= x1) & (x <= x2)
    A = np.c_[np.exp(2j*k1*x[s]), np.exp(1j*k2*x[s])]; b, *_ = np.linalg.lstsq(A, e2[s], rcond=None)
    print('# mean |eta1| = %.5e ; bound = %.5e ; free = %.5e' % (np.mean(abs(e1[s])), abs(b[0]), abs(b[1])))
