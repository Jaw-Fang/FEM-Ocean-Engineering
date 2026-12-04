"""disp.py -- phase and group velocity of the L-layer non-hydrostatic model (interface/box q),
closed forms (8-17) and (8-19) of Chapter 8.
usage: python3 disp.py L [kh ...]          e.g.  python3 disp.py 3 1 2 3.1416 6"""
import sys, numpy as np
def Phi(kh, sig):
    """sum of 2*artanh(k h_k / 2) (x -> 1/x when x > 1) and its k-derivative times k"""
    kh = np.atleast_1d(np.asarray(kh, float)); s = np.zeros_like(kh); ds = np.zeros_like(kh)
    for d in sig:
        x = kh*d/2; xx = np.where(x > 1, 1/x, x)
        s += 2*np.arctanh(np.minimum(xx, 1-1e-15)); ds += kh*d/(1-x**2)
    return s, ds
def c_ratio(kh, sig):
    """c / c_exact"""
    P, _ = Phi(kh, sig); return np.sqrt(np.tanh(P)/np.tanh(kh))
def cg_ratio(kh, sig):
    """c_g / c_g,exact"""
    P, kP = Phi(kh, sig); n = 0.5 + kP/np.sinh(2*P); ne = 0.5 + kh/np.sinh(2*kh)
    return c_ratio(kh, sig)*n/ne
if __name__ == '__main__':
    L = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    khs = [float(v) for v in sys.argv[2:]] or [0.5, 1, 2, np.pi, 5, 8]
    sig = [1/L]*L
    print('L = %d (equal layers)\n    kh     c/c_exact   cg/cg_exact' % L)
    for kh in khs: print('%7.3f   %9.5f   %9.5f' % (kh, c_ratio(kh, sig)[0], cg_ratio(kh, sig)[0]))
