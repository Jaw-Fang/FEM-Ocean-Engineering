# 第六章 時間領域：程式

- heat1d.f90：一維熱傳遞，theta 法（6.3.1 節）。`heat1d n dt tend theta lump`
- wave1d.f90：一維長波（例 6-1 封閉水池），Newmark 法（6.2、6.3.2 節）。`wave1d n Cr nper mass beta`
- steps\：步驟 1、4
- figs\fig6_2.py：圖 6-2

## 表 6-1（wave1d）
```
wave1d 20 0.5 10 1 0
 n= 20 Cr= 0.500 mass=1 beta= 0.00
  T computed=  202.0834  T theory=  202.0834  T exact=  201.9275  rel. error=  7.72E-04
  max |eta| / a =  1.00E+00   volume change =  1.82E-15
wave1d 20 1.0 10 1 0
 n= 20 Cr= 1.000 mass=1 beta= 0.00
  T computed=  201.9275  T theory=  201.9275  T exact=  201.9275  rel. error= -8.88E-16
  max |eta| / a =  1.00E+00   volume change =  4.90E-14
wave1d 20 1.01 10 1 0
 n= 20 Cr= 1.010 mass=1 beta= 0.00   unstable at step   150
wave1d 20 0.5 10 0 0
 n= 20 Cr= 0.500 mass=0 beta= 0.00
  T computed=  201.6681  T theory=  201.6681  T exact=  201.9275  rel. error= -1.28E-03
  max |eta| / a =  1.00E+00   volume change =  9.55E-15
wave1d 20 0.57 10 0 0
 n= 20 Cr= 0.570 mass=0 beta= 0.00
  T computed=  201.6525  T theory=  201.6525  T exact=  201.9275  rel. error= -1.36E-03
  max |eta| / a =  1.00E+00   volume change =  1.42E-13
wave1d 20 0.6 10 0 0
 n= 20 Cr= 0.600 mass=0 beta= 0.00   unstable at step    70
wave1d 20 0.5 10 2 0
 n= 20 Cr= 0.500 mass=2 beta= 0.00
  T computed=  201.8758  T theory=  201.8758  T exact=  201.9275  rel. error= -2.56E-04
  max |eta| / a =  1.00E+00   volume change = -2.10E-13
wave1d 20 0.82 10 2 0
 n= 20 Cr= 0.820 mass=2 beta= 0.00   unstable at step   219
wave1d 20 0.5 10 0 0.25
 n= 20 Cr= 0.500 mass=0 beta= 0.25
  T computed=  201.8239  T theory=  201.8239  T exact=  201.9275  rel. error= -5.13E-04
  max |eta| / a =  1.00E+00   volume change =  7.98E-14
wave1d 20 2 10 0 0.25
 n= 20 Cr= 2.000 mass=0 beta= 0.25
  T computed=  203.3722  T theory=  203.3717  T exact=  201.9275  rel. error=  7.15E-03
  max |eta| / a =  1.00E+00   volume change = -6.02E-14
wave1d 20 5 10 0 0.25
 n= 20 Cr= 5.000 mass=0 beta= 0.25
  T computed=  211.6775  T theory=  211.7140  T exact=  201.9275  rel. error=  4.83E-02
  max |eta| / a =  9.99E-01   volume change = -4.66E-14
```
## 表 6-3（heat1d）
```
heat1d 10 0.0045 1 0 1
 n=  10 dt= 4.500E-03 theta=0.00 lump= 1 t= 0.99900
 u(0.5)=  0.00004536  exact=  0.00005224  max error= 6.874E-06
heat1d 10 0.006 1 0 1
 n=  10 dt= 6.000E-03 theta=0.00 lump= 1 t= 0.81000
 unstable: |u| > 10 at step    135
heat1d 10 0.0017 1 0 0
 n=  10 dt= 1.700E-03 theta=0.00 lump= 0 t= 0.99960
 u(0.5)=  0.00004396  exact=  0.00005193  max error= 7.965E-06
heat1d 10 0.0019 1 0 0
 n=  10 dt= 1.900E-03 theta=0.00 lump= 0 t= 0.65170
 unstable: |u| > 10 at step    343
heat1d 10 0.0045 1 0 0
 n=  10 dt= 4.500E-03 theta=0.00 lump= 0 t= 0.13500
 unstable: |u| > 10 at step     30
```
## 表 6-4（heat1d）
```
heat1d 160 0.02 0.1 1 0
 n= 160 dt= 2.000E-02 theta=1.00 lump= 0 t= 0.10000
 u(0.5)=  0.40626235  exact=  0.37270784  max error= 3.355E-02
heat1d 160 0.01 0.1 1 0
 n= 160 dt= 1.000E-02 theta=1.00 lump= 0 t= 0.10000
 u(0.5)=  0.39013226  exact=  0.37270784  max error= 1.742E-02
heat1d 160 0.005 0.1 1 0
 n= 160 dt= 5.000E-03 theta=1.00 lump= 0 t= 0.10000
 u(0.5)=  0.38158906  exact=  0.37270784  max error= 8.881E-03
heat1d 160 0.0025 0.1 1 0
 n= 160 dt= 2.500E-03 theta=1.00 lump= 0 t= 0.10000
 u(0.5)=  0.37718786  exact=  0.37270784  max error= 4.480E-03
heat1d 160 0.02 0.1 0.5 0
 n= 160 dt= 2.000E-02 theta=0.50 lump= 0 t= 0.10000
 u(0.5)=  0.37149646  exact=  0.37270784  max error= 1.211E-03
heat1d 160 0.01 0.1 0.5 0
 n= 160 dt= 1.000E-02 theta=0.50 lump= 0 t= 0.10000
 u(0.5)=  0.37239709  exact=  0.37270784  max error= 3.108E-04
heat1d 160 0.005 0.1 0.5 0
 n= 160 dt= 5.000E-03 theta=0.50 lump= 0 t= 0.10000
 u(0.5)=  0.37262135  exact=  0.37270784  max error= 8.649E-05
heat1d 160 0.0025 0.1 0.5 0
 n= 160 dt= 2.500E-03 theta=0.50 lump= 0 t= 0.10000
 u(0.5)=  0.37267736  exact=  0.37270784  max error= 3.048E-05
```
