# 第四章 二維元素：程式

- fem2dq.f90：四邊形 4、8 節點等參數元素（4.3 節）。`fem2dq 輸入檔 輸出名`
- quadmesh.f90：矩形領域網格。`quadmesh nx ny Lx Ly npe k b f 輸出檔`
- patch_q4.msh、patch_q8_lin.msh、patch_q8_quad.msh：patch test
- sq_4_n.msh、sq_8_n.msh：單位正方形 -∇²u = 1（表 4-2）
- steps\：步驟 1～3

## fem2dq patch_q4.msh patch_q4
```
 nodes     9  elements     4  npe 4  Gauss 2
 total area (sum of w|J|) =    4.00000000
 u min, max =  0.00000000E+00  6.00000000E+00
```
## fem2dq patch_q8_lin.msh patch_q8_lin
```
 nodes    21  elements     4  npe 8  Gauss 3
 total area (sum of w|J|) =    4.00000000
 u min, max =  0.00000000E+00  6.00000000E+00
```
## fem2dq patch_q8_quad.msh patch_q8_quad
```
 nodes    21  elements     4  npe 8  Gauss 3
 total area (sum of w|J|) =    4.00000000
 u min, max = -4.00000000E+00  5.00000000E+00
```
## fem2dq sq_4_8.msh sq_4_8
```
 nodes    81  elements    64  npe 4  Gauss 2
 total area (sum of w|J|) =    1.00000000
 u min, max =  0.00000000E+00  7.45983014E-02
```
## fem2dq sq_8_8.msh sq_8_8
```
 nodes   225  elements    64  npe 8  Gauss 3
 total area (sum of w|J|) =    1.00000000
 u min, max =  0.00000000E+00  7.36624141E-02
```

## 中心點 u（解析值 0.0736713533）
```
npe 4  n  2  u 0.0937500000  error 2.008e-02
npe 4  n  4  u 0.0776785714  error 4.007e-03
npe 4  n  8  u 0.0745983014  error 9.269e-04
npe 4  n 16  u 0.0738993061  error 2.280e-04
npe 8  n  2  u 0.0674157303  error -6.256e-03
npe 8  n  4  u 0.0735236306  error -1.477e-04
npe 8  n  8  u 0.0736624141  error -8.939e-06
npe 8  n 16  u 0.0736707964  error -5.569e-07
```
