# 第三章 二維問題：程式

- fem2d.f90：三角形線性元素程式（3.3 節）。`fem2d 輸入檔 輸出名`
- rectmesh.f90：矩形領域網格。`rectmesh nx ny Lx Ly uleft uright 輸出檔`
- ex3_1.msh：3.1 節計算例（圖 3-8）
- e3_1.msh：練習問題 3-1（rectmesh 4 4 6 6 300 0）
- e3_2_8/16/32/64.msh：練習問題 3-2（rectmesh 後加 MATERIAL、POINT、LINE）
- steps\：3.3.2 節步驟 1～3
- figs\fig3_19.py：圖 3-19（需先執行 e3_2_8、e3_2_64）

## fem2d ex3_1.msh ex3_1
```
 nodes     9   elements     9
 total source (sum of F)  =  2.000000E+00
 outflow through essential boundaries =  2.000000E+00
 u min, max =  0.000000E+00  3.937676E+00
```
## fem2d e3_1.msh e3_1
```
 nodes    25   elements    32
 total source (sum of F)  =  0.000000E+00
 outflow through essential boundaries = -2.344791E-13
 u min, max =  0.000000E+00  3.000000E+02
```
## fem2d e3_2_8.msh e3_2_8
```
 nodes    45   elements    64
 total source (sum of F)  = -3.177682E+03
 outflow through essential boundaries = -3.177682E+03
 u min, max =  1.600122E+02  2.000000E+02
```
## fem2d e3_2_64.msh e3_2_64
```
 nodes  2145   elements  4096
 total source (sum of F)  = -3.177682E+03
 outflow through essential boundaries = -3.177682E+03
 u min, max =  1.323232E+02  2.000000E+02
```

## ex3_1_nodes.txt
```
#  node        x            y            u          outflow
      1  0.000000E+00  2.000000E+00  3.937676E+00  0.000000E+00
      2  2.500000E+00  2.000000E+00  1.293912E+00  0.000000E+00
      3  3.500000E+00  2.000000E+00  0.000000E+00  6.469561E-01
      4  0.000000E+00  1.000000E+00  3.923504E+00  0.000000E+00
      5  1.500000E+00  1.000000E+00  2.430180E+00  0.000000E+00
      6  2.500000E+00  1.000000E+00  1.353044E+00  0.000000E+00
      7  3.500000E+00  1.000000E+00  0.000000E+00  1.353044E+00
      8  0.000000E+00  0.000000E+00  3.903400E+00  0.000000E+00
      9  2.500000E+00  0.000000E+00  1.688084E+00  0.000000E+00
```
