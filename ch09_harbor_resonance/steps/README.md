# 第九章　程式的逐步建立（9.9 節）

每一步都是可以單獨編譯執行的程式，後一步沿用前一步的程序再加上新的部分；第五步就是上一層的 harbor_fem.f90。

| 步驟 | 檔案 | 新增的程序 | 檢查 |
|---|---|---|---|
| 1 | step1_mesh.f90 | read_mesh | 元素方向、總面積、半圓長度、半圓節點編號 |
| 2 | step2_elem.f90 | elem（(9-13) 式） | 勁度矩陣列和為 0；f = x 的積分等於面積；質量矩陣和等於面積 |
| 3 | step3_closed.f90 | envelope、addm、ldlt、ldlt_solve | 封閉水道與解析解 (9-25)；兩種節點編號；消能端 alpha = 1 |
| 4 | step4_hybrid.f90 | semicircle（(9-17)～(9-21) 式） | 例 9-1（等水深）與邊界元素法比較；級數項數 M |
| 5 | ../harbor_fem.f90 | kdisp、ccg、walls、主程式 | 例 9-2 與 (9-24) 式 |

```
gfortran -O2 step1_mesh.f90 -o step1      &&  ./step1 ex9_1a.msh
gfortran -O2 step2_elem.f90 -o step2      &&  ./step2 ex9_1a.msh
gfortran -O2 step3_closed.f90 -o step3    &&  ./step3
gfortran -O2 step4_hybrid.f90 -o step4    &&  ./step4 ex9_1a.msh     (ex9_1b.msh：Δ = 4 mm)
```

ex9_1a.msh、ex9_1b.msh 為例 9-1 的網格（Δ = 8 mm、4 mm，由 mesh9.py 產生）；e1bem_R.txt 為 harbor_bem.f90 計算例 9-1 的結果，步驟 4 用來比較。

## 執行結果（應得到的數字）

```
 nodes   2466  elements   4700  semicircle segments   79  wall segments  151
 elements with area <= 0 (clockwise):     0
 total area  8.224789E-02   min/max element area  9.831E-06  2.769E-05
 R0 =  0.200000   semicircle length  0.628277   pi*R0 =  0.628319
 wall length  1.042400
 semicircle nodes: max node number    80   (should be narc+1 =    80

 max |row sum| of the stiffness matrix (should be 0):  4.44E-16
 area, f=x in [K], 1 in [M]:  8.22478899E-02  8.22478899E-02  8.22478899E-02
 int y dA =  2.21034879E-03

 y first T  nx  20  ny  4  nodes   105  envelope     689  max error 7.567E-03  f(0) =  2.28647
 y first T  nx  40  ny  8  nodes   369  envelope    3937  max error 2.402E-03  f(0) =  2.28804
 y first T  nx  80  ny 16  nodes  1377  envelope   25793  max error 7.270E-04  f(0) =  2.28828
 y first F  nx  20  ny  4  nodes   105  envelope    1969  max error 7.567E-03  f(0) =  2.28647
 y first F  nx  40  ny  8  nodes   369  envelope   14177  max error 2.402E-03  f(0) =  2.28804
 y first F  nx  80  ny 16  nodes  1377  envelope  107713  max error 7.270E-04  f(0) =  2.28828
 exact f(0) =  2.28829
 absorbing end: nx  20  min |f|  4.99504  max |f|  5.01015  max error 1.043E-02
 absorbing end: nx  40  min |f|  4.99829  max |f|  5.00300  max error 3.061E-03
 absorbing end: nx  80  min |f|  4.99946  max |f|  5.00087  max error 8.783E-04
 exact |f| = 1/k =  5.00000

 kl 1.000  M  5  R (FEM)   2.58243  R (BEM)   2.59444  diff -0.463 %
 kl 1.400  M  5  R (FEM)   6.87914  R (BEM)   6.81651  diff  0.919 %
 kl 2.000  M  6  R (FEM)   1.41193  R (BEM)   1.40399  diff  0.565 %
 kl 3.000  M  6  R (FEM)   0.95860  R (BEM)   0.95766  diff  0.098 %
 kl 4.000  M  7  R (FEM)   2.30282  R (BEM)   2.33439  diff -1.352 %
 kl 4.000  M  0  R (FEM)   2.26774  R (BEM)   2.33439  diff -2.855 %
 kl 4.000  M  1  R (FEM)   2.26774  R (BEM)   2.33439  diff -2.855 %
 kl 4.000  M  3  R (FEM)   2.30274  R (BEM)   2.33439  diff -1.356 %
 kl 4.000  M  7  R (FEM)   2.30282  R (BEM)   2.33439  diff -1.352 %
```
