# 第七章　程式的逐步建立（7.6 節）

每一步都是可以單獨編譯執行的程式，後一步沿用前一步的程序再加上新的部分；第五步就是上一層的 mlfem.f90。

| 步驟 | 檔案 | 新增的程序 | 檢查 |
|---|---|---|---|
| 1 | step1_geom.f90 | 讀入網格、geometry（(7-20) 式） | 面積、集中質量的和；每個元素 sum b = 0、sum b x = 1 等 |
| 2 | step2_oper.f90 | mass、mtil、nmat（(7-21)、(7-27) 式） | M 1 = 集中質量；N(x, y) = 2 倍集中質量；N(1, 1) = 0 |
| 3 | step3_single.f90 | rhs1、二步驟法、bc（(7-25)、(7-26) 式） | 例 7-1 與解析解 (7-24)；封閉水池體積守恆；穩定條件 (7-31) |
| 4 | step4_layers.f90 | rhsL：多層、w、剪應力（(7-39)～(7-42) 式） | 例 7-2 的 w 與高度成正比；例 7-3 與解析解 (7-44)～(7-46) |
| 5 | ../mlfem.f90 | 對流、柯氏力、黏滯、namelist、輸出 | nonlinear = .false. 時與步驟 3、4 相同；Python 版 compare.py |

```
gfortran -O2 step1_geom.f90 -o step1     &&  ./step1 mesh_ex1_channel.txt
gfortran -O2 step2_oper.f90 -o step2     &&  ./step2 mesh_ex4_harbour.txt
gfortran -O2 step3_single.f90 -o step3   &&  ./step3
gfortran -O2 step4_layers.f90 -o step4   &&  ./step4
```

網格檔 mesh_ex*.txt 與上一層相同（由 mkmesh.py 產生）。

## 執行結果（應得到的數字）

```
$ step1 mesh_ex1_channel.txt
 nodes    15   elements    16
 sum of element areas  2.00000000E+04   sum of lumped masses  2.00000000E+04
 max |sum b|,|sum c| ; |sum b x - 1|,|sum c y - 1| ; |sum b y|,|sum c x| :  0.00E+00  0.00E+00  0.00E+00
 nodes with code 0..7:    3    1    6    2    1    0    2    0
$ step1 mesh_ex4_harbour.txt
 nodes    40   elements    54
 sum of element areas  4.03300000E+09   sum of lumped masses  4.03300000E+09
 max |sum b|,|sum c| ; |sum b x - 1|,|sum c y - 1| ; |sum b y|,|sum c x| :  0.00E+00  8.88E-16  0.00E+00
 nodes with code 0..7:   16    4   10    3    6    1    0    0
$ step2 mesh_ex1_channel.txt
 max |M 1 - lumped|          :  0.00E+00
 max |Mtilde 1 - lumped|     :  2.27E-13
 sum(M x), int x dA          :  2.0000000000E+06  2.0000000000E+06
 max |N(x,y) - 2 lumped|     :  0.00E+00
 max |N(1,1)|                :  0.00E+00
$ step2 mesh_ex4_harbour.txt
 max |M 1 - lumped|          :  0.00E+00
 max |Mtilde 1 - lumped|     :  0.00E+00
 sum(M x), int x dA          :  2.1979850000E+14  2.1979850000E+14
 max |N(x,y) - 2 lumped|     :  5.96E-08
 max |N(1,1)|                :  0.00E+00
$ step3
 ex 7-1: end eta amplitude 0.1934 m  (exact 0.1860)
         mouth U amplitude 0.2642 m/s (exact 0.2455)
 dt = 5.00 s: max |eta| = 3.234E-01 m  (t =  8000.0 s)
 dt = 5.60 s: max |eta| = 5.741E-01 m  (t =  8002.4 s)
 dt = 5.80 s: max |eta| = 1.030E+01 m  (t =  6298.8 s)
 dt = 6.50 s: max |eta| = 1.056E+01 m  (t =  1781.0 s)
 ex 7-2 basin: volume  6.80000000E+04   relative change after 1000 steps -8.88E-16
$ step4
 ex 7-2, t =  208.0 s, x = 927 m:  layer, u, w, w/w(1), (L-k+1/2)/(L-1/2)
   1   5.4908E-01  -2.4661E-03  1.00000  1.00000
   2   5.4908E-01  -2.0867E-03  0.84615  0.84615
   3   5.4908E-01  -1.7073E-03  0.69231  0.69231
   4   5.4908E-01  -1.3279E-03  0.53846  0.53846
   5   5.4908E-01  -9.4849E-04  0.38462  0.38462
   6   5.4908E-01  -5.6910E-04  0.23077  0.23077
   7   5.4908E-01  -1.8970E-04  0.07692  0.07692
 ex 7-3, t =  60000. s:  surface slope  1.100E-06   sum(h_k u_k) at x = 2500 m  1.697E-04
   u (cm/s), layers 1-10:   6.73   4.85   3.09   1.46  -0.03  -1.37  -2.53  -3.49  -4.19  -4.49
```
