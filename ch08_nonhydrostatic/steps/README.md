# 第八章 程式的逐步建立（8.7 節）

條件均為例 8-1：水深 1 m、活塞式、T = 2.2987 s（kh = 1）、X0 = 1 mm、
dx = 0.1051 m、dt = 0.01677 s、30 個週期、最後 10 個週期對 4～24 m 調和分析。

| 檔案 | 內容 | 編譯與執行 |
|---|---|---|
| step1_hydro.f90 | 步驟 1：靜水壓線性水槽（前進–後退、造波板、海綿區） | `gfortran -O2 step1_hydro.f90 -o step1 && ./step1` |
| step2_blocktri.f90 | 步驟 2：區塊三對角解法（含樞軸 LU）測試，L = 1～4 | `gfortran -O2 step2_blocktri.f90 -o step2 && ./step2` |
| step3_nhlin.f90 | 步驟 3：線性非靜水壓；參數 [層數] [1=非靜水壓/0=靜水壓] | `gfortran -O2 step3_nhlin.f90 -o step3 && ./step3 3 1` |
| （步驟 4） | 完整程式 ../nhflume.f90，nl = .false. 時應與步驟 3 相同 | 見 ../README.md |

## 執行結果

```
 t < 6 s: max |sum(eta) dx - h sum(u_pad dt)| / (h X0):  1.30E-15
          max |sum(eta) dx - h X(t)|        / (h X0):  2.15E-02
 k h: computed  0.8729   (8-32)  0.8729
 a / X0 (mean over 4-24 m)  0.8727   shallow-water piston k h =  0.8729
===
 L = 1  block  2  blocks 200   max |x - x_exact| =  1.78E-14
 L = 2  block  4  blocks 200   max |x - x_exact| =  1.45E-13
 L = 3  block  6  blocks 200   max |x - x_exact| =  8.98E-14
 L = 4  block  8  blocks 200   max |x - x_exact| =  2.51E-12
===
 L = 1  non-hydrostatic T  elements  487  dx = 1.051E-01  dt = 1.677E-02
 k h: computed  0.9702   (8-32)  0.9702   exact  1.0000
 a / X0 (mean over 4-24 m)  0.9699   max deviation 4.31E-04
 L = 2  non-hydrostatic T  elements  487  dx = 1.051E-01  dt = 1.677E-02
 k h: computed  0.9929   (8-32)  0.9929   exact  1.0000
 a / X0 (mean over 4-24 m)  0.9792   max deviation 2.17E-04
 L = 3  non-hydrostatic T  elements  487  dx = 1.051E-01  dt = 1.677E-02
 k h: computed  0.9970   (8-32)  0.9970   exact  1.0000
 a / X0 (mean over 4-24 m)  0.9805   max deviation 1.93E-04
 L = 3  non-hydrostatic F  elements  487  dx = 1.051E-01  dt = 1.677E-02
 k h: computed  0.8729   (8-32)  0.8729   exact  1.0000
 a / X0 (mean over 4-24 m)  0.8727   max deviation 3.50E-04
```
