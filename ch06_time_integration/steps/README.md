# 第六章 程式的逐步建立（6.3 節）

| 檔案 | 內容 |
|---|---|
| step1_matrices.f90 | 步驟 1：熱傳遞 [C]、[K] 與顯式法的時間間距上限 |
| （步驟 2、3） | ../heat1d.f90 |
| step4_modes.f90 | 步驟 4：波動問題的模態與數值頻率 (6-28)、Courant 數上限 (6-30) |
| （步驟 5） | ../wave1d.f90 |

## 應得到的輸出

### step1_matrices
```
 lump= 0  sum C =  1.000000  max |row sum K| =  0.00E+00
   lambda_max =  1116.012   theory =  1116.012   dt_max = 0.001792
 lump= 1  sum C =  1.000000  max |row sum K| =  0.00E+00
   lambda_max =   390.211   theory =   390.211   dt_max = 0.005125
```

### step4_modes
```
 consistent  max residual =  2.28E-14   T1/T1exact =  0.9990   Cr_max = 0.57735
 lumped      max residual =  2.27E-14   T1/T1exact =  1.0010   Cr_max = 1.00000
 average     max residual =  2.27E-14   T1/T1exact =  1.0000   Cr_max = 0.81650
```
