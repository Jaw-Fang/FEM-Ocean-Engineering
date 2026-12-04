# 第八章　非靜水壓多層模式：程式

| 檔案 | 內容 |
|:--|:--|
| nhflume.f90 | 一維多層非靜水壓數值水槽（Fortran 90，不需外部函式庫） |
| ex8_1.nml | 例 8-1：活塞式，kh = 1，三層，線性 |
| ex8_3.nml | 例 8-3：活塞式，kh = 1，四層，非線性，X0 = 0.051 m |
| disp.py | (8-17)、(8-19) 式：多層模式的相速度與群速度比 |
| wmtheory.py | (8-26)～(8-29) 式：模態與造波傳遞函數（無因次，g = h = 1） |
| harm.py | 最小二乘調和分析；二階諧波的束縛波／自由波分解 |
| steps\ | 8.7 節的逐步建立：step1_hydro、step2_blocktri、step3_nhlin（見 steps\README.md） |

## 編譯與執行

```
gfortran -O2 nhflume.f90 -o nhflume
./nhflume ex8_3.nml
python3 harm.py ex8_3_gauges.txt 2.298707 4 4 24 0.9972 3.0537
python3 disp.py 3 1 2 3.1416
```

最後一行的 k1、k2 為多層模式在 ω 與 2ω 的波數（四層），可由 wmtheory.py 的 modes() 求得。

## nhflume 的輸入（namelist &run）

| 變數 | 意義 | 預設 |
|:--|:--|:--:|
| nlayer, sigma | 層數；各層厚度比（全為 0 時等分） | 3 |
| depth, grav | 水深、重力加速度 | 1, 9.81 |
| xlen, ppw_dx | 水槽長度、元素長度 | 50, 0.1 |
| timestep, tend | 時間間距、計算時間 | 0.02, 60 |
| period, x0, kindwm | 週期、造波板（靜水面處）振幅、1 活塞／2 推移 | 2, 0.01, 1 |
| tramp | 起始漸增週期數 | 3 |
| spl | 海綿消波區長度 | 20 |
| nl, tay | 非線性項、二階造波板條件 (8-30) | .true., .true. |
| flapstretch | 推移式乘 (8-31) 式的 (h+η)/h | .true. |
| nfilt | Shapiro 濾波間隔步數（0 不濾波） | 10 |
| ngauge, xg | 水位計數目與位置（取最近元素中心） | 0 |
| nsave, out | 輸出間隔步數、輸出檔名 | 1, 'nhf' |
| tux | 造波板 ∂u/∂x：0 內部外插、1 第一個元素的連續方程式（X > Δx 時不穩定） | 0 |

建議：元素長度約為波長的 1/60（自由二階波重要時 1/120），時間間距 0.5Δx/√(gh)，海綿區約 4 個波長。

## 輸出

`<out>_gauges.txt`：第 1 行為 L、元素數、Δx、Δt；第 2 行為水位計的實際位置；之後每行為 t、造波板位移、各水位計的水位。

## 驗證

- 逐步建立與檢查見 8.7 節及 steps\README.md。

- 線性：波數與 (8-32) 式差 0.05% 以內，波振幅與多層造波理論差 0.04% 以內（例 8-1）。
- 與另一 Python 實作逐步比較，差 5×10⁻⁹。
- 與 BEM（WM2ND_TD、NLWM）的比較：例 8-2、8-3。
