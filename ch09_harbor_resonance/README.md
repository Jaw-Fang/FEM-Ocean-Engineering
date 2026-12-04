# 第九章　港池振盪：程式

| 檔案 | 內容 |
|---|---|
| harbor_bem.f90 | 等水深港池，邊界元素法（9.2 節） |
| harbor_fem.f90 | 任意水深港池，緩坡方程式有限元素法＋半圓外 Hankel 級數（9.3～9.6 節）；9.9 節的步驟 5 |
| mesh9.py | 網格產生（Python＋triangle 套件），半圓節點在前並逐層編號，寫出網格檔 |
| ex9_1_bem.nml、ex9_1_fem.nml | 例 9-1 矩形港池 |
| ex9_2_slope.nml、ex9_2_flat.nml、ex9_2_bem.nml | 例 9-2 斜坡港池與等水深對照 |
| steps\ | 9.9 節程式的逐步建立：step1_mesh.f90～step4_hybrid.f90 與各步驟的檢查（見 steps\README.md） |
| renumber_compare.py、fig9A_1.py | 附錄 9A：節點重新編號的比較（表 9A-1、圖 9A-1） |

## 編譯與執行

```
gfortran -O2 harbor_bem.f90 -o harbor_bem
gfortran -O2 harbor_fem.f90 -o harbor_fem
pip install triangle numpy        # mesh9.py 需要
python mesh9.py                   # 產生 ex9_1.msh、ex9_2.msh、ex9_2_flat.msh
./harbor_bem ex9_1_bem.nml        # -> ex9_1_bem_R.txt
./harbor_fem ex9_1_fem.nml        # -> ex9_1_fem_R.txt
./harbor_fem ex9_2_slope.nml      # -> ex9_2_slope_R.txt（週期 T 與 D 點的 R）
```

Windows 可用 MSYS2 的 gfortran；不需要其他函式庫。

## 網格檔格式（mesh9.py 輸出）

```
N            （節點數）
x y h        （N 行；半圓上的節點在前）
E            （元素數）
n1 n2 n3     （E 行，逆時針）
NA           （半圓線段數）
a c          （NA 行）
NW           （岸壁、海岸線段數）
a c alpha    （NW 行，alpha 為消能係數）
```

## 輸出

`*_R.txt`：第一行為說明；之後每行為 $kl$（或週期 $T$）與各輸出點的放大因子 $R=|f|/2$。
`*_field.txt`（`ifield` > 0）：各節點的 $x$、$y$、$|f|$、$\arg f$。

> 例 9-3（花蓮港）的數化邊界與計算結果檔未收錄於本儲存庫。
> The digitized boundary and result files for Example 9-3 (Hualien Harbor) are not included in this repository.
