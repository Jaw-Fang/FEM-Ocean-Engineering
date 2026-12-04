# FEM-Ocean-Engineering

本儲存庫收錄《有限元素法——原理、程式建立、海洋工程應用》（李兆芳 著）各章的程式。
第 2～6 章為有限元素法的基本程式，第 7～9 章為海洋工程的應用程式；每章另有 `steps/`，
依書中「程式的建立」一節，把主程式拆成幾個可以單獨編譯、執行和檢查的步驟。

Companion programs for the book *The Finite Element Method: Principles, Program Development,
and Ocean Engineering Applications* (Jaw-Fang Lee, in Chinese). Chapters 2–6 cover the basic
finite element programs; chapters 7–9 are ocean engineering applications. Each chapter also
has a `steps/` folder that builds the main program step by step, following the book's
"Program development" section, with the expected output of each step.

## 資料夾 Folders

| 資料夾 Folder | 章 Chapter | 主要程式 Main programs | 語言 Language |
|:--|:--|:--|:--|
| `ch02_1d` | 2 一維問題 One-dimensional problems | `fem1d.f90` | Fortran 90 |
| `ch03_2d_triangle` | 3 二維問題（三角元素）2D problems, linear triangles | `fem2d.f90`, `rectmesh.f90` | Fortran 90 |
| `ch04_2d_isoparametric` | 4 二維元素（等參元素 Q4/Q8）Isoparametric elements | `fem2dq.f90`, `quadmesh.f90` | Fortran 90 |
| `ch05_beam` | 5 含四次微分項問題（樑）Fourth-order problems (beams) | `beam.f90` | Fortran 90 |
| `ch06_time_integration` | 6 時間領域積分 Time integration (heat, long waves) | `heat1d.f90`, `wave1d.f90` | Fortran 90 |
| `ch07_multilayer` | 7 多層水深積分模式 Multilayer depth-integrated model | `mlfem.f90`（另有 Python 版 `mlfem.py`） | Fortran 90, Python |
| `ch08_nonhydrostatic` | 8 非靜水壓多層模式 Non-hydrostatic multilayer model | `nhflume.f90` | Fortran 90, Python |
| `ch09_harbor_resonance` | 9 港池振盪 Harbor resonance (mild-slope FEM, BEM) | `harbor_fem.f90`, `harbor_bem.f90` | Fortran 90, Python |

各資料夾的 `README.md`（第 7 章為 `README.txt`）說明執行方式與應得到的輸出。
`figs/` 內為繪製書中圖形的 Python 程式。
Each folder's README gives the command lines and the expected output; `figs/` holds the
Python scripts that draw the book's figures.

## 需求 Requirements

- Fortran 編譯器，例如 gfortran（Windows 可用 MSYS2）。程式不需要其他函式庫。
  A Fortran compiler such as gfortran (MSYS2 on Windows). No external libraries are needed.
- Python 3 與 numpy、scipy、matplotlib（網格產生與繪圖）；第 9 章的 `mesh9.py` 另需 `triangle` 套件。
  Python 3 with numpy, scipy and matplotlib for mesh generation and plotting; `mesh9.py` in
  chapter 9 also needs the `triangle` package.

## 快速檢查 Quick check

```
cd ch02_1d
gfortran -O2 fem1d.f90 -o fem1d
./fem1d 4
```

最後幾行應為（練習問題 2-1） / The last lines should read (Exercise 2-1):

```
 n =   4   max nodal error = 2.689E-04
 u'(0), u'(1)  element slope :   0.14085  -0.20207
 u'(0), u'(1)  (2-105)(2-106):   0.14980  -0.31455
 u'(0), u'(1)  exact         :   0.14908  -0.31304
```

## 引用 How to cite

李兆芳，《有限元素法——原理、程式建立、海洋工程應用》。
Lee, J.-F. *The Finite Element Method: Principles, Program Development, and Ocean Engineering
Applications* (in Chinese). Programs: https://github.com/Jaw-Fang/FEM-Ocean-Engineering

## 授權 License

MIT License，見 [LICENSE](LICENSE)。 See [LICENSE](LICENSE).
