第七章　多層水深積分模式　程式
================================
Fortran 版
  mlfem.f90        主程式（編譯：gfortran -O2 mlfem.f90 -o mlfem）
  mkmesh.py        產生四個例題的網格檔 mesh_*.txt 與 namelist *.nml（已附）
  執行：mlfem ex1_channel.nml   → ex1_channel_gauges.txt、ex1_channel_final.txt
        例 7-1 ex1_channel、例 7-2 ex2_seiche、例 7-3 ex3_wind、例 7-4 ex4_harbour
Python 版（需要 numpy、scipy）
  mlfem.py         類別 Model（與 Fortran 版相同的計算）
  ex1_channel.py   例 7-1：python ex1_channel.py [e] [dt]
  ex2_seiche.py    例 7-2：python ex2_seiche.py [格數] [C70|none] [dt] [lin]
  ex3_wind.py      例 7-3：python ex3_wind.py [層數 ...]（含半解析解）
  ex4_harbour.py   例 7-4：python ex4_harbour.py [nx ny dt]
  compare.py       以相同的網格與參數執行 Python 版，與 Fortran 輸出比較（先執行四個 Fortran 例題）
網格檔格式：節點數；每節點 x y code（code = 1*(u=0) + 2*(v=0) + 4*(給定水位)）；元素數；每元素三個節點編號（逆時針，由 1 起算）。
逐步建立（7.6 節）
  steps\           step1_geom.f90～step4_layers.f90 與各步驟的檢查，見 steps\README.md；第五步即 mlfem.f90
