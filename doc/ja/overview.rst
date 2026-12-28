概要
====

本資料はISSP Math
Libraryの内の、Krylov部分空間法に基づくシフト線形方程式群ソルバーライブラリ
:math:`K\omega`\ に関するマニュアルである. 本ライブラリは,
(射影付き)シフト線形問題

.. math::

   \begin{align}
     G_{i j}(z) = \langle i | (z {\hat I} -{\hat H})^{-1}| j \rangle \equiv 
     {\boldsymbol \varphi}_i^{*} \cdot (z{\hat I}-{\hat H})^{-1} {\boldsymbol \varphi}_j
     \end{align}

を, Krylov部分空間法を用いて解くためのルーチンを提供する.
言語はfortranを用いる.
シフト型ソルバーとカーネル多項式法(ライブラリ ``libkomega``)はBLASのみを使用する.
以下に挙げる他の3つの手法のライブラリは, これに加えてLAPACKを使用する(:ref:`install`).

バージョン3.0.0からは, 呼び出し側が与える同じ行列ベクトル積の上に作られた,
次の4つの手法も含む(ライブラリが行列そのものを受け取ることはない).

.. csv-table::
   :header: "計算するもの", "手法", "ライブラリ", "必要なもの", "MPI", "リファレンス", "チュートリアル"
   :widths: 30, 22, 14, 8, 12, 7, 7

   "多数の :math:`z` での上記のGreen関数を同時に", "シフト型 CG, COCG, BiCG", "``libkomega``", "BLAS", "対応", ":ref:`usage`", ":ref:`tutorial`"
   "複素平面上の円の内側の固有値とその重み", "櫻井・杉浦法(シフト型ソルバーの解の後処理)", "``libkomega_ss``", "LAPACK", "不要", ":ref:`ss`", ":ref:`tutorialss`"
   "スペクトル全体の状態密度とGreen関数(積の回数はあらかじめ決まる)", "カーネル多項式法", "``libkomega``", "BLAS", "対応", ":ref:`kpm`", ":ref:`tutorialkpm`"
   ":math:`\exp(c{\hat H}){\boldsymbol v}` (実時間・虚時間発展), 誤差の見積もり付き", "Krylov部分空間法", "``libkomega_expm``", "LAPACK", "対応", ":ref:`expm`", ":ref:`tutorialexpm`"
   "複数の右辺のGreen関数を1つのKrylov過程で", "シフト型ブロックBiCG", "``libkomega_block``", "LAPACK", "対応", ":ref:`block`", ":ref:`tutorialblock`"

MPIではベクトルの分散は呼び出し側が行い, ライブラリは内積をプロセス間で集約する.
``libkomega_ss`` が扱うのは射影された解(1つのプロセスが持つ小さな配列)だけなので,
MPIを必要とせず, MPIプログラムからそのまま呼び出せる.
各ライブラリのリンク方法は :ref:`install` に記載している.
