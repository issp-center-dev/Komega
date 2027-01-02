.. _overview:

概要
====

本資料はISSP Math
Libraryの内の, クリロフ部分空間法に基づくシフト線形方程式群ソルバーライブラリ
:math:`K\omega`\ に関するマニュアルである. 本ライブラリは,
(射影付き)シフト線形問題

.. _shiftedeq:

.. math::

   \begin{align}
     G_{i j}(z) = \langle i | (z {\hat I} -{\hat H})^{-1}| j \rangle \equiv
     {\boldsymbol \varphi}_i^{*} \cdot (z{\hat I}-{\hat H})^{-1} {\boldsymbol \varphi}_j
     \end{align}

を, クリロフ部分空間法を用いて解くためのルーチンを提供する.
言語はfortranを用いる.
シフト型ソルバーとカーネル多項式法(ライブラリ ``libkomega``)はBLASのみを使用する.
以下に挙げる他の3つの手法のライブラリは, これに加えてLAPACKを使用する(:ref:`install`).

バージョン3.0.0からは, 呼び出し側が与える同じ行列ベクトル積の上に作られた,
次の4つの手法も含む(ライブラリが行列そのものを受け取ることはない).

.. list-table::
   :header-rows: 1
   :widths: 40 38 22
   :class: methods-table

   * - 計算するもの
     - 手法と説明のある場所
     - ライブラリ
   * - 多数の :math:`z` での上記のGreen関数を同時に
     - Shifted CG, COCG, BiCG法

       | リファレンス: :ref:`usage`
       | チュートリアル: :ref:`tutorialgreen`, :ref:`tutorialfortran`, :ref:`tutorialmpi`, :ref:`tutorialgpu`
     - ``libkomega``

       | 必要なもの: BLAS
       | MPI: 対応
   * - 複素平面上の円の内側の固有値とその重み
     - 櫻井・杉浦法(シフト型ソルバーの解の後処理)

       | リファレンス: :ref:`ss`
       | チュートリアル: :ref:`tutorialss`, :ref:`tutorialssrank`
     - ``libkomega_ss``

       | 必要なもの: LAPACK
       | MPI: 不要
   * - スペクトル全体の状態密度とGreen関数(積の回数はあらかじめ決まる)
     - カーネル多項式法

       | リファレンス: :ref:`kpm`
       | チュートリアル: :ref:`tutorialkpm`
     - ``libkomega``

       | 必要なもの: BLAS
       | MPI: 対応
   * - :math:`\exp(c{\hat H}){\boldsymbol v}` (実時間・虚時間発展), 誤差の見積もり付き
     - クリロフ部分空間法

       | リファレンス: :ref:`expm`
       | チュートリアル: :ref:`tutorialexpm`
     - ``libkomega_expm``

       | 必要なもの: LAPACK
       | MPI: 対応
   * - 複数の右辺のGreen関数を1つのクリロフ過程で
     - Shifted block BiCG法

       | リファレンス: :ref:`block`
       | チュートリアル: :ref:`tutorialblock`
     - ``libkomega_block``

       | 必要なもの: LAPACK
       | MPI: 対応

MPIではベクトルの分散は呼び出し側が行い, ライブラリは内積をプロセス間で集約する.
``libkomega_ss`` が扱うのは射影された解(1つのプロセスが持つ小さな配列)だけなので,
MPIを必要とせず, MPIプログラムからそのまま呼び出せる.
各ライブラリのリンク方法は :ref:`install` に記載している.
