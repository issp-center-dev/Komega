.. _tutorialss:

円の内側の固有値 (C, 櫻井・杉浦法)
-----------------------------------

``example/c/eigen_ss.c`` (``install_dir/share/komega/example/c/`` にインストールされる)は,
``libkomega_ss`` のルーチン (リファレンス: :ref:`ss`, アルゴリズム: :ref:`ssalgorithm`)を使う例である.
100サイトのエルミートな強束縛鎖について,
円 :math:`|z - 0.5| < 0.2` の内側にある固有値 :math:`E_k` と,
その固有ベクトルのサイト :math:`i_0` での重み, すなわち

.. math::

   G(z) = \langle i_0 | (z - {\hat H})^{-1} | i_0 \rangle
   = \sum_k \frac{|\langle i_0 | \phi_k \rangle|^2}{z - E_k}

の極と留数を求める.
新しいソルバーは使わない.
:ref:`tutorialgreen` とまったく同じようにShifted BiCG法で円周上の点での :math:`G` を計算し
(すべての点を1回の計算で求める), その数値を ``komega_ss_eig`` で後処理する.
固有ベクトルそのものは得られない.

ビルドと実行
~~~~~~~~~~~~

``install_dir`` はインストール先の絶対パスを表す.

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/c work
   $ cd work
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas LAPACK_LIBS= run_ss

``libkomega_ss`` はBLASに加えてLAPACKを必要とする. リンクの指定は
``-lkomega_ss -lkomega $(LAPACK_LIBS) $(BLAS_LIBS)`` である.
この ``Makefile`` のデフォルトは ``LAPACK_LIBS=-llapack`` であり,
上の例で空にしているのはOpenBLASがLAPACKを含んでいるためである.
BLASとLAPACKが別のライブラリの場合は ``BLAS_LIBS=-lblas LAPACK_LIBS=-llapack`` のように両方を指定する.
ライブラリのビルドディレクトリで ``make check`` を行うと, この例もビルドして実行される.

出力は次のようになる.

.. code-block:: none

   1. G at 96 points on the circle: converged (100 iterations, 200 products H v)
   2. komega_ss_eig: status 0, 6 eigenvalues inside, rank 11 of 24

   #        E            E (exact)       weight       weight (exact)
     0.3404871114   0.3404871114   6.147640e-03   6.147640e-03
     0.4016141457   0.4016141457   1.979719e-02   1.979719e-02
     0.4623526442   0.4623526442   6.724497e-03   6.724497e-03
     0.5226438464   0.5226438464   2.229138e-03   2.229138e-03
     0.5824294245   0.5824294245   1.844972e-02   1.844972e-02
     0.6416515396   0.6416515396   1.158657e-02   1.158657e-02
   max |E - E_exact| = 4.05e-12, max |weight - weight_exact| = 1.57e-13
   OK

exactの値は鎖模型の解析解 :math:`E_k = -2 t \cos[k \pi / (N + 1)]` である.
末尾の桁はコンパイラやライブラリによって変わる.

ステップ1: 模型と2つのパラメーター
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/eigen_ss.c
   :language: c
   :start-after: [model]
   :end-before: [model-end]

行列はエルミートなので, 1つの関数で
:math:`{\hat H} {\boldsymbol v}` と :math:`{\hat H}^\dagger {\boldsymbol v}` の両方を与える.

.. literalinclude:: ../../../example/c/eigen_ss.c
   :language: c
   :start-after: [circle]
   :end-before: [circle-end]

``NQ`` は円周上の点の数(ソルバーのシフト点の数),
``NMOM`` はこの方法が収容できる極の数である(``nl = 1`` の場合).
これらの選び方はステップ4で述べる.

ステップ2: 円周上の点と, そこでのグリーン関数
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/eigen_ss.c
   :language: c
   :start-after: [points]
   :end-before: [points-end]

``komega_ss_points`` が点 ``z`` を返すので, これをソルバーのシフト点として与える.

.. literalinclude:: ../../../example/c/eigen_ss.c
   :language: c
   :start-after: [solve]
   :end-before: [solve-end]

``komega_ss_eig`` に必要なのは, 射影された解 ``g[j]`` :math:`= G(z_j)` だけである.
すべてのシフト点が1つのクリロフ部分空間を共有するので, 点がいくつあっても,
1反復に必要な行列ベクトル積 :math:`{\hat H} {\boldsymbol v}`,
:math:`{\hat H}^\dagger {\boldsymbol v}` はそれぞれ1回である.
点を増やして増えるのは, シフト点ごとのスカラーと射影ベクトルの計算だけである.
反復回数は最も収束の遅いシフト点で決まるので, 点のとり方で多少変わりうる.
結果の精度は ``g`` の精度を超えないので, 収束判定の閾値は小さくとっている.

ステップ3: 固有値と重み
~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/eigen_ss.c
   :language: c
   :start-after: [eig]
   :end-before: [eig-end]

``eig[0], ..., eig[neig-1]`` が円の内側の固有値(実部の昇順)であり,
``weight[i]`` は ``eig[i]`` での :math:`G` の留数である.
``status[0]`` (成功なら ``0``)を必ず確認し,
次のステップで述べるように, ハンケル行列の数値ランク ``status[1]`` も見ること.

ステップ4: ``NQ`` と ``NMOM`` の選び方
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

円の外側の固有値は単に無視されるわけではない.
中心からの距離が半径を単位として :math:`|\xi|` である固有値は
:math:`1 / (1 + \xi^{\tt NQ})` の因子で寄与し,
無視できない大きさのものは1つにつき ``NMOM`` 個の枠の1つを使う.
この鎖模型では固有値の間隔が0.06程度なので, 円のすぐ外側に多くの固有値がある.
それらを収容する枠が足りないと, エラーコードなしに誤った結果が返る.
このことは例を別の値でビルドすると確かめられる
(``make`` は ``CFLAGS`` の変更を検知しないので, ``clean`` が必要である).

.. code-block:: bash

   $ make clean
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas LAPACK_LIBS= CFLAGS="-O2 -DNQ=32 -DNMOM=12" run_ss

このプログラムは厳密値と比較しているので, 表のうち誤差が ``1e-8`` を下回らない行では
``FAILED`` と表示して終了する(``make`` もエラーになる).

.. csv-table::
   :header: "NQ", "NMOM", "ランク", "E の最大誤差"
   :widths: 10, 10, 15, 25

   32, 12, 12 / 12, 3.9e-03
   32, 16, 16 / 16, 1.3e-04
   48, 16, 14 / 16, 9.7e-09
   64, 16, 12 / 16, 7.1e-11
   96, 24, 11 / 24, 4.1e-12

-  ランク ``status[1]`` がその最大値 ``nl*nmom`` に等しい場合(最初の2行)は,
   結果を信用してはならない. ``NMOM`` を増やし, それに合わせて ``NQ`` も増やす(``2*NMOM <= NQ``).
-  ``NQ`` を大きくすると外側の固有値の寄与が速く小さくなり, 必要な枠が減る
   (表でランクが下がっている). 追加のコストもほとんどない(ステップ2).
-  結果を確かめる簡単な方法は, 最後のステップを別の ``NMOM``, ``NQ`` で繰り返して
   固有値を比べることである.
-  円周が固有値のすぐ近くを通らないようにする.
-  円の内側の固有値の数は少なく保つ.
   この例の円には6個の固有値が入っている(誤差4e-12).
   :ref:`ss` の注意に示した実験では,
   右辺ベクトル1本あたりの固有値が1つ増えるごとに精度がおよそ1桁低下した.
   その際ステータスは0, ランクは ``nl*nmom`` より小さく,
   ``NMOM`` や ``NQ`` を変えても精度は回復しなかった.
   つまり, 上で述べた異なる ``NMOM``, ``NQ`` の結果の比較では, この精度低下が分からないことがある.
   小さな円をいくつか使うか, 独立な右辺ベクトルを複数にし(:ref:`tutorialblock`),
   中心と半径を変えた別の円から得た固有値と比べること
   (これは目安であり, 上界ではない).

縮退した固有値
~~~~~~~~~~~~~~

右辺ベクトルが1つの場合(``nl = 1``), 縮退した固有値は1回だけ現れ,
その重みは縮退した固有ベクトルの重みの和になる.
``nl`` 重までの縮退を分離するには, ``nl`` 個の右辺ベクトルと ``nl`` 個の射影ベクトルを使う(ブロック版).
右辺ベクトル :math:`{\boldsymbol v}_b` ごとに1回ずつ解き, 射影された解を
``g[a + nl*(b + nl*j)]``
:math:`= {\boldsymbol u}_a^\dagger (z_j - {\hat H})^{-1} {\boldsymbol v}_b` として格納する.
詳細は :ref:`ss` を参照.
Shifted block BiCG法を使えば, すべての右辺ベクトルについて1回の実行で済む.
:ref:`tutorialblock` を参照.
このとき縮退した固有値は複数回返され, それらの複製の重みは和をとる必要がある.
``komega_ss_diagnose`` がこの和をとり, 和のランクを返す(:ref:`tutorialssrank`).

