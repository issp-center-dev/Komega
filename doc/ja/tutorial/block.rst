.. _tutorialblock:

ブロックソルバーによる縮退した固有値 (C)
----------------------------------------

``example/c/eigen_block.c`` (``install_dir/share/komega/example/c/`` にインストールされる)は,
120サイトのリングの2つのサイト :math:`i_0`, :math:`i_1` についての :math:`2 \times 2` 行列

.. math::

   G_{ab}(z) = \langle i_a | (z - {\hat H})^{-1} | i_b \rangle

を, 円周上の求積点で, Shifted block BiCG法
(``libkomega_block``; リファレンス: :ref:`block`, アルゴリズム: :ref:`blockalgorithm`)の1回の実行で計算し,
``nl = 2`` として ``komega_ss_eig`` に渡す例である.
リングの固有値 :math:`E_k = -2 \cos(2 \pi k / N)` は2重に縮退している
(:math:`k` と :math:`N - k`).
右辺ベクトルが1つの場合にはそれぞれの対は1回しか現れない( :ref:`tutorialss` 参照)が,
2つの右辺ベクトルを使うと両方が得られる.

ビルドと実行
~~~~~~~~~~~~

``install_dir`` はインストール先の絶対パスを表す.

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/c work
   $ cd work
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas LAPACK_LIBS= run_block

リンクの指定は ``-lkomega_block -lkomega_ss -lkomega $(LAPACK_LIBS) $(BLAS_LIBS)`` である
(``libkomega_block`` は ``libkomega_ss`` と同様にLAPACKを必要とする).
この ``Makefile`` のデフォルトは ``LAPACK_LIBS=-llapack`` であり,
上の例で空にしているのはOpenBLASがLAPACKを含んでいるためである.
BLASとLAPACKが別のライブラリの場合は ``BLAS_LIBS=-lblas LAPACK_LIBS=-llapack`` のように両方を指定する.
ライブラリのビルドディレクトリでの ``make check`` でも, この例がビルド・実行される.

出力は次のようになる.

.. code-block:: none

   1. G (2 x 2) at 128 points on the circle: status 0, 60 iterations, max relative residual 1.5e-15
   2. komega_ss_eig: status 0, 8 eigenvalues inside, rank 12 of 32

   #     E (copy 1)     E (copy 2)     E (exact)   sum of weights(0,1)   exact
     0.3128689301   0.3128689301   0.3128689301   1.485011e-02   1.485011e-02
     0.4158233816   0.4158233816   0.4158233816   1.657536e-02   1.657536e-02
     0.5176380902   0.5176380902   0.5176380902   1.609876e-02   1.609876e-02
     0.6180339887   0.6180339887   0.6180339887   1.348362e-02   1.348362e-02
   max |E - E_exact| = 1.58e-13, max |sum of weights - exact| = 5.69e-16
   OK

円 :math:`|z - 0.4667| < 0.2` の内側の固有値がそれぞれ2回ずつ現れる.
縮退した固有値の固有ベクトルは一意ではないので, 2つの重みも一意ではない.
その和は対への射影演算子
:math:`(2 / N) \cos[2 \pi k (i_a - i_b) / N]` であり, 最後の2列でこれを比較している.
``komega_ss_diagnose`` はこの和をとり, そのランクを返す(:ref:`tutorialssrank`).
最後の数桁はコンパイラやライブラリに依存する.

ステップ1: 行列とブロックの積
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/eigen_block.c
   :language: c
   :start-after: [model]
   :end-before: [model-end]

ソルバーが必要とするのは, ``NRHS`` 本のベクトルを順に並べたブロックと :math:`{\hat H}` の積である.

ステップ2: 初期化
~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/eigen_block.c
   :language: c
   :start-after: [points]
   :end-before: [points-end]

.. literalinclude:: ../../../example/c/eigen_block.c
   :language: c
   :start-after: [init]
   :end-before: [init-end]

右辺ベクトルを ``v2`` に, 影のブロックを ``v4`` に入れて渡す.
``komega_bbicg_init`` はこれらを正規直交基底で置き換える.
他のソルバーの ``*_init`` と異なり, 失敗は ``status`` で報告される.
右辺ベクトルが線形従属であれば ``status[1]`` は ``6`` になる.
収束判定のしきい値は :math:`B` のノルムに対する相対値である.

ステップ3: ループ
~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/eigen_block.c
   :language: c
   :start-after: [loop]
   :end-before: [loop-end]

ループは, ベクトルをブロックに置き換えたShifted BiCG法のものである.
2つの積と, 現在のブロック ``v2`` の射影ベクトル(ここでは同じ2つのサイト)への射影 ``r_l`` を計算し,
``komega_bbicg_update`` を呼ぶ.
``status[0]`` が負になったら反復を終了する.

.. literalinclude:: ../../../example/c/eigen_block.c
   :language: c
   :start-after: [finish]
   :end-before: [finish-end]

``status[1]`` を必ず調べること. ``0`` が収束を表す.
``6`` は収束前にブロックが線形従属になったことを表し,
``komega_bbicg_init`` では扱えない(デフレーションを行わないため. :ref:`block` の注意を参照.
扱える ``komega_bbicg_init_defl`` については :ref:`tutorialblockdefl` を参照).
``komega_bbicg_getresidual`` は各シフトでの相対残差ノルムを返す.
この値が意味を持つのは ``0`` と ``1`` (``itermax`` に到達)の後だけなので,
``2`` 以上のコードの後ではプログラムはこれを呼ばず, 残差も出力しない.

ステップ4: 固有値
~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/eigen_block.c
   :language: c
   :start-after: [eig]
   :end-before: [eig-end]

``nl = nrhs`` のとき, 射影された解の配列は ``komega_ss_eig`` の引数 ``g`` と同じ並びになる.
``NQ`` と ``NMOM`` の選び方は :ref:`tutorialss` の通りである. Hankel行列の大きさは ``nl*nmom`` である.

この小さな行列はテスト用の問題であり, 実軸に近い点は全空間
(120次元, 2本のベクトルで60反復)を使い切って初めて収束する.
大きな行列では, それよりずっと前に反復が収束する場合にのみこの方法は役に立つ.
そうなるかどうかは, 行列と, 点と固有値との距離に依存する.


.. _tutorialblockdefl:

ブロックソルバーによる線形従属な右辺ベクトル (C, Python)
--------------------------------------------------------

``example/c/spin_block.c`` は, 周期境界条件の8サイトのスピン1/2ハイゼンベルク鎖
:math:`{\hat H} = \sum_i {\hat {\boldsymbol S}}_i \cdot {\hat {\boldsymbol S}}_{i+1}` (256状態)
の動的スピン相関

.. math::

   G_{ij}(\omega) = \langle 0 | {\hat S}^z_i (E_0 + \omega + i \eta - {\hat H})^{-1} {\hat S}^z_j | 0 \rangle

を, 8本の右辺ベクトル :math:`{\hat S}^z_j |0\rangle` に対する1回のブロック計算で,
すべてのサイトの組について求める例である.
基底状態は全 :math:`S^z = 0` なので, この8本のベクトルの和はゼロになる. つまりブロックのランクは7である.
``komega_bbicg_init`` はこのようなブロックをステータス ``6`` で拒否する.
``komega_bbicg_init_defl`` (リファレンス: :ref:`blockdeflapi`, アルゴリズム: :ref:`blockdeflation`)は
従属な列を取り除き, 元の8本の右辺ベクトルに対する :math:`G` を返す.
反復の途中でブロックが再びランクを失っても計算を続ける.
この例では並進対称性のためにそれが起こる.

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/c work
   $ cd work
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas LAPACK_LIBS= run_spin_block

リンク行は ``-lkomega_block -lkomega $(LAPACK_LIBS) $(BLAS_LIBS)`` である.
ライブラリのビルドディレクトリでの ``make check`` でも, この例はビルドされ実行される.
出力は次のようになる.

.. code-block:: none

   ground-state energy -3.6510934089 (residual 2.3e-15)
   komega_bbicg_init:      status 6 (6: the columns are linearly dependent)
   komega_bbicg_init_defl:
     iteration   1: width 7
     iteration   4: width 4
     status 0, 4 iterations, 25 products with H
     rank of the right-hand sides 7 of 8, 7 columns left out later, 0 restarts
   8 separate solves:      124 iterations, 124 products with H
   max |G - G(separate)| = 8.4e-13 (largest |G| 1.00), max |sum_j G_ij| = 9.0e-16
   #  w      -Im G(pi, w) / pi
      0.00      0.087891
      0.40      0.989325
      0.80      0.285923
      ...

これらの右辺ベクトルのブロッククリロフ部分空間は26次元しかない
(基底状態から演算子 :math:`{\hat S}^z_j` で到達できる状態である).
ブロックソルバーはその各次元を1回ずつ使う
(最後のブロックの5方向のうち1つは, しきい値に対して意味がないほど小さくなった時点で取り除かれる).
:math:`{\hat H}` との積は 7 + 7 + 7 + 4 回(:math:`{\hat H}^\dagger` との積も同数)である.
最後の反復の後では部分空間が尽きており, すべての列が取り除かれて幅は0になる.
8本を別々に解くと, それぞれが同じ部分空間の一部を作り直すので, 積は124回になる.
この比は, 小さく対称性の高いこの問題のものである. そのような構造のない大きな行列では,
ブロック計算による削減は小さいこともある( :ref:`block` 参照).
部分空間が尽きる最後の数回の反復でどの列が取り除かれるかは, 丸め誤差の水準で決まる.
そこでの幅, 取り除かれた列の数, 始め直しの回数はコンパイラやライブラリによって変わるが, 結果は変わらない.

右辺ベクトルとシフト:

.. literalinclude:: ../../../example/c/spin_block.c
   :language: c
   :start-after: [rhs]
   :end-before: [rhs-end]

初期化には引数 ``deftol`` が1つ増える. ``0`` とすると, 丸め誤差の水準で従属な列だけが取り除かれる.
大きな値にすると従属に近い列も取り除かれ, そこから捨てられた部分は報告される残差ノルムに加えられる
(収束のしきい値以下にすること).

.. literalinclude:: ../../../example/c/spin_block.c
   :language: c
   :start-after: [init]
   :end-before: [init-end]

ループでは, ブロックの最初の ``width`` 列だけに :math:`{\hat H}` を掛け, 射影する.
``komega_bbicg_getdefl`` は各更新の前の幅を返す.
配列は8列のままであり, ``x`` は元の8本の右辺ベクトルに対する結果である.

.. literalinclude:: ../../../example/c/spin_block.c
   :language: c
   :start-after: [loop]
   :end-before: [loop-end]

幅を追わないプログラムでは, ``komega_bbicg_init`` のループと同じようにすべての列に行列を掛けてもよい.
幅より後ろの列はゼロであり, 結果は同じになる.

ループの後, 何が起きたかは ``info`` でわかる.

.. literalinclude:: ../../../example/c/spin_block.c
   :language: c
   :start-after: [solve]
   :end-before: [solve-end]

``status[1]`` の確認はここでも必要である. デフレーションありの場合の ``6`` は,
取り除いた部分(``deftol`` が大きすぎて右辺ベクトルから捨てた部分, または反復の途中で取り除いた部分)が
しきい値を超えていることを表す.
``komega_bbicg_getresidual_col`` で, 各シフトにおける右辺ベクトルごとの残差ノルムが得られる.
ソルバーが自動的に列ごとの計算に切り替えることはない.
この例では, 8列を別々に解いた結果, および総和則 :math:`\sum_j G_{ij} = 0` と比較して結果を確認している.

.. literalinclude:: ../../../example/c/spin_block.c
   :language: c
   :start-after: [check]
   :end-before: [check-end]

Pythonから
~~~~~~~~~~

``python/spin_block.py`` (``install_dir/share/komega/python/`` にインストールされる)は,
同じ計算を ``komega.solve_block(..., deflation=True)`` で行い, 密行列の解と比較する
(必要なライブラリについては :ref:`tutorialpython` 参照).

.. code-block:: bash

   $ python3 install_dir/share/komega/python/spin_block.py

.. code-block:: python

   out = komega.solve_block(h, b, z, threshold=1e-10, deflation=True)   # deftol=0.0
   print(out.status, out.iterations, out.products)
   print(out.rank, out.width, out.deflated, out.restarts, out.dropped)
   print(out.residual_col.max())            # (nrhs, nz): 列ごとの残差

``deflation=True`` のとき, 行列(またはそれを作用させる関数)は, 常に ``nrhs`` 列ではなく,
1列から ``nrhs`` 列まで(その反復での幅)のブロックに対して呼び出される.
