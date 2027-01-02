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
このソルバーでは扱えない(デフレーションを行わないため). :ref:`block` の注意を参照.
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

