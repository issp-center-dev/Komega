.. _tutorial:

チュートリアル
==============

この章では, ``komega_wrap.h`` (:ref:`cwrapper`)を通して本ライブラリを使う
Cプログラムの全体を順に説明し, 次に櫻井・杉浦法で固有値を求めるプログラム
(:ref:`tutorialss`)を説明する. 最後にPythonからライブラリを試す方法を示す.

鎖模型のグリーン関数 (C)
------------------------

サンプル ``example/c/green_chain.c``
(``install_dir/share/komega/example/c/`` にインストールされる)は,
100サイトの強束縛鎖模型の局所グリーン関数

.. math::

   G(\omega) = \langle i_0 | (\omega + i \eta - {\hat H})^{-1} | i_0 \rangle

を多数の周波数 :math:`\omega` について一度に計算する.
末端のサイトに吸収項 :math:`-i\gamma` があるため
:math:`{\hat H}` はエルミートではない.
すなわち :math:`{\hat H}^\dagger` は :math:`{\hat H}` と異なり,
Shifted BiCG法(``komega_wrap.h`` が対象とする解法)にはそれを与える必要がある.
(この :math:`{\hat H}` は複素対称ではあるので, Shifted COCG法を使うこともできる.)
本ライブラリの言葉では,
シフト点は :math:`z_k = \omega_k + i \eta`,
右辺ベクトルは :math:`| i_0 \rangle` であり,
各解ベクトルの1成分だけを求める(``nl = 1``).

ビルドと実行
~~~~~~~~~~~~

インストールされたライブラリを使う場合:

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/c work
   $ cd work
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas run

``BLAS_LIBS`` には使用する環境のBLASライブラリを指定する(この ``Makefile`` のデフォルトは ``-lblas``).
オブジェクトファイルはCコンパイラでコンパイルし,
リンクはライブラリのビルドに使ったFortranコンパイラで行う
(Fortranのランタイムライブラリが追加されるため).
``gfortran`` と ``-fopenmp`` はこの ``Makefile`` のデフォルト値にすぎない.
ライブラリのビルドに使ったコンパイラとフラグを ``FC=...`` および ``FCFLAGS=...`` で与えること
(例えばMPI版のライブラリでは ``FC=mpif90``, あるいは ``FC=ifx FCFLAGS=-qopenmp``).
Cコンパイラは ``CC=...`` で指定する.
ライブラリのビルドディレクトリで ``make check`` を行った場合にも, このサンプルがビルド・実行される.

出力は次のようになる.

.. code-block:: none

   1. first run : not converged within the maximum number of iterations (20 iterations, 20 products H v)
   2. resumed   : converged (100 iterations in total, 100 products H v)

   #    omega       Re G          Im G       residual
      -2.5000 -6.561049e-01 -7.233591e-02   1.5e-33
      ...
   max |G - G_direct| = 1.43e-14

   3. recalc on 41 frequencies: converged (0 products H v)
   max |G - G_direct| = 4.90e-14
   OK

``G_direct`` は, サンプルの中で三重対角の連立方程式を直接解いて得た値である.
末尾の桁はコンパイラやBLASライブラリに依存する.

ステップ1: 行列をコールバック関数として与える
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

本ライブラリが行列を直接扱うことはない.
ユーザーは,
:math:`{\hat H}{\boldsymbol v}` および :math:`{\hat H}^\dagger{\boldsymbol v}`
(シフトを含まない)を計算する関数と,
ベクトルを求めたい成分へ射影する関数を与える.

.. literalinclude:: ../../../example/c/green_chain.c
   :language: c
   :start-after: [callbacks]
   :end-before: [callbacks-end]

.. note::

   2番目の関数は :math:`{\hat H}^\dagger` を作用させなければならない.
   両方に :math:`{\hat H}` を使ってよいのは :math:`{\hat H}` がエルミートの場合だけであり,
   そうでない場合には反復は正しい解に収束しない.

最後の引数 ``ctx`` は, 下記の ``p.ctx`` に与えたポインタである.
ここでは模型のパラメーターを渡すのに使っている.

ステップ2: 問題を記述する
~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_chain.c
   :language: c
   :start-after: [setup]
   :end-before: [setup-end]

``komega_bicg_problem`` と ``komega_bicg_state`` は ``{0}`` で初期化しなければならない.

ステップ3: 解く
~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_chain.c
   :language: c
   :start-after: [solve]
   :end-before: [solve-end]

``komega_bicg_solve`` は反復を実行し, :ref:`cwrapper` に挙げたコードのいずれかを返す.
``g[k]`` は ``k`` 番目のシフト点に対する射影された解である(一般には ``g[i + nl * k]``).
このチュートリアルではわざと ``itermax`` を小さくしているので,
最初の呼び出しは ``KOMEGA_ITERMAX`` を返す.
計算を続けるのに必要なデータは ``state`` に保存される.

ステップ4: 続きを計算する
~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_chain.c
   :language: c
   :start-after: [resume]
   :end-before: [resume-end]

``state`` に以前の計算のデータが入っている場合には, そこから計算が継続される
(右辺ベクトルは不要であり, ``itermax`` は追加の反復回数を表す).
``state`` の中の配列をファイルに書き出し, 別の実行で読み込むこともできる.
配列の大きさについては :ref:`cwrapper` を参照.

ステップ5: 行列ベクトル積なしで別の周波数を計算する
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_chain.c
   :language: c
   :start-after: [recalc]
   :end-before: [recalc-end]

``komega_bicg_recalc`` は, ``state`` に保存された係数から
新しいシフト点での解を求める.
反復を追加することはできないので,
保存された反復で収束しないシフト点がある場合には ``KOMEGA_ITERMAX`` が返される.

ステップ6: うまくいかない場合
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

戻り値は必ず確認すること.
``KOMEGA_NONFINITE`` はNaNもしくはInfが現れたことを表し,
多くの場合コールバック関数が返したベクトルに原因がある.
破綻を表すコード(``KOMEGA_ALPHA_DIVERGED``, ``KOMEGA_PI_SEED_ZERO``, ``KOMEGA_SHADOW_ORTHOGONAL``)
は, この右辺ベクトルでは反復を続けられないことを表す.
``state`` が更新されるのは ``KOMEGA_CONVERGED`` と ``KOMEGA_ITERMAX`` の場合だけであり,
それ以外の場合は元のまま残される.
プログラムの最後では ``komega_bicg_state_free(&state)`` でリスタート用のデータを解放している.

.. _tutorialss:

円の内側の固有値 (C, 櫻井・杉浦法)
-----------------------------------

``example/c/eigen_ss.c`` (同じディレクトリにインストールされる)は,
``libkomega_ss`` のルーチン (:ref:`ss`, :ref:`ssalgorithm`)を使う例である.
100サイトのエルミートな強束縛鎖について,
円 :math:`|z - 0.5| < 0.2` の内側にある固有値 :math:`E_k` と,
その固有ベクトルのサイト :math:`i_0` での重み, すなわち

.. math::

   G(z) = \langle i_0 | (z - {\hat H})^{-1} | i_0 \rangle
   = \sum_k \frac{|\langle i_0 | \phi_k \rangle|^2}{z - E_k}

の極と留数を求める.
新しいソルバーは使わない.
前節とまったく同じようにShifted BiCG法で円周上の点での :math:`G` を計算し
(すべての点を1回の計算で求める), その数値を ``komega_ss_eig`` で後処理する.
固有ベクトルそのものは得られない.

ビルドと実行
~~~~~~~~~~~~

.. code-block:: bash

   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas LAPACK_LIBS= run_ss

``libkomega_ss`` はBLASに加えてLAPACKを必要とする. リンクの指定は
``-lkomega_ss -lkomega $(LAPACK_LIBS) $(BLAS_LIBS)`` である.
この ``Makefile`` のデフォルトは ``LAPACK_LIBS=-llapack`` であり,
上の例で空にしているのはOpenBLASがLAPACKを含んでいるためである.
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
すべてのシフト点が1つのKrylov部分空間を共有するので, 点がいくつあっても,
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
次節を参照.

.. _tutorialblock:

ブロックソルバーによる縮退した固有値 (C)
----------------------------------------

``example/c/eigen_block.c`` (同じディレクトリにインストールされる)は,
120サイトのリングの2つのサイト :math:`i_0`, :math:`i_1` についての :math:`2 \times 2` 行列

.. math::

   G_{ab}(z) = \langle i_a | (z - {\hat H})^{-1} | i_b \rangle

を, 円周上の求積点で, Shifted block BiCG法
(``libkomega_block``; :ref:`block`, :ref:`blockalgorithm`)の1回の実行で計算し,
``nl = 2`` として ``komega_ss_eig`` に渡す例である.
リングの固有値 :math:`E_k = -2 \cos(2 \pi k / N)` は2重に縮退している
(:math:`k` と :math:`N - k`).
右辺ベクトルが1つの場合にはそれぞれの対は1回しか現れない(前節参照)が,
2つの右辺ベクトルを使うと両方が得られる.

ビルドと実行
~~~~~~~~~~~~

.. code-block:: bash

   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas LAPACK_LIBS= run_block

リンクの指定は ``-lkomega_block -lkomega_ss -lkomega $(LAPACK_LIBS) $(BLAS_LIBS)`` である
(``libkomega_block`` は ``libkomega_ss`` と同様にLAPACKを必要とする).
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
   max |E - E_exact| = 2.00e-13, max |sum of weights - exact| = 6.48e-16
   OK

円 :math:`|z - 0.4667| < 0.2` の内側の固有値がそれぞれ2回ずつ現れる.
縮退した固有値の固有ベクトルは一意ではないので, 2つの重みも一意ではない.
その和は対への射影演算子
:math:`(2 / N) \cos[2 \pi k (i_a - i_b) / N]` であり, 最後の2列でこれを比較している.
最後の数桁はコンパイラやライブラリに依存する.

Step 1: 行列とブロックの積
~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/eigen_block.c
   :language: c
   :start-after: [model]
   :end-before: [model-end]

ソルバーが必要とするのは, ``NRHS`` 本のベクトルを順に並べたブロックと :math:`{\hat H}` の積である.

Step 2: 初期化
~~~~~~~~~~~~~~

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

Step 3: ループ
~~~~~~~~~~~~~~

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

Step 4: 固有値
~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/eigen_block.c
   :language: c
   :start-after: [eig]
   :end-before: [eig-end]

``nl = nrhs`` のとき, 射影された解の配列は ``komega_ss_eig`` の引数 ``g`` と同じ並びになる.
``NQ`` と ``NMOM`` の選び方は前節の通りである. Hankel行列の大きさは ``nl*nmom`` である.

この小さな行列はテスト用の問題であり, 実軸に近い点は全空間
(120次元, 2本のベクトルで60反復)を使い切って初めて収束する.
大きな行列では, 反復はそれよりずっと前に終了する.

Pythonからライブラリを試す
--------------------------

ソースツリーの ``python/`` ディレクトリにテスト用の小さなツールがある.
Python 3とNumPy, および共有ライブラリ(``libkomega.so``)が必要である.
これらはテスト用のツールであり, サポートされたPythonインターフェースではない.

.. code-block:: python

   import numpy as np
   import komega            # python/ の中で実行するか, PYTHONPATHに追加する

   n = 8
   H = np.diag(np.arange(1.0, n + 1)) + 0.1 * (np.eye(n, k=1) + np.eye(n, k=-1))
   b = np.ones(n)
   z = np.array([0.5 + 0.1j, 2.5 + 0.1j])

   res = komega.solve("cocg", H, b, z)       # x[:, k] = (z_k - H)^-1 b
   print(res.converged, res.iterations, res.x[:, 0])

   # 途中で止め, 続きを計算し, 行列ベクトル積なしで別のシフト点を求める
   first = komega.solve("cocg", H, b, z, itermax=3)
   res = komega.solve("cocg", H, b, z, restart=first.restart)
   new = komega.recalc("cocg", res.restart, np.array([1.5 + 0.1j]), nl=n)

第1引数で解法を選ぶ: ``"cg_r"``, ``"cg_c"``, ``"cocg"``, ``"bicg"``.
``komega.solve_block(H, B, z)`` は右辺ベクトルのブロック ``B`` に対してShifted block BiCG法を呼び出し,
``komega.ss_points`` / ``komega.ss_eig`` は櫻井・杉浦法のルーチンを呼び出す.
ライブラリの場所は環境変数
``KOMEGA_LIB`` (``libkomega.so``)および ``KOMEGA_BLAS`` で指定できる.

``python/shiftk_tool.py`` は, ミニアプリ ``ShiftK.out`` 用の小さな入力を作成し,
その出力を直接解法と比較する.

.. code-block:: bash

   $ python3 python/shiftk_tool.py generate work --ndim 12 --kind complex
   $ python3 python/shiftk_tool.py check work --shiftk app/src/ShiftK.out
   PASS: ndim=12 nomega=41 max|G - G_ref| = ...

詳細は ``python/README.md`` を参照.
