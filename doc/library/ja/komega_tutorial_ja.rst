.. _tutorial:

チュートリアル
==============

この章では, ``komega_wrap.h`` (:ref:`cwrapper`)を通して本ライブラリを使う
Cプログラムの全体を順に説明し, 同じ計算をライブラリのルーチンを直接呼び出して行う
Fortranプログラム(:ref:`tutorialfortran`), 次に櫻井・杉浦法で固有値を求めるプログラム
(:ref:`tutorialss`), カーネル多項式法で状態密度を求めるプログラム
(:ref:`tutorialkpm`), 時間発展のプログラム(:ref:`tutorialexpm`),
Shifted block BiCG法で縮退した固有値を分離するプログラム(:ref:`tutorialblock`)を説明する.
最後にPythonからライブラリを試す方法を示す.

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

インストールされたライブラリを使う場合
(``install_dir`` はインストール先の絶対パスを表す. 相対パスでは ``work`` の中から探すことになる):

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
      -2.5000 -6.561049e-01 -7.233591e-02   7.3e-11
      ...
   max |G - G_direct| = 1.43e-14

   3. recalc on 41 frequencies: converged (0 products H v)
   max |G - G_direct| = 5.24e-14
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

.. _tutorialfortran:

同じグリーン関数をFortranから計算する
-------------------------------------

サンプル ``example/fortran/green_chain.F90``
(``install_dir/share/komega/example/fortran/`` にインストールされる)は,
前節のグリーン関数を, Shifted BiCG法のルーチンを直接呼び出して計算する.
Fortranには補助層はなく, その必要もない.
反復のループはプログラムの側に書き, ライブラリの呼び出しの間で行列との2つの積を計算する
(:ref:`usage` のリバースコミュニケーション).
他のソルバー(``komega_cg_r``, ``komega_cg_c``, ``komega_cocg``)も同じように使う.
それらでは1反復あたりの積は1回で, 影のベクトルは不要である.

ビルドと実行
~~~~~~~~~~~~

``install_dir`` はインストール先の絶対パスを表す.

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/fortran work_fortran
   $ cd work_fortran
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas run

ライブラリのビルドに使ったFortranコンパイラを使うこと.
``install_dir/include`` にあるモジュールファイル ``komega_bicg.mod`` は, そのコンパイラでしか読めない.
``gfortran`` と ``-O2 -fopenmp`` はこの ``Makefile`` の既定値にすぎない.
ライブラリのビルドに合わせて, コンパイラとフラグを ``FC=...``, ``FCFLAGS=...`` で指定する
(例: MPI版のライブラリでは ``FC=mpif90``).
ライブラリのビルドディレクトリで ``make check`` を実行した場合にも, このサンプルはビルド・実行される.

出力は次のようになる.

.. code-block:: none

   Converged in 100 iterations
   #    omega       Re G          Im G       residual
      -2.5000 -0.656105E+00 -0.723359E-01   0.7E-10
      ...
   max |G - G_direct| =  0.50E-14
   OK

末尾の桁はコンパイラやBLASライブラリによって変わる.

ステップ1: 行列
~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/fortran/green_chain.F90
   :language: fortran
   :start-after: [model]
   :end-before: [model-end]

ライブラリがこのモジュールを見ることはない. ``matvec`` は :math:`{\hat H}{\boldsymbol v}`
または :math:`{\hat H}^\dagger{\boldsymbol v}` を計算する. ``direct`` は結果の確認にだけ使う.

ステップ2: 初期化
~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/fortran/green_chain.F90
   :language: fortran
   :start-after: [use]
   :end-before: [use-end]

.. literalinclude:: ../../../example/fortran/green_chain.F90
   :language: fortran
   :start-after: [setup]
   :end-before: [setup-end]

``v2`` には, 最初の反復の前に右辺ベクトルを入れておく.
それ以降は残差ベクトルが入る(ライブラリが更新する). ``v4`` は影のベクトルで,
右辺ベクトルと直交しないベクトルであれば何でもよい(ここでは同じベクトル).
``x(nl,nz)`` に射影された解が入る. ``itermax`` は反復回数の上限で,
``itermax > 0`` のときライブラリはリスタート用のデータも保存する(:ref:`restart`).
MPIプログラムでは, 最後の省略可能な引数としてコミュニケーターを与える.

ステップ3: ループ
~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/fortran/green_chain.F90
   :language: fortran
   :start-after: [loop]
   :end-before: [loop-end]

``komega_BICG_update`` を呼ぶ前に毎回, 残差ベクトルの射影 ``r_l``
(ここではサイト :math:`i_0` の成分)と,
積 ``v12`` :math:`= {\hat H}` ``v2``, ``v14`` :math:`= {\hat H}^\dagger` ``v4`` を与える.
``status(1)`` が負になったら反復は終了である.

ステップ4: 結果
~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/fortran/green_chain.F90
   :language: fortran
   :start-after: [result]
   :end-before: [result-end]

``status(2)`` は反復が終了した理由を表す. ``0`` は収束, ``1`` は ``itermax`` への到達,
``2`` から ``4`` は破綻, ``5`` はNaNもしくはInfの出現である(:ref:`update`).
``x`` を使う前に必ず確認すること.
``komega_BICG_finalize`` は, 失敗した場合も含めてすべての経路で呼ぶ必要がある.
同時に実行できる計算は1つだけであり, 次の ``*_init`` の前に配列を解放しておかなければならないためである.

.. _tutorialss:

円の内側の固有値 (C, 櫻井・杉浦法)
-----------------------------------

``example/c/eigen_ss.c`` (``install_dir/share/komega/example/c/`` にインストールされる)は,
``libkomega_ss`` のルーチン (:ref:`ss`, :ref:`ssalgorithm`)を使う例である.
100サイトのエルミートな強束縛鎖について,
円 :math:`|z - 0.5| < 0.2` の内側にある固有値 :math:`E_k` と,
その固有ベクトルのサイト :math:`i_0` での重み, すなわち

.. math::

   G(z) = \langle i_0 | (z - {\hat H})^{-1} | i_0 \rangle
   = \sum_k \frac{|\langle i_0 | \phi_k \rangle|^2}{z - E_k}

の極と留数を求める.
新しいソルバーは使わない.
最初の節とまったく同じようにShifted BiCG法で円周上の点での :math:`G` を計算し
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

.. _tutorialkpm:

カーネル多項式法による状態密度 (C)
----------------------------------

``example/c/dos_kpm.c`` (``install_dir/share/komega/example/c/`` にインストールされる)は,
``komega_kpm_*`` のルーチン (:ref:`kpm`, :ref:`kpmalgorithm`)を使う例である.
2000サイトの強束縛鎖について, 端のサイトでの局所状態密度

.. math::

   \rho(E) = \langle 0 | \delta(E - {\hat H}) | 0 \rangle

と, 複素エネルギーでのグリーン関数 :math:`\langle 0 | (z - {\hat H})^{-1} | 0 \rangle` を計算する.
線形方程式は解かない. チェビシェフモーメント
:math:`\mu_n = \langle 0 | T_n({\tilde H}) | 0 \rangle` を行列ベクトル積で一度計算すれば,
他のすべてはこの数値から得られる.
シフト線形方程式ソルバーと異なり, 計算コストはモーメントの数であらかじめ決まり,
これがスペクトル全体でのエネルギー分解能を決める.

ビルドと実行
~~~~~~~~~~~~

``install_dir`` はインストール先の絶対パスを表す.

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/c work
   $ cd work
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas run_kpm

リンクするのは ``libkomega`` とBLASだけである
(``BLAS_LIBS`` には使用する環境のBLASライブラリを指定する. この ``Makefile`` のデフォルトは ``-lblas``).
ライブラリのビルドディレクトリで ``make check`` を行うと, この例もビルドして実行される.

出力は次のようになる.

.. code-block:: none

   1. 200 moments from 100 products H v: status 0
      max |mu - mu_exact| = 1.56e-15
   2. komega_kpm_dos (Jackson kernel): status 0

   #     E        rho(E)      semi-infinite chain
      -1.50     0.210554     0.210542
      -1.25     0.248457     0.248481
      -1.00     0.275619     0.275664
      -0.75     0.295020     0.295081
      -0.50     0.308131     0.308202
      -0.25     0.315737     0.315813
       0.00     0.318232     0.318310
       0.25     0.315737     0.315813
       0.50     0.308131     0.308202
       0.75     0.295020     0.295081
       1.00     0.275619     0.275664
       1.25     0.248457     0.248481
       1.50     0.210554     0.210542
   max |rho - rho_exact| = 7.81e-05

   3. komega_kpm_green: status 0
      G(0.5+0.3i) = 0.2117558453 -0.8305420008i, |G - G_exact| = 1.57e-16
   OK

厳密値は半無限鎖のもの,
:math:`\rho(E) = \sqrt{4 t^2 - E^2} / (2 \pi t^2)` および
:math:`G(z) = (z - \sqrt{z^2 - 4 t^2}) / (2 t^2)`
(:math:`|z|` が大きいところで減衰する分枝)である.
2000サイトの鎖の端のサイトの最初の4000個のモーメントは, 半無限鎖のものに一致する.
末尾の桁はコンパイラやライブラリによって変わる.

ステップ1: 模型とモーメントの数
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/dos_kpm.c
   :language: c
   :start-after: [model]
   :end-before: [model-end]

行列はエルミートでなければならない. ライブラリが行列に触れるのはこの積を通してだけである.

.. literalinclude:: ../../../example/c/dos_kpm.c
   :language: c
   :start-after: [parameters]
   :end-before: [parameters-end]

ステップ2: 固有値の範囲
~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/dos_kpm.c
   :language: c
   :start-after: [init]
   :end-before: [init-end]

``emin`` と ``emax`` は行列のすべての固有値を含んでいなければならない.
この例では既知(:math:`|E| < 2 t`)であるが, 一般には安全な上下界
(たとえばGershgorinの円, もしくはLanczos法による見積もりを十分に広げたもの)を使う.
これは呼び出し側の責任である.
チェビシェフベクトルが発散すれば ``komega_kpm_update`` は ``status[1] = 2`` で停止するが,
わずかに外にある固有値や, 右辺ベクトルでの重みが小さい固有値は,
検出されないまま高次のモーメントを狂わせることがある( :ref:`kpm` の注意を参照).
右辺ベクトルは ``v2`` に入れて ``komega_kpm_init`` に渡す.
このルーチンは, 最大の要素が1/2と1の間になるようにベクトルを2の冪で割り
(この例では ``v2[0]`` は0.5になる), その因子を記憶する.
モーメントは元のベクトルに対するものであり,
ベクトル全体のスケールによってライブラリ内の内積がオーバーフローもしくはアンダーフローすることはない
(行列との積は呼び出し側の責任である. 保証される内容は :ref:`kpm` の ``komega_kpm_init`` を参照).
``v2`` は返されたまま使うこと.
``idouble = 1`` は1回の積からモーメントを2つ得る指定であり,
ブラとケットが同じベクトルなので可能である.
失敗した場合(引数が不正, ``v2`` にNaNまたはInfがある, すでにモーメントの計算が進行中である),
``komega_kpm_init`` は ``status[0]`` に負の値を返す(どの場合かは ``status[1]`` でわかる).

ステップ3: モーメント
~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/dos_kpm.c
   :language: c
   :start-after: [loop]
   :end-before: [loop-end]

ループはソルバーと同じリバースコミュニケーションである.
``status[0]`` が負になるまで, ``v2`` に返されたベクトルに行列を掛けて ``komega_kpm_update`` を呼ぶ.
終了後, ``status[1]`` が成否を, ``status[2]`` が ``mu`` に入っているモーメントの数を示す.
ブラがケットと異なる場合(``idouble = 0``)は, 各呼び出しの前に
``v_l[a]`` :math:`= \langle {\boldsymbol l}_a |` ``v2`` :math:`\rangle` を(``v2`` はそのまま使って)計算する.
このとき呼び出しは ``nmom`` 回必要であり, 最後の呼び出しの前の積は省略できる.
以降のステップに必要なのは配列 ``mu`` だけである. ファイルに保存して後で使うこともできる.

ステップ4: 状態密度
~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/dos_kpm.c
   :language: c
   :start-after: [dos]
   :end-before: [dos-end]

エネルギーは任意である. 同じモーメントをどのようなグリッド, どのカーネルにも使える.
Jacksonカーネルでは状態密度は非負になり, 各固有値は,
スペクトルの中央で幅 :math:`\pi a / N` のガウス関数に近い形に広げられる
(:math:`a`: 区間の半幅, :math:`N`: モーメントの数. この例では0.03).
これより細かい構造, たとえばこの鎖の個々の準位(間隔0.003)は均されて見えない.
分解能を上げるにはモーメント, すなわち行列ベクトル積を増やすしかない.

.. csv-table::
   :header: "NMOM", "行列ベクトル積", "rho の最大誤差"
   :widths: 10, 10, 20

   50, 25, 1.2e-03
   200, 100, 7.8e-05
   800, 400, 4.9e-06

(``make clean`` の後に ``make CFLAGS="-O2 -DNMOM=50" ... run_kpm`` とする.
最後の判定 ``OK`` が表示されるのはデフォルト値の場合だけである.)
``kernel = 2`` (Lorentz)では, かわりに小さな虚部を持つグリーン関数と同じローレンツ型の広がりになる.
``kernel = 0`` (カーネルなし)は実軸上では使うべきではない.

ステップ5: グリーン関数
~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/dos_kpm.c
   :language: c
   :start-after: [green]
   :end-before: [green-end]

実軸から離れたところでは, グリーン関数のチェビシェフ級数は等比級数的に収束する.
そのためカーネルは不要であり, この例では丸め誤差の精度で結果が得られている.
区間の内側の実数のエネルギーに対しては ``komega_kpm_green`` は遅延グリーン関数の値を返し,
モーメントが実数であれば(ブラとケットが同じベクトルであるこの例はそうである),
その虚部は同じカーネルでの ``komega_kpm_dos`` の結果の :math:`-\pi` 倍である.

Pythonから
~~~~~~~~~~

``python/`` のテスト用ツール(:ref:`tutorialpython` を参照)による同じ手順.

.. code-block:: python

   import numpy as np
   import komega

   n = 2000
   H = -(np.eye(n, k=1) + np.eye(n, k=-1))
   b = np.zeros(n); b[0] = 1.0

   mu = komega.kpm_moments(H, b, 200, -2.0, 2.0)          # <b|T_n|b>, 積は100回
   e = np.linspace(-1.5, 1.5, 13)
   rho = komega.kpm_dos(mu, -2.0, 2.0, e, kernel="jackson").real
   g = komega.kpm_green(mu, -2.0, 2.0, [0.5 + 0.3j])

.. _tutorialexpm:

時間発展 (C, クリロフ部分空間法)
--------------------------------

``example/c/evolve_chain.c`` (``install_dir/share/komega/example/c/`` にインストールされる)は,
``libkomega_expm`` のルーチン (:ref:`expm`, :ref:`expmalgorithm`)を使う例である.
200サイトのエルミートな強束縛鎖の1つのサイトに粒子を置き,

#. その後の時刻の波動関数
   :math:`|\psi(t + \Delta t)\rangle = \exp(-i {\hat H} \Delta t) |\psi(t)\rangle` と,
#. 基底状態に向かう虚時間発展 :math:`\exp(-\tau {\hat H}) |\psi(0)\rangle`

を計算して, 鎖の解析解と比較する.
前節までのソルバーは使わない.

ビルドと実行
~~~~~~~~~~~~

``install_dir`` はインストール先の絶対パスを表す.

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/c work
   $ cd work
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas LAPACK_LIBS= run_expm

リンクの指定は ``-lkomega_expm -lkomega $(LAPACK_LIBS) $(BLAS_LIBS)`` である
(``libkomega_expm`` は ``libkomega_ss`` と同様にLAPACKを必要とする).
この ``Makefile`` のデフォルトは ``LAPACK_LIBS=-llapack`` であり,
上の例で空にしているのはOpenBLASがLAPACKを含んでいるためである.
BLASとLAPACKが別のライブラリの場合は ``BLAS_LIBS=-lblas LAPACK_LIBS=-llapack`` のように両方を指定する.
ライブラリのビルドディレクトリで ``make check`` を行うと, この例もビルドして実行される.

出力は次のようになる.

.. code-block:: none

   1. Real time, dt = 2, mmax = 30, tol = 1e-10

   #  t    products sub-steps  P(site0)      P (exact)      width      |psi|^2 - 1
     2.0      18       1   0.1577279715  0.1577279715    2.82843    0.0e+00
     4.0      18       1   0.0294639996  0.0294639996    5.65685    0.0e+00
     6.0      18       1   0.0022742704  0.0022742704    8.48528   -3.3e-16
    ...
    20.0      18       1   0.0000542711  0.0000542711   28.28427   -3.3e-16
   180 products H v in all; max |psi - psi_exact| = 1.02e-10

   2. Imaginary time, tau = 20: 58 products, 2 sub-steps
      energy -1.9874604394 (exact -1.9874604394; ground state -1.9997557139)
      max |psi - psi_exact| / |psi| = 5.54e-12
   OK

(最後の桁はコンパイラーやBLASにより異なる).
出発点のサイトでの確率は長い鎖では :math:`J_0(2t)^2` であり,
波束の幅は :math:`\sqrt{2} t` で広がる.

ステップ1: 行列をコールバック関数として与える
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

必要なのは行列ベクトル積 :math:`{\hat H} {\boldsymbol v}` のみである
(:math:`{\hat H}^\dagger` は不要. 行列はエルミートでなければならない).

.. literalinclude:: ../../../example/c/evolve_chain.c
   :language: c
   :start-after: [model]
   :end-before: [model-end]

ステップ2: 問題を記述する
~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/evolve_chain.c
   :language: c
   :start-after: [params]
   :end-before: [params-end]

.. literalinclude:: ../../../example/c/evolve_chain.c
   :language: c
   :start-after: [setup]
   :end-before: [setup-end]

``mmax`` はクリロフ部分空間の最大次元(メモリはベクトル ``mmax`` + 2 本),
``tol`` は1回の呼び出しの誤差の見積もりに対する許容値(結果のノルムに対する相対値),
``itermax`` は1回の呼び出しでの行列ベクトル積の最大回数である.

ステップ3: 実時間発展
~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/evolve_chain.c
   :language: c
   :start-after: [realtime]
   :end-before: [realtime-end]

``komega_expm_apply`` を1回呼ぶと ``psi`` が :math:`\exp(c {\hat H}) \psi` で置き換えられる.
ここでは :math:`c = -i \Delta t` である. 戻り値は必ず確認すること.
``KOMEGA_EXPM_FINISHED`` 以外の場合, ベクトルは要求したものでは *ない*
(``KOMEGA_EXPM_ITERMAX`` の場合は区間の ``res.done`` の割合まで進めたベクトルである. :ref:`expm` 参照).

``|psi|^2 - 1`` の列は丸め誤差の程度である.
これは手法の性質(各サブステップがユニタリである)であって, 結果が正確であることを示すものではない.
精度は ``tol`` で制御する.
呼び出しを繰り返すと誤差は足し合わされる. ここでは ``tol`` :math:`= 10^{-10}` の10回の呼び出しの後で,
厳密な波動関数との差は :math:`1.0 \times 10^{-10}` である.

ステップ4: 虚時間発展
~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/evolve_chain.c
   :language: c
   :start-after: [imagtime]
   :end-before: [imagtime-end]

違いは係数 :math:`c = -\tau` のみである.
結果のノルムは1ではなく :math:`\langle \psi | e^{-2 \tau {\hat H}} | \psi \rangle^{1/2}` であり,
:math:`\tau` とともに指数関数的に増大もしくは減衰するので, 長い区間ではオーバーフロー
(``KOMEGA_EXPM_NONFINITE``)やアンダーフローが起こりうる.
その場合は区間を分割して途中でベクトルを規格化するか, :math:`{\hat H}` を定数だけずらす.

ステップ5: ``mmax``, ``tol`` と時間刻みの選び方
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

これらのパラメーターはコンパイル時に変更できる
(``make`` は ``CFLAGS`` の変更を検知しないので, ``clean`` が必要である).

.. code-block:: bash

   $ make clean
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas LAPACK_LIBS= CFLAGS="-O2 -DMMAX=10" run_expm

実時間発展の部分(:math:`\Delta t = 2` で10ステップ, ``tol`` :math:`= 10^{-10}`)の行列ベクトル積の回数は次の通りである.

.. list-table::
   :header-rows: 1

   * - ``MMAX``
     - 行列ベクトル積
     - 1ステップあたりのサブステップ数
     - 最大誤差
   * - 4
     - 93640
     - 2341
     - :math:`1.5 \times 10^{-10}`
   * - 6
     - 4440
     - 74
     - :math:`1.3 \times 10^{-10}`
   * - 10
     - 600
     - 6
     - :math:`8.0 \times 10^{-11}`
   * - 20
     - 180
     - 1
     - :math:`1.0 \times 10^{-10}`
   * - 30
     - 180
     - 1
     - :math:`1.0 \times 10^{-10}`

-  小さな ``mmax`` でも計算はできるが高くつく. サブステップが非常に短くなるためである.
   1つのサブステップで1ステップ全体を進められるようになると(ここでは18次元),
   ``mmax`` をそれ以上大きくしても何も変わらない.
   実際に使われる次元は誤差の見積もりで決まる.
-  ``mmax = 30`` で ``tol`` を :math:`10^{-6}`, :math:`10^{-10}`, :math:`10^{-13}` とすると,
   10ステップの行列ベクトル積は140, 180, 210回,
   誤差は :math:`4.6 \times 10^{-7}`, :math:`1.0 \times 10^{-10}`, :math:`1.1 \times 10^{-13}` となる.
   許容値を厳しくしても計算量はあまり増えない.
   (``-DTOL=1e-6`` ではプログラムは ``FAILED`` で終了する.
   プログラム自身の厳密解との比較が :math:`10^{-8}` を要求しているためである.)
-  長い時間刻みを与えてもライブラリが分割するので問題ない.
   ``mmax = 30`` で :math:`\Delta t = 20` の1ステップ(``-DDT=20.0 -DNSTEP=1``)は4サブステップ, 118回の行列ベクトル積で済み,
   :math:`\Delta t = 2` の10ステップの180回より少ない. 30次元すべてが使われるためである.
   時間刻みは波動関数が必要な時刻によって決めればよい.

Fortranから使う場合や, ラッパーを使わずにMPIでベクトルを分散させる場合は,
``komega_expm_init`` と ``komega_expm_update`` を直接呼ぶ(:ref:`expm`).

.. _tutorialblock:

ブロックソルバーによる縮退した固有値 (C)
----------------------------------------

``example/c/eigen_block.c`` (``install_dir/share/komega/example/c/`` にインストールされる)は,
120サイトのリングの2つのサイト :math:`i_0`, :math:`i_1` についての :math:`2 \times 2` 行列

.. math::

   G_{ab}(z) = \langle i_a | (z - {\hat H})^{-1} | i_b \rangle

を, 円周上の求積点で, Shifted block BiCG法
(``libkomega_block``; :ref:`block`, :ref:`blockalgorithm`)の1回の実行で計算し,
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
この値が意味を持つのは ``0`` と ``1`` (``itermax`` に到達)の後だけなので,
``2`` 以上のコードの後ではプログラムはこれを呼ばず, 残差も出力しない.

Step 4: 固有値
~~~~~~~~~~~~~~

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

.. _tutorialpython:

Pythonからライブラリを試す
--------------------------

ソースツリーの ``python/`` ディレクトリにテスト用の小さなツールがある.
Python 3とNumPy, および共有ライブラリ(``libkomega.so``)が必要である.
これらはテスト用のツールであり, ライブラリのサポートされたPythonインターフェースではない
(同じディレクトリの ``shiftk.py`` はミニアプリのPythonフロントエンドで,
``komega.py`` とともにインストールされる. ミニアプリのマニュアルを参照).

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
``solve_block`` は ``libkomega_block.so`` (``KOMEGA_BLOCK_LIB``)を,
``ss_points`` / ``ss_eig`` は ``libkomega_ss.so`` (``KOMEGA_SS_LIB``)を必要とし,
どちらもLAPACKを必要とする(``KOMEGA_LAPACK``; BLASライブラリがLAPACKを含まない場合).
指定しなければ, これらのライブラリは ``libkomega.so`` と同じ場所で探される.

``komega.kpm_moments``, ``komega.kpm_dos``, ``komega.kpm_green`` はカーネル多項式法のルーチン
(:ref:`kpm`. ``libkomega.so`` に含まれる)を呼び出す. 例は :ref:`tutorialkpm` の最後にある.

時間発展(:ref:`expm`)は ``komega.expm`` で使うことができる
(``libkomega_expm.so`` とLAPACKが必要. ``KOMEGA_EXPM_LIB``, ``KOMEGA_LAPACK`` で指定できる).

.. code-block:: python

   psi0 = np.zeros(n, dtype=complex); psi0[0] = 1.0
   res = komega.expm(H, psi0, -1j * 0.5, tol=1e-10, mmax=30)   # exp(-0.5i H) psi0
   print(res.finished, res.nprod, res.nstep, res.error, res.psi)

``python/shiftk_tool.py`` は, ミニアプリ ``ShiftK.out`` 用の小さな入力を作成し,
その出力を直接解法と比較する.

.. code-block:: bash

   $ python3 python/shiftk_tool.py generate work --ndim 12 --kind complex
   $ python3 python/shiftk_tool.py check work --shiftk app/src/ShiftK.out
   PASS: ndim=12 nomega=41 max|G - G_ref| = ...

詳細は ``python/README.md`` を参照.
