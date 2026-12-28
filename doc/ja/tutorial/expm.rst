.. _tutorialexpm:

時間発展 (C, クリロフ部分空間法)
--------------------------------

``example/c/evolve_chain.c`` (``install_dir/share/komega/example/c/`` にインストールされる)は,
``libkomega_expm`` のルーチン (リファレンス: :ref:`expm`, アルゴリズム: :ref:`expmalgorithm`)を使う例である.
200サイトのエルミートな強束縛鎖の1つのサイトに粒子を置き,

#. その後の時刻の波動関数
   :math:`|\psi(t + \Delta t)\rangle = \exp(-i {\hat H} \Delta t) |\psi(t)\rangle` と,
#. 基底状態に向かう虚時間発展 :math:`\exp(-\tau {\hat H}) |\psi(0)\rangle`

を計算して, 鎖の解析解と比較する.
他のチュートリアルのソルバーは使わない.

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

