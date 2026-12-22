.. _tutorial:

チュートリアル
==============

この章では, ``komega_wrap.h`` (:ref:`cwrapper`)を通して本ライブラリを使う
Cプログラムの全体を順に説明し, その後でPythonからライブラリを試す方法を示す.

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
ライブラリの場所は環境変数
``KOMEGA_LIB`` (``libkomega.so``)および ``KOMEGA_BLAS`` で指定できる.

``python/shiftk_tool.py`` は, ミニアプリ ``ShiftK.out`` 用の小さな入力を作成し,
その出力を直接解法と比較する.

.. code-block:: bash

   $ python3 python/shiftk_tool.py generate work --ndim 12 --kind complex
   $ python3 python/shiftk_tool.py check work --shiftk app/src/ShiftK.out
   PASS: ndim=12 nomega=41 max|G - G_ref| = ...

詳細は ``python/README.md`` を参照.
