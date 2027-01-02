.. _tutorialfortran:

同じグリーン関数をFortranから計算する
-------------------------------------

サンプル ``example/fortran/green_chain.F90``
(``install_dir/share/komega/example/fortran/`` にインストールされる)は,
:ref:`tutorialgreen` と同じ鎖模型のグリーン関数を, Shifted BiCG法のルーチンを直接呼び出して計算する.
Fortranには補助層はなく, その必要もない.
反復のループはプログラムの側に書き, ライブラリの呼び出しの間で行列との2つの積を計算する
(:ref:`usage` のリバースコミュニケーション).
他のソルバー(``komega_cg_r``, ``komega_cg_c``, ``komega_cocg``)も同じように使う.
それらでは1反復あたりの積は1回で, 影のベクトルは不要である.
それぞれに短いプログラムがあり, このページの最後の :ref:`tutorialfortransolvers` で説明する.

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
自分のプロジェクトでは, この ``Makefile`` の代わりにCMakeやpkg-configでコンパイルとリンクの指定を得ることもできる
(:ref:`consumer` を参照. ``install_dir/share/komega/example/cmake`` はサンプルプログラムをCMakeでビルドする).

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

.. _tutorialfortransolvers:

他の3つのソルバー
~~~~~~~~~~~~~~~~~

同じディレクトリに, 他のソルバーそれぞれの短いプログラムがある.
どれも130行ほどの1つのプログラム単位で, 反復のループと, 比較のための三重対角系の直接解法からなる.

.. list-table::
   :header-rows: 1
   :widths: 22 18 30 30

   * - プログラム
     - モジュール
     - 行列
     - シフト
   * - ``green_cg_r.F90``
     - ``komega_cg_r``
     - 実対称(吸収端のない鎖)
     - 実数, スペクトルより下
   * - ``green_cg_c.F90``
     - ``komega_cg_c``
     - 複素エルミート(位相のついたホッピング)
     - 実数, スペクトルより下
   * - ``green_cocg.F90``
     - ``komega_cocg``
     - 実対称
     - 複素数(:math:`\omega + i\eta`)

.. code-block:: bash

   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas run_solvers

で3つのプログラムをビルドして実行する(``make ... solvers`` はビルドのみ).
各プログラムは結果, 直接解法との差の最大値, ``OK`` を出力し,
この差が :math:`10^{-8}` 未満でないときは0でない終了ステータスで止まる.
``green_cg_r`` の出力は次のようになる.

.. code-block:: none

   Converged in 34 iterations
   #        z          x       residual
      -4.0000 -0.288675E+00   0.7E-10
      ...
   max |x - x_direct| =  0.33E-15
   OK

``green_cg_c.F90`` の計算部分の全体は次のとおりである.

.. literalinclude:: ../../../example/fortran/green_cg_c.F90
   :language: fortran
   :start-after: [loop]
   :end-before: [loop-end]

上のShifted BiCG法のプログラムとの違いは次のとおりである.

*  1反復あたりの積は ``v12`` :math:`= {\hat H}` ``v2`` の1回で, 影のベクトルはない.
   ``*_update`` の引数は ``(v12, v2, x, r_l, status)`` である.
*  型はソルバーによって決まる(:ref:`init`).
   ``komega_cg_r`` ではベクトル, ``x``, ``z`` が ``REAL(8)``,
   ``komega_cg_c`` ではベクトルと ``x`` が ``COMPLEX(8)`` でシフトは ``REAL(8)``,
   ``komega_cocg`` では行列が実であってもベクトル, ``x``, シフトが ``COMPLEX(8)`` である.
*  ここでは ``nl = 2`` である. ``r_l`` には残差ベクトルの2つのサイトでの成分を入れ,
   ``x(1:2,iz)`` にはシフト ``z(iz)`` に対する解の同じ成分が入る.
*  2つのCG法のソルバーは定符号の系のためのものである. これらのプログラムではすべてのシフトが
   :math:`{\hat H}` の最小固有値(:math:`\geq -2t`)より下にあり, :math:`z - {\hat H}` は負定値である.
   スペクトルの内側の実数のシフトや複素数のシフトには, ``komega_cocg`` (実対称または複素対称行列)
   か ``komega_bicg`` を使う.
*  ``status``, ``*_getresidual``, ``*_finalize`` は上のステップと同じである.

ライブラリのビルドディレクトリでの ``make check`` は, この3つのプログラムもビルドして実行する.
