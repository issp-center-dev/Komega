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

