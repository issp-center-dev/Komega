.. _tutorialobjects:

1つのプロセスで2つのグリーン関数を計算する(ソルバーオブジェクト)
----------------------------------------------------------------

.. warning::

   このページで使うルーチンは **試験的** なものである(:ref:`solverobjects`).
   名前と引数は次のリリースまでに変わる可能性がある.

最初の2つのチュートリアルのルーチンはソルバーの状態をライブラリの中に持つため,
プログラムが同時に進められる計算は1つである.
サンプル ``example/c/green_pair.c`` と ``example/fortran/green_pair.F90``
(``install_dir/share/komega/example/`` にインストールされる)は,
**2つ** の異なる鎖の局所グリーン関数を1つのプロセスで計算する.

1. ``komega_bicg_green`` を使う. 行列ベクトル積を関数で渡すと, 計算全体が実行される.
2. 2つのソルバーオブジェクトを, 1反復ずつ交互に進める.
3. (Cのみ)エラーを報告する積を使い, それが呼び出し側にどう伝わるかを示す.

模型は :ref:`tutorialgreen` と同じ, 端に吸収のある鎖である.
2つの鎖は長さ, ホッピング, 吸収の強さ, サイトが異なる.
結果はすべて三重対角行列の直接解法と比較する.

ビルドと実行
~~~~~~~~~~~~

``install_dir`` はインストール先の絶対パスを表す.

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/c work_c
   $ cd work_c
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas run_pair

.. code-block:: none

   1. komega_bicg_green :  100 iterations, max |G - G_direct| = 4.6e-15
   2. two solver objects:  100 and 120 iterations, max |G - G_direct| = 4.6e-15, 7.4e-15
   3. failing product   : code 8 (KOMEGA_SOLVER_CALLBACK_FAILED = 8), code of the product 3, after 4 iterations
      repeated          : code 0, 120 iterations, max |G - G_direct| = 7.4e-15
   green_pair: OK

最後の桁はコンパイラとBLASライブラリによって変わる.
Fortranのプログラムも ``install_dir/share/komega/example/fortran`` のコピーで同じようにビルドでき
(``make KOMEGA=install_dir BLAS_LIBS=-lopenblas run_pair``), 最初の2行と ``green_pair: OK`` を出力する.
ライブラリのビルドディレクトリで ``make check`` を実行した場合にも, 両方がビルド・実行される.
MPIを有効にしてビルドしたライブラリや, 他のコンパイラを使う場合には, :ref:`tutorialgreen`, :ref:`tutorialfortran` と同じように
``make`` に ``FC`` (と ``CC``)を渡す(たとえば ``FC=mpif90``). ``example/cmake`` のCMakeプロジェクトでも両方のプログラムをビルドできる.

ステップ1: 行列と関数
~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_pair.c
   :language: c
   :start-after: [model]
   :end-before: [model-end]

.. literalinclude:: ../../../example/c/green_pair.c
   :language: c
   :start-after: [callbacks]
   :end-before: [callbacks-end]

関数は, プログラムがライブラリに渡したポインター ``ctx`` (ここでは ``chain_t`` のアドレス)を受け取る.
同じ関数が2つの鎖の両方に使え, 大域変数は必要ない.
関数は0を返し, 積を計算できなかった場合はそれ以外の値を返す.
出力ベクトルは上書きすること(加算してはならない).

ステップ2: 1回の呼び出しで計算全体を実行する
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_pair.c
   :language: c
   :start-after: [green]
   :end-before: [green-end]

``komega_bicg_green`` は計算のコード(0: 収束)を返し, ``ga`` にすべての振動数の :math:`G(\omega_k)` を入れる.
最後の引数はMPIのコミュニケーターである. MPI版のライブラリについては :ref:`solverobjects_mpi` を参照.

ステップ3: 2つの計算を交互に進める
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_pair.c
   :language: c
   :start-after: [objects]
   :end-before: [objects-end]

それぞれのオブジェクトを作成し, ``komega_bicg_solver_step`` で進め, 破棄する.
ループはリバースコミュニケーション(:ref:`usage`)のもので, 2つの計算の反復をどの順序で行うかはプログラムの自由である.
ここでは両方が止まるまで交互に進めている.
結果は, 別々に2回実行した場合と同じ数値になる.
作業用のベクトル(``v2``, ``v12``, ``v4``, ``v14``)はプログラムが持ち, 計算ごとに1組用意する.

ステップ4: 失敗する積
~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_pair.c
   :language: c
   :start-after: [failure]
   :end-before: [failure-end]

5回目の積が3を返す. ``komega_bicg_green`` は停止して ``KOMEGA_SOLVER_CALLBACK_FAILED`` を返し,
関数の返した値を ``cb_code`` に入れる.
``gb`` には, 完了した4回の反復の結果が入っている.
後始末は必要なく, 同じ呼び出しをそのまま繰り返せばよい.
MPIのプログラムでは, 積が1つのプロセスだけで失敗した場合でも, すべてのプロセスがそろってこのコードを返す.

Fortranでの同じ計算
~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/fortran/green_pair.F90
   :language: fortran
   :start-after: [use]
   :end-before: [use-end]

``komega_bicg_green`` に渡す関数は ``BIND(C)`` の関数である.
``ctx`` は ``TYPE(C_PTR)`` で, ここでは鎖の ``C_LOC`` を渡し, 関数の中でFortranのポインターに戻す.

.. literalinclude:: ../../../example/fortran/green_pair.F90
   :language: fortran
   :start-after: [callbacks]
   :end-before: [callbacks-end]

.. literalinclude:: ../../../example/fortran/green_pair.F90
   :language: fortran
   :start-after: [green]
   :end-before: [green-end]

オブジェクトは ``TYPE(komega_bicg_solver)`` の変数である. 次元は64ビット整数で渡す.

.. literalinclude:: ../../../example/fortran/green_pair.F90
   :language: fortran
   :start-after: [objects]
   :end-before: [objects-end]
