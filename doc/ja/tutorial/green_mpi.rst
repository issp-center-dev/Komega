.. _tutorialmpi:

MPIプロセスに分散したベクトル
-----------------------------

サンプル ``example/c/green_chain_mpi.c``
(``install_dir/share/komega/example/c/`` にインストールされる)は,
:ref:`tutorialgreen` と同じ鎖模型のグリーン関数を, サイトをプロセスごとのブロックに分けて計算する.
:ref:`tutorialfortran` のFortranプログラムと同じく, ``komega.h`` のShifted BiCG法のルーチンを直接呼び出す.

MPIに関してライブラリが行うことは少ない.
渡されたコミュニケーターのプロセスにわたって, ベクトルの内積の和をとるだけである.
ベクトルのデータを送ることはない. 他はすべてプログラムの側で行う.

*  ベクトルの分散(``ndim`` は **ローカルな** 次元であり, プロセスごとに異なってよい)
*  行列との積. 境界の値の交換を含む.
*  射影 ``r_l``. これは **すべてのプロセスで同じ値** でなければならない
   (そうすれば射影された解 ``x`` と ``status`` もすべてのプロセスで同じになる).

ライブラリは ``--with-mpi=yes`` (:ref:`configoption`)でビルドされている必要がある.

ビルドと実行
~~~~~~~~~~~~

``install_dir`` はMPI版のライブラリのインストール先の絶対パスを表す.

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/c work_c
   $ cd work_c
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas MPICC=mpicc FC=mpif90 NPROCS=4 run_mpi

オブジェクトはMPIのCコンパイラでコンパイルし, MPIのFortranコンパイラでリンクする.
後者が ``libkomega`` に必要なFortranとMPIのランタイムライブラリを加える.
``run_mpi`` はプログラムをビルドし, ``mpirun -np 4`` で起動する
(ターゲット ``green_chain_mpi`` はビルドのみを行う. 別の起動コマンドやそのオプションは ``MPIRUN=...`` で指定する.
例えばコア数が4より少ない計算機でOpen MPIを使う場合は ``MPIRUN="mpirun --oversubscribe"``).
MPI版のライブラリのビルドディレクトリで ``make check`` を実行すると, このサンプルは1プロセスと
``KOMEGA_TEST_NPROCS`` (既定値は2)プロセスで実行される.
CMakeプロジェクト ``install_dir/share/komega/example/cmake`` は,
パッケージが ``Komega_WITH_MPI`` を報告するときにこのサンプルをビルドする
(そのテストは, CMakeが見つけた起動コマンドで1プロセスを起動する).

4プロセスでの出力は次のようになる.

.. code-block:: none

      -2.5000  -6.561049e-01  -7.233591e-02   7.3e-11
      ...
   4 processes, 100 iterations: max |G - G_direct| = 4.99e-15
   OK

(振動数, :math:`G` の実部と虚部, 残差ノルム).
和の順序が変わるので, 数値はプロセス数によらず丸め誤差の範囲で同じである.
直接解法との差が :math:`10^{-8}` 未満でないとき, プログラムは0でない終了ステータスで止まる.

ステップ1: 分散
~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_chain_mpi.c
   :language: c
   :start-after: [layout]
   :end-before: [layout-end]

ライブラリはこの構造体を知らない.
サイトを1つも持たないプロセスがあってもよい(プロセス数がサイト数より多い場合). そのローカルな次元は0である.

ステップ2: 行列との積
~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_chain_mpi.c
   :language: c
   :start-after: [matvec]
   :end-before: [matvec-end]

ホッピングはブロックの最後のサイトと次のブロックの最初のサイトをつなぐので,
積のローカルな部分を計算する前に, 両隣のプロセスと値を1つずつ交換する.
``MPI_PROC_NULL`` との送受信は何もしないので, 鎖の両端も同じコードで扱える.

ステップ3: 射影
~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_chain_mpi.c
   :language: c
   :start-after: [project]
   :end-before: [project-end]

サイト :math:`i_0` を持つプロセスは1つだけであるが, すべてのプロセスが同じ ``r_l`` をライブラリに渡さなければならない.
``x`` は各プロセスで別々に ``r_l`` から積算されるからである.
``r_l`` がプロセスごとに異なると ``x`` の値も異なり,
正しい ``r_l`` を渡したプロセスだけが正しい結果を持つ.

ステップ4: コミュニケーターを渡して初期化する
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_chain_mpi.c
   :language: c
   :start-after: [setup]
   :end-before: [setup-end]

``komega_bicg_init`` の最後の引数は, コミュニケーターの **Fortran** のハンドルを入れた ``int`` へのポインタである.
ハンドルは ``MPI_Comm_c2f`` で得る.

.. warning::

   コミュニケーターの代わりに ``NULL`` を渡すと, ライブラリは和を一切とらない.
   各プロセスは自分の持つ部分だけの内積で反復を行う.
   ライブラリはこれを検出できない. プロセスが2つ以上あれば結果が誤りになるか,
   一部のプロセスだけで反復がブレークダウンする
   (このサンプルでは, 右辺ベクトルの成分を持たないプロセスが ``status[1] = 2`` で止まり,
   他のプロセスは反復を続けるので, プログラムは異常終了するか停止したままになる).
   ``--with-mpi=yes`` なしでビルドされたライブラリはコミュニケーターを無視するので, 同じことが起こる.
   インストールされたライブラリがどのようにビルドされたかは,
   ``pkg-config --variable=with_mpi komega`` とCMakeパッケージの ``Komega_WITH_MPI`` でわかる(:ref:`consumer`).

Fortranではコミュニケーターは ``*_init`` と ``*_restart`` の最後の省略可能な引数であり
(``CALL komega_BICG_init(ndim, nl, nz, x, z, itermax, threshold, MPI_COMM_WORLD)``),
``komega_wrap.h`` では ``MPI_Comm`` を受け取る ``komega_bicg_set_comm(&problem, comm)`` で設定する
(``mpi.h`` を ``komega_wrap.h`` より前にインクルードする. :ref:`cwrapper`).
``MPI_Init`` と ``MPI_Finalize`` はプログラムが呼ぶ. ライブラリはどちらも呼ばない.

ステップ5: ループ
~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_chain_mpi.c
   :language: c
   :start-after: [loop]
   :end-before: [loop-end]

これは逐次プログラムのループと同じである.
すべてのプロセスが一緒に ``komega_bicg_update`` を呼び, ``status`` はすべてのプロセスで同じなので,
同じ反復でループを抜ける.
あるプロセスが自分だけの条件(メモリ確保の失敗, 自分の持つ部分のNaNなど)でループを抜けてはならない.
他のプロセスが次の和の計算で永久に待ち続けることになる.
そのような条件は, このサンプルがメモリ確保について ``MPI_Allreduce`` で行っているように,
まずすべてのプロセスに知らせること.
ライブラリ自身が検出する条件(ブレークダウン, 和をとった量・ ``r_l`` ・ :math:`\pi` に現れたNaNやInf)は,
すべてのプロセスで ``status`` を通して報告される.

ループの後, ``x`` と ``komega_bicg_getresidual`` の残差ノルムはすべてのプロセスで同じであり,
そのうちの1つが出力する.
リスタート用のベクトル(:ref:`getvec`)は ``v2`` と同じくローカルな部分であり, 係数はすべてのプロセスで同じである.
