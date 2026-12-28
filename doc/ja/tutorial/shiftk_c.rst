.. _shiftkc:

ShiftK: Cからライブラリを呼び出す
---------------------------------

``example/c/shiftk_green.c`` はスピン鎖のGreen関数を5つの周波数で計算し,
直接法の解と比較します.
ハミルトニアンはパラメーターで設定し, ベクトルは配列で与えます.

.. literalinclude:: ../../../example/c/shiftk_green.c
   :language: c
   :start-after: [setup]
   :end-before: [setup-end]

すべての関数は0またはエラーコードを返します.
サンプルの ``check`` は最初のエラーで停止します. 引数はすべて参照渡しです.
すべての周波数でのGreen関数が1回の呼び出しで得られます.

.. literalinclude:: ../../../example/c/shiftk_green.c
   :language: c
   :start-after: [green]
   :end-before: [green-end]

比較のため, サンプルではライブラリのハミルトニアンを単位ベクトルに作用させて
(``shiftk_ham_prod``)行列を取り出し, ``shiftk_finalize`` で計算を終了します.

.. literalinclude:: ../../../example/c/shiftk_green.c
   :language: c
   :start-after: [check]
   :end-before: [check-end]

プログラムはCコンパイラーでコンパイルし,
ライブラリをビルドしたFortranコンパイラーでリンクします
(Fortranのランタイムライブラリが追加されます).

.. code-block:: bash

   $ cc -O2 -Iinstall_dir/include -c shiftk_green.c
   $ gfortran -fopenmp -o shiftk_green shiftk_green.o \
       -Linstall_dir/lib -lshiftk -lkomega -llapack -lblas -lm
   $ LD_LIBRARY_PATH=install_dir/lib:$LD_LIBRARY_PATH ./shiftk_green
   # dimension 64, BiCG, 43 iterations
   ...
   max |G - G_direct| = 2.943e-11

``install_dir`` はインストール先の絶対パスを表します.
``install_dir/lib`` がシステムのディレクトリでない場合は, 上のように実行時に ``LD_LIBRARY_PATH``
に含める(または ``-Wl,-rpath,install_dir/lib`` をつけてリンクする)必要があります.
``install_dir/share/komega/example/c`` の ``Makefile`` は両方の手順を行います.
このディレクトリを書き込み可能な場所にコピーして
``make KOMEGA=install_dir BLAS_LIBS=... LAPACK_LIBS=... run_shiftk`` としてください
(``run_shiftk`` の代わりに ``shiftk_green`` とするとビルドのみ).
ライブラリのビルドディレクトリでの ``make check`` も, このサンプルをビルドして実行します.
ヘッダーはC++からもインクルードできます.

