.. _install:

インストール方法
================

大まかな手順
------------

最もシンプルには次のとおりである.

.. code-block:: bash

   $ ./configure --prefix=install_dir

これにより, ビルドに必要なコンパイラやライブラリ等の環境のチェックが行われ,
Makefile等が作成される.
ただし ``install_dir`` はインストール先のディレクトリの絶対パスとする (以後各自のディレクトリ名で読み替えること).
なにも指定しないと ``/usr/local/`` が設定され, 後述の ``make install`` で
``/usr/local/lib`` 内にライブラリが置かれる (したがって, 管理者権限がない場合には ``install_dir`` を
別の場所に指定しなければならない).
``configure`` にはこの他にも様々なオプションがあり,必要に応じて用途や環境に合わせてそれらを使用する.
詳しくは :ref:`configoption` を参照.

``configure`` の実行が正常に行われ, ``Makefile`` が生成された後は

.. code-block:: bash

   $ make

とタイプしてライブラリ等のビルドを行う.

必要に応じて, 次のコマンドで回帰テストを実行できる.

.. code-block:: bash

   $ make check

これは4つのソルバーのテスト用ドライバ, 各ソルバーおよび他の手法のCによるテスト(密行列での解と比較),
サンプルプログラム, MPI版では複数プロセスでのテスト, さらにPython 3とNumPyがあれば
Pythonインターフェースとミニアプリ ``ShiftK.out`` を通したテストを実行する
(失敗した場合は非ゼロのステータスを返す).
``cmake`` または ``pkg-config`` がある場合には, :ref:`consumer` のCMakeパッケージとpkg-configファイルを使う
小さなプロジェクトのビルドも行う(この部分だけを実行するには ``make -C test check-consumers`` とする).

ビルドが成功したのちに

.. code-block:: bash

   $ make install

とすると, ライブラリが ``install_dir/lib`` に, ミニアプリが ``install_dir/bin`` に置かれる.
C/C++用のヘッダファイル (``komega.h``, ``komega_wrap.h``, ``komega_expm_wrap.h``) とFortranのモジュールファイルは
``install_dir/include`` に置かれる.
ミニアプリのライブラリ (``libshiftk``) とそのヘッダファイル ``shiftk.h`` も同じ場所に,
ミニアプリのPythonフロントエンド ``shiftk.py`` と ``komega.py`` は ``install_dir/share/komega/python`` に置かれる
(:ref:`shiftklib` を参照).
また, ミニアプリのサンプル入力 (``app/sample`` 以下の ``denovo``, ``from_file``, ``chain_real``, ``chain_complex``, ``restart``) が
``install_dir/share/komega/sample`` に,
:ref:`tutorial` のサンプルプログラムが ``install_dir/share/komega/example`` に置かれる.
``make install`` をしなくても, ビルドをしたディレクトリ内にあるライブラリやミニアプリを使うことは可能であるが,
使い勝手がやや異なる.

共有リンクを行ったプログラムの実行時にライブラリを探しにいけるよう,
環境変数 ``LD_LIBRARY_PATH`` に :math:`K\omega` をインストールしたディレクトリを追加する.

.. code-block:: bash

   $ export LD_LIBRARY_PATH=${LD_LIBRARY_PATH}:install_dir/lib

櫻井・杉浦法のルーチン( :ref:`ss` )は別のライブラリ ``libkomega_ss`` に入っている.
``libkomega`` のソルバーはBLASのみを必要とするのに対し, これらはLAPACKを必要とするためである.
これらを使うプログラムは ``-lkomega_ss -lkomega`` に続けてLAPACKとBLASをリンクする.
ソルバーのみを使うプログラムのリンク方法は従来通りである.
カーネル多項式法のルーチン( :ref:`kpm` )はBLASのみを必要とし, ``libkomega`` に入っている.

同様に, クリロフ部分空間法による時間発展のルーチン( :ref:`expm` )はライブラリ ``libkomega_expm`` に入っている.
これはLAPACKと ``libkomega`` を必要とするので,
``-lkomega_expm -lkomega`` に続けてLAPACKとBLASをリンクする.

Shifted block BiCG法( :ref:`block` )も同様に, LAPACKを必要とする別のライブラリ ``libkomega_block`` に入っている.
``-lkomega_block -lkomega`` に続けてLAPACKとBLASをリンクする
(``libkomega_ss`` と合わせて使う場合は ``-lkomega_block -lkomega_ss -lkomega``).

.. _consumer:

インストールしたライブラリを他のプロジェクトから使う
----------------------------------------------------

``make install`` は, 他のプロジェクトがライブラリを見つけるためのファイルも書き出す.
これによりリンクするライブラリやその順序を手で書かずに済む.
CMakeパッケージ (``install_dir/lib/cmake/Komega``) とpkg-configのファイル
(``install_dir/lib/pkgconfig``) である.
どちらも, ヘッダーファイルとFortranのモジュールファイルのディレクトリ
(``install_dir/include``), ライブラリ, および :math:`K\omega` のビルド時に ``configure`` が見つけた
BLASとLAPACKを与える.

.. list-table::
   :header-rows: 1
   :widths: 22 20 20 38

   * - ライブラリ
     - CMakeのターゲット
     - pkg-config
     - 必要なもの
   * - ``libkomega``
     - ``Komega::komega``
     - ``komega``
     - BLAS
   * - ``libkomega_block``
     - ``Komega::block``
     - ``komega-block``
     - ``libkomega``, LAPACK, BLAS
   * - ``libkomega_ss``
     - ``Komega::ss``
     - ``komega-ss``
     - LAPACK, BLAS
   * - ``libkomega_expm``
     - ``Komega::expm``
     - ``komega-expm``
     - ``libkomega``, LAPACK, BLAS

``libkomega`` だけを使うプログラムにはLAPACKはリンクされない.
ミニアプリのライブラリ (``libshiftk``, :ref:`shiftklib`) はこれらのファイルには含まれない.

CMake
~~~~~

.. code-block:: cmake

   cmake_minimum_required(VERSION 3.10)
   project(myapp C)             # Fortran, または両方でもよい

   find_package(Komega 3.0 CONFIG REQUIRED)
   add_executable(myapp main.c)
   target_link_libraries(myapp PRIVATE Komega::komega)

.. code-block:: bash

   $ cmake -S . -B build -DCMAKE_PREFIX_PATH=install_dir
   $ cmake --build build

他のライブラリはコンポーネントとして指定する.

.. code-block:: cmake

   find_package(Komega 3.0 CONFIG REQUIRED COMPONENTS block ss expm)
   target_link_libraries(myapp PRIVATE Komega::block Komega::ss)

このパッケージにはCMake 3.10以降が必要である(ここに示す ``-S``, ``-B`` を使うコマンドには3.13以降が必要).
``Komega::komega`` は常に定義される. コンポーネント
(``komega``, ``block``, ``ss``, ``expm``) でない名前を指定すると, CMakeはコンポーネントの一覧を示して停止する.
要求したバージョンは, メジャー番号がインストールされたものと同じで, それより新しくないときに受け付けられる.

``find_package`` の前に設定できる変数:

- ``Komega_USE_STATIC_LIBS``: ``ON`` にすると静的ライブラリ (``libkomega.a``) をリンクする.
  デフォルトでは, 共有ライブラリがインストールされていればそれを使う.
  静的ライブラリの場合にはFortranのランタイムライブラリが追加されるので, CのプログラムをCコンパイラでリンクできる
  (``FC`` とCコンパイラのベンダーが異なる場合は, この節の最後の注意を参照).
- ``Komega_BLAS_LIBRARIES``, ``Komega_LAPACK_LIBRARIES``: ビルド時に記録されたBLASとLAPACKの
  リンク指定を置き換える.
  :math:`K\omega` をconfigureしたときのBLASと同じ呼び出し規約のBLASを使うこと
  (:ref:`configoption` の ``--enable-zdot`` を参照).
  ``configure`` に変数 ``LIBS`` で与えたライブラリはBLASのリンク指定に記録される.
  つまり :math:`K\omega` のすべてのライブラリに付く. これはpkg-configファイルでも同じである.

パッケージが設定する変数: ``Komega_VERSION``, ``Komega_INCLUDE_DIRS``, ``Komega_MODULE_DIR``
(Fortranのモジュールファイル), ``Komega_LIBRARY_DIR``, ``Komega_LIBRARIES`` (要求したコンポーネントのターゲット),
``Komega_WITH_MPI``, ``Komega_WITH_OPENMP``, ``Komega_Fortran_COMPILER``.

- Fortranのモジュールファイルは, それを書き出したコンパイラ
  (``Komega_Fortran_COMPILER``) でしか読めない. CMakeにも同じコンパイラを指定する
  (``-DCMAKE_Fortran_COMPILER=...``).
- :math:`K\omega` がMPIありでビルドされている場合 (``Komega_WITH_MPI``), パッケージはプロジェクトの言語について
  MPIを探し (``find_package(MPI)``), ``Komega::komega`` に追加する.
  MPIが見つからない場合, :math:`K\omega` は見つからなかったものとして報告される.
  そのようなビルドの静的ライブラリをリンクするCのプロジェクトでは, Fortranも有効にすること
  (``project(myapp C Fortran)``). これによりプログラムがMPIのFortranコンパイラでリンクされ,
  MPIのFortranライブラリが追加される.
- パッケージは自身の場所からディレクトリを求めるので,
  インストール先のディレクトリは全体をまとめて移動できる.
- CMakeは ``CMAKE_PREFIX_PATH`` のディレクトリの下の ``lib/cmake/Komega`` からパッケージを探す.
  ライブラリが別のディレクトリにある場合 (例えば ``--libdir=install_dir/lib64`` としたが,
  CMakeが ``lib64`` を探さないシステムの場合) は, パッケージのディレクトリそのものを指定する:
  ``-DKomega_DIR=install_dir/lib64/cmake/Komega``.

``install_dir/share/komega/example/cmake`` は, :ref:`tutorial` のサンプルプログラムを
この方法でビルドするCMakeプロジェクトである.

.. code-block:: bash

   $ cp -r install_dir/share/komega/example work
   $ cd work/cmake
   $ cmake -S . -B build -DCMAKE_PREFIX_PATH=install_dir
   $ cmake --build build
   $ cd build && ctest --output-on-failure

pkg-config
~~~~~~~~~~

.. code-block:: bash

   $ export PKG_CONFIG_PATH=install_dir/lib/pkgconfig:${PKG_CONFIG_PATH}
   $ cc $(pkg-config --cflags komega) -c main.c
   $ cc main.o $(pkg-config --libs komega) -lm -o myapp
   $ gfortran $(pkg-config --cflags komega) main.F90 $(pkg-config --libs komega) -o myapp

``--cflags`` は ``-Iinstall_dir/include`` を与える. Fortranコンパイラがモジュールファイルを探すのもこのディレクトリである
(``pkg-config --variable=moddir komega``).
他のライブラリについてはそのファイル名を指定する. 例えば
``pkg-config --libs komega-block komega-ss`` や ``pkg-config --libs komega-expm`` とする.
``komega-block`` と ``komega-expm`` は ``komega`` も合わせて与えるが, ``komega-ss`` は与えない
(シフト型ソルバーも呼ぶプログラムでは両方を指定する: ``pkg-config --libs komega-ss komega``).

- 静的リンク: ``pkg-config --static --libs komega`` はFortranのランタイムライブラリを追加する
  (``Libs.private``). ただし共有ライブラリと静的ライブラリの両方がインストールされている場合, リンカは共有の ``libkomega`` を優先する.
- MPIありでビルドされたライブラリでは ``pkg-config --variable=with_mpi komega`` が ``yes`` になる.
  プログラムはMPIのコンパイラ (``mpicc``, ``mpif90``) でコンパイル・リンクする.
  静的リンクするCのプログラムは ``mpif90`` でリンクする.
- ``pkg-config --define-variable=prefix=new_dir ...`` とすると, ``new_dir`` に移動したインストール先を使える.
- pkg-configは実行時のライブラリ検索パスを書き込まない. 共有ライブラリをリンクしたプログラムを実行するには,
  上と同様に ``install_dir/lib`` を ``LD_LIBRARY_PATH`` に追加する.

.. note::

   これはCMakeとpkg-configの両方に当てはまる.
   静的リンク用のFortranランタイムライブラリは, ``configure`` が見つけたFortran 77コンパイラ
   (``F77``) のものである. ``FC`` が別のベンダーのコンパイラの場合は, ``F77`` にも同じものを指定するか
   (``./configure FC=ifx F77=ifx``), プログラムをFortranコンパイラでリンクすること.
   ``FC`` のOpenMPフラグ(例えば ``-fopenmp``)も同じリンク指定に含まれる.
   別のベンダーのCコンパイラがこれを受け付けない場合も, プログラムをFortranコンパイラでリンクする.

.. _configoption:

configureのオプション
---------------------

configureには多数のオプションと変数があり, それらを組み合わせて指定する.
指定しない場合にはデフォルト値が使われる.

.. code-block:: bash

  $ ./configure --prefix=/home/komega/ --with-mpi=yes FC=mpif90

おもなものを次に挙げる.

``--prefix``

   デフォルト: ``--prefix=/usr/local/``.
   ライブラリ等のインストールを行うディレクトリツリーを指定する.

``--with-mpi``

   デフォルト: ``--with-mpi=no`` (MPIを用いない).
   MPIを用いるか (``--with-mpi=yes``), 否かを指定する.
   gfortran 10以降では ``FCFLAGS`` に ``-fallow-argument-mismatch`` を加える
   (例: ``FCFLAGS="-O2 -fallow-argument-mismatch"``).
   本ライブラリは ``MPI_Allreduce`` を異なる型(実数・複素数・整数)のバッファで呼び出しており,
   MPIライブラリがその明示的なインターフェースを持たない場合, これらのコンパイラはそれをエラーとするためである.

``--with-openmp``

   デフォルト: ``--with-openmp=yes`` (OpenMPを用いる).
   OpenMPを用いるか否か (``--with-openmp=no``) を指定する.

``--enable-shared``

   デフォルト: ``--enable-shared``.
   共有ライブラリを作成するか否か

``--enable-static``

   デフォルト: ``--enable-static``.
   静的ライブラリを作成するか否か.

``--enable-zdot`` / ``--disable-zdot``

   デフォルト: 自動判定.
   BLASの ``ZDOTC`` / ``ZDOTU`` 関数を使用するかどうかを制御する.
   一部のBLAS (特にmacOSの標準のBLASやAccelerateフレームワーク) では,
   これらの関数が複素数の結果を :math:`K\omega` が期待するレジスタ渡しではなく,
   隠れた第一引数を介して返す (``f2c``/``g77`` の呼出規約) ため,
   プログラムがクラッシュする.
   デフォルトでは ``configure`` が小さなテストプログラムをコンパイル・実行して
   これを自動判定する. BLASの ``ZDOTC`` が正しく動作する場合はそれを使用し,
   そうでない場合はFortran組込み関数 ``DOT_PRODUCT`` / ``SUM`` に切り替える
   (マクロ ``-D__NO_ZDOT`` を定義するのと等価).
   ``--enable-zdot`` を指定するとBLASの関数の使用を強制し,
   ``--disable-zdot`` を指定すると組込み関数へのフォールバックを強制する
   (いずれも自動判定を行わない).
   クロスコンパイル時 (テストプログラムを実行できない場合) には,
   安全側のフォールバック (``--disable-zdot`` 相当) が自動的に選択される.

``--enable-threadsafe``

   デフォルト: ``--disable-threadsafe``.
   もしもOpenMPのパラレルリージョンの内側で :math:`K\omega` を呼び出したい
   (それぞれのスレッドで異なる問題を解きたい)場合には,
   このオプションを用いる (**試験的**).

``FC``

   デフォルト: システムにインストールされているfortranコンパイラをスキャンして,
   自動的に設定する. ``--with-mpi`` を指定した時にはそれに応じたコマンド
   (``mpif90`` 等)を自動で探し出して設定する. 
   ``configure`` の最後に出力される ``FC`` が望んだものでは無かった場合には
   ``./configure FC=gfortran`` のように手で指定する.

``--help``

   このオプションを指定した時には, ビルドの環境設定は行われず,
   上記を含めたすべてのオプションを表示する.
