.. _tutorialgpu:

GPU上での行列ベクトル積 (C, OpenMP target)
-------------------------------------------

行列ベクトル積 :math:`{\hat H}{\boldsymbol v}` をすでにGPU上で計算しているプログラムは,
本ライブラリをそのまま利用できる.
ライブラリは行列そのものを受け取らず, 呼び出し側に積を求めるだけだからである.
``example/c/green_square.c``
(``install_dir/share/komega/example/c/`` にインストールされる)は,
OpenMPの ``target`` 指示文と :ref:`tutorialgreen` のインターフェース
(``komega_wrap.h``. リファレンス: :ref:`cwrapper`)でこれを示す例である.
デバイス上で実行されるのは積だけである.
反復のベクトルと内積はホスト側に残る.
そのコストは :ref:`tutorialgpucost` で述べる.
ライブラリ自体は変更しておらず, GPU用のオプションなしで通常通りビルドしたものを使う.

模型は周期境界条件の :math:`L \times L` 正方格子上のtight-binding模型

.. math::

   ({\hat H}{\boldsymbol v})(x,y) = -v(x+1,y) - v(x-1,y) - v(x,y+1) - v(x,y-1)

であり, 原点での局所Green関数と局所状態密度

.. math::

   G_{00}(z) = \langle 0 | (z - {\hat H})^{-1} | 0 \rangle, \qquad
   \rho_0(\omega) = -\frac{1}{\pi} {\rm Im}\, G_{00}(\omega + i\eta)

を, :math:`\eta = 0.25` として41個の周波数 :math:`\omega = -5, -4.75, \cdots, 5` で,
Shifted BiCG法の1回の実行により計算する.
結果は有限の格子の厳密な値

.. math::

   G_{00}(z) = \frac{1}{L^2} \sum_{\boldsymbol k} \frac{1}{z - \varepsilon_{\boldsymbol k}}, \qquad
   \varepsilon_{\boldsymbol k} = -2 (\cos k_x + \cos k_y), \qquad
   {\boldsymbol k} = \frac{2\pi}{L} (n_x, n_y)

と比較する.

ホスト上でのビルドと実行
~~~~~~~~~~~~~~~~~~~~~~~~

``install_dir`` はインストール先の絶対パスを表す.

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/c work
   $ cd work
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas run_square

:ref:`tutorialgreen` と同じく, ``BLAS_LIBS`` にはBLASライブラリ(指定しなければ ``-lblas``)を,
``FC`` にはプログラムをリンクするFortranコンパイラ(MPI版のライブラリでは ``FC=mpif90``)を指定する.
これはOpenMPのオプションなしでプログラムをコンパイルし(指示文は無視される),
``./green_square cpu 64`` を実行する.
GPUも特定のコンパイラも必要ない.
ライブラリのビルドディレクトリでの ``make check`` は, この方法でこの例をビルド・実行する.
引数は次の通りである.

.. code-block:: none

   green_square [cpu|gpu [L [file.csv]]]

``cpu`` (デフォルト)では積をホスト上で, ``gpu`` ではOpenMPのデフォルトのデバイス上で計算する.
``L`` は格子の一辺の長さ(デフォルトは64)である.
表は ``file.csv`` を指定すればそのファイルに, 指定しなければ標準出力に書き出される.
出力は次のようになる.

.. code-block:: none

   # device               : cpu
   # lattice              : 64 x 64, dimension 4096
   # frequencies          : 41, omega = -5 ... 5, eta = 0.25
   # product alone        : max |H v - reference| = 0.00e+00 (30 products)
   # status               : converged
   # iterations           : 359
   # products H v, H^+ v  : 718 (718 on the host)
   # time of the solver   : 0.044419 s (0.027563 s in the products)
   # max |G - G_exact|    : 1.70e-12
   omega,re_g,im_g,ldos,abs_error
   -5.00,-2.513112955093909e-01,-2.213884094432165e-02,7.047011941228068e-03,8.328e-16
   -4.75,-2.753435898316406e-01,-2.900377041770072e-02,9.232186860559110e-03,1.222e-15
   ...
   5.00,2.513112955093910e-01,-2.213884094432162e-02,7.047011941228061e-03,7.241e-16
   OK

時間と末尾の桁は, 計算機, コンパイラ, ライブラリに依存する.
ここでのようにOpenMPなしでコンパイルしたプログラムでは, 時間はプロセッサ時間(``clock()``)であり,
OpenMPを有効にした場合は経過時間(``omp_get_wtime()``)である.
``#`` で始まる行は実行の記録である.
表の列は :math:`\omega`, :math:`{\rm Re}\,G_{00}`, :math:`{\rm Im}\,G_{00}`,
:math:`\rho_0`, 厳密な値との差の絶対値である.
終了ステータスが0になるのは, 積が参照実装と一致し, ソルバーが収束し,
NaNやInfがなく, 差の最大値が :math:`10^{-8}` 以下の場合だけである.
これらの検査のいずれかに失敗すると1, 引数が正しくないと2,
``gpu`` を指定したのに積がデバイス上で実行されない場合は3になる.

ステップ1: 積
~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_square.c
   :language: c
   :start-after: [model]
   :end-before: [model-end]

.. literalinclude:: ../../../example/c/green_square.c
   :language: c
   :start-after: [matvec]
   :end-before: [matvec-end]

行列は保存しない. 4つの隣接サイトはサイトの番号 :math:`i = x + L y` から計算する.
剰余をとる前に ``L`` を加えているので, 番号が格子の外に出ることはない.
``main`` は :math:`L \le 32767` だけを受け付ける.
:math:`2 L^2` が32ビットの ``int`` に収まるようにするためである.
ライブラリでは次元 :math:`L^2` の型が ``int`` であり,
上のループはベクトルを :math:`2 L^2` 個の実数の配列として ``int`` の添字で参照する.

-  ``map(to: ...)`` はループの前に入力ベクトルをデバイスへコピーし,
   ``map(from: ...)`` はループの後で結果をホストへコピーする.
   配列はポインタを通してしか分からないので, 長さを明示している.
-  複素ベクトルは, ``2 n`` 個の実数の配列として参照している.
   Cでは, 複素数は実部, 虚部の順に格納されることが保証されており,
   こうするとデバイス上のループは倍精度実数の演算だけで済む.
   ``target`` 領域での複素数演算がどこまで使えるかはコンパイラによって異なるが,
   この書き方であればそれに依存しない.
-  ``if(target: use_gpu)`` により実行時に選択する. ``cpu`` では同じループがホスト上で実行される.
-  ループの中で, ``i = 0`` のときに1回だけ ``omp_is_initial_device()`` を呼び,
   その結果をreductionで受け取る. ループがどこで実行されたかを確実に知る方法はこれだけである.
   デバイスがない場合や使えない場合, OpenMPのプログラムは通常,
   何のメッセージも出さずにその領域をホスト上で実行するからである.

この模型は実対称(したがってエルミート)なので,
:math:`{\hat H}^\dagger` との積としても同じ関数をソルバーに渡している.
非エルミート行列では2つ目のカーネルが必要である( :ref:`tutorialgreen` 参照).

ソルバーを呼ぶ前に, プログラムは選択したデバイス上で積だけを検査する.
比較の相手は, 座標から書き起こし, 境界を明示的に判定する別の実装である.
検査に使うベクトルは, 対称性を持たない複素ベクトルと4つの角の単位ベクトルで,
:math:`L = 2, 3, 4, 5, 8, 9` について行う.
周期境界での添字の誤りは, Green関数になってからでは見分けにくいので, ここで検出する.

ステップ2: デバイスはあるか, 使われているか
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_square.c
   :language: c
   :start-after: [device]
   :end-before: [device-end]

.. literalinclude:: ../../../example/c/green_square.c
   :language: c
   :start-after: [refuse]
   :end-before: [refuse-end]

``gpu`` を指定した場合, ``omp_get_num_devices()`` が正で,
かつ ``target`` 領域が実際にデバイス上で実行されるのでなければ,
プログラムは終了ステータス3で止まる.
実行後にも, ホスト上で実行された積の数(ステップ1で数えている)が0であることを確かめる.
したがって, ホスト上での実行がGPU上での実行として報告されることはない.
さらに, 環境変数 ``OMP_TARGET_OFFLOAD=MANDATORY`` を設定すると,
領域をデバイスで実行できないときにOpenMPのランタイムがプログラムを止める.
``make run_square_gpu`` はこれを設定する.

ステップ3: ソルバー
~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_square.c
   :language: c
   :start-after: [solve]
   :end-before: [solve-end]

.. literalinclude:: ../../../example/c/green_square.c
   :language: c
   :start-after: [project]
   :end-before: [project-end]

これは :ref:`tutorialgreen` と同じ呼び出しであり, デバイスに関することは何も含まない.
右辺ベクトルは原点の単位ベクトルで, 解のうち原点の成分だけを保持する(``nl = 1``).
41個の周波数は, 1つの積の列で解かれる.

ホスト上で測った反復回数(GCC 13.3, OpenBLAS. しきい値 :math:`10^{-10}`)は次の通りである.

.. list-table::
   :header-rows: 1

   * - :math:`L`
     - 8
     - 9
     - 64
     - 256
     - 1024
   * - 次元 :math:`L^2`
     - 64
     - 81
     - 4096
     - 65536
     - 1048576
   * - 反復回数
     - 13
     - 15
     - 359
     - 381
     - 382
   * - 積の回数
     - 26
     - 30
     - 718
     - 762
     - 764

小さい格子では, Krylov部分空間を使い切ったところで反復が終わる.
右辺ベクトルが格子の対称性をすべて持ち, スペクトルが強く縮退しているため,
部分空間は :math:`L^2` よりずっと小さい.
大きい格子では, 反復回数は :math:`\eta` としきい値で決まり, 大きさに依存しなくなる.
これらの回数の最後の桁は計算機の丸めに依存する.
:ref:`tutorialgpurun` の計算機(別のプロセッサ, 別のビルドのOpenBLAS)では,
:math:`L = 64` は358反復(積716回)で, 他の大きさは表の値と同じである.

.. _tutorialgpucost:

何が転送され, どれだけのコストがかかるか
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: none

            host (CPU)                                   device (GPU)
   +-------------------------------+
   | Komega: vectors of the BiCG   |
   | iteration, inner products,    |
   | solutions at the 41 shifts    |
   +-------------------------------+
        |  v  (16 N bytes)                         +---------------------+
        +----------------------------------------> |  out = H v          |
        <----------------------------------------+ |  (stencil loop)     |
        |  out (16 N bytes)                        +---------------------+
        |
        |  ... the same for H^dagger v: two products per iteration
        v
     next iteration

この構成では, 積のたびに入力をデバイスへ, 出力をホストへコピーする.
倍精度複素数の :math:`N` 次元のベクトルでは約 :math:`32 N` バイト,
1反復には2回の積が必要なので1反復あたり :math:`64 N` バイトである.
:math:`L = 1024` では積1回あたり約34 MB, 表の764回の積では計算全体で約26 GBになる.
これらは配列の大きさからの見積もりであり, 測定値ではない.
デバイスが役に立つかどうかは, このコピーの時間と,
ホストが積そのものに要する時間との兼ね合いで決まる.
この例のように軽い積では, 大きく速くなることは期待できない.
1つの計算機で測定した時間を :ref:`tutorialgpurun` に示す.
実行の記録には, ソルバー全体の時間と, そのうち積(転送を含む)に費やした時間が出力されるので,
同じ計算機で2つのモードを比較できる.

この例の目的は, 既存のGPUカーネルを接続できることの確認と,
ベクトルをデバイス上に保持する版のライブラリに対する比較の基準である.
そのような版はまだ存在しない.

GPU向けのビルド
~~~~~~~~~~~~~~~

オフロードを有効にするオプションは ``OFFLOAD_FLAGS`` に指定する.
これは ``green_square.c`` のコンパイルとリンクの両方に使われる.
``make`` はオプションが変わったことを検出しないので,
下の1行目のように, ホスト向けにビルドしたプログラムを先に削除すること
(コンパイラを変えるときも同様である).
NVIDIAのデバイス向けの機能を有効にしてビルドされたGCCでは次のようにする.

.. code-block:: bash

   $ rm -f green_square green_square.o
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas \
       OFFLOAD_FLAGS="-fopenmp -foffload=nvptx-none" green_square
   $ make KOMEGA=install_dir run_square_gpu SQUARE_L=1024

コンパイラがそのように設定されていれば, ``gcc -v`` の出力に ``--enable-offload-targets=nvptx-none`` がある.
オフロード用のコンパイラとランタイムライブラリのプラグインは, 別のパッケージになっていることが多い
(Ubuntu 24.04では ``gcc-13-offload-nvptx`` と ``libgomp-plugin-nvptx1``).
x86-64のUbuntuでは ``OFFLOAD_FLAGS`` に ``-fcf-protection=none`` を加えること.
このシステムのコンパイラはデフォルトで ``-fcf-protection`` を有効にしており,
デバイス向けにはこれが受け付けられないためである.
これらのオプションでは, x86-64上でこの例のコンパイルとリンクまでを確認した. GPU上での実行はしていない.
aarch64のホストでは, Ubuntu 24.04のパッケージのオフロード用コンパイラ(GCC 13.3と14.2)が
``target`` 領域のコンパイル中に内部エラーで終了したため
(このホストからNVIDIAのデバイスへのオフロードが動作しないことは, GCCのbug 96265として報告されている),
そこではClangを用いた.

Clangを使い, ``libkomega`` をgfortranでビルドした場合は次のようにする.

.. code-block:: bash

   $ rm -f green_square green_square.o
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas CC=clang \
       OFFLOAD_FLAGS="-fopenmp --offload-arch=native --cuda-path=/usr/local/cuda-13.0" \
       SQUARE_LD=clang SQUARE_LIBS="-lgfortran -lgomp" green_square
   $ make KOMEGA=install_dir run_square_gpu SQUARE_L=1024

これは :ref:`tutorialgpurun` の実行に用いたコマンドである.
この実行に用いたコンパイラは, 1つのパッケージからインストールしたものではなく,
以下の補足の2点目と3点目の通り, LLVMの2つのリリースの部品を手作業で組み合わせたものである.
コマンドについて3点を補足する.

-  ``--cuda-path`` にはCUDAツールキットの場所を指定する. Clangはその ``ptxas`` と ``nvlink`` を呼び出す.
   ``--offload-arch=native`` は, コンパイルを行う計算機のGPUのアーキテクチャを指定する.
-  プログラムは ``clang`` でリンクし, ``libkomega`` が必要とするFortranのランタイムライブラリを
   ``SQUARE_LIBS`` に指定する. リンカが ``libgfortran.so`` を見つけられない場合は,
   そのディレクトリを ``LIBRARY_PATH`` に加える.
   ``LIBRARY_PATH`` と ``LD_LIBRARY_PATH`` では, LLVMのライブラリのディレクトリをGCCのものより前に置くこと.
   このディレクトリの ``libgomp`` はLLVMのOpenMPライブラリの別名であり,
   プログラムと ``libkomega`` は, LLVMとGCCの2つではなく,
   1つのOpenMPランタイムライブラリを使うことになる.
   以下の実行では, このホスト用のライブラリ(``libomp.so.5``)はLLVM 20.1.2のもの
   (Ubuntu 24.04のパッケージ ``libomp5-20``)であった.
   用いたLLVM 22.1.8のパッケージにこれが含まれていなかったためである.
   Clangとオフロード用のライブラリは22.1.8のものである.
-  Clangは, 自身と完全に同じバージョンのデバイス用OpenMPライブラリ
   (``libompdevice.a``, ``libomptarget-nvptx.bc``)を必要とする.
   ここで用いたバイナリパッケージ(apt.llvm.orgのarm64向けLLVM 22.1.8)にはこれが含まれておらず,
   同じリリースのソースの ``openmp/device`` からコンパイルした.
   このライブラリを含むUbuntu 24.04のClang 20.1は, 小さなテストプログラムをコンパイルできたが,
   そのランタイムライブラリは, CUDA 13でのこのデバイス向けの生成物を受け付けなかった.

NVIDIA HPCコンパイラについては, マニュアルに次のオプションが記載されている. この例では試していない:
``CC=nvc FC=nvfortran FCFLAGS= OFFLOAD_FLAGS=-mp=gpu``. ``libkomega`` は ``nvfortran`` でビルドしておく.

GPU上での実行を報告するときは, 上の記録の行とともに,
デバイスの機種, ドライバのバージョン, コンパイラとオプションを残すこと.

.. _tutorialgpurun:

GPU上での実行
~~~~~~~~~~~~~

この例を, 2026年12月31日にNVIDIA DGX Spark上で実行した.
20コアのaarch64プロセッサと, ホストとメモリを共有するNVIDIA GB10 GPU 1基
(ドライバ 580.178.04, CUDA 13.0)を持つ計算機で, OSはUbuntu 24.04である.
プログラムはClang 22.1.8と上のコマンドでビルドした.
これは標準的なインストールではない. デバイス用のOpenMPライブラリはLLVM 22.1.8のソースからコンパイルし,
ホスト用のものはLLVM 20.1.2から取った(前節の補足を参照).
``libkomega`` はgfortran 13.3 (``-O2``)でビルドし, UbuntuのOpenBLAS 0.3.26とリンクした.
すべての実行で, 環境変数 ``OPENBLAS_NUM_THREADS=1`` と ``OPENBLAS_CORETYPE=ARMV8`` を指定した.
後者はこのプロセッサで必要である. このOpenBLASは自動的に ``armv8sve`` のカーネルを選ぶが,
OpenBLAS 0.3.26と0.3.27ではその ``zdotc`` と ``zdotu`` が誤った実部を返す
(0.3.28で修正されている. `Issue #54 <https://github.com/issp-center-dev/Komega/issues/54>`_).
このカーネルでは複素数のシフトに対するソルバーが収束せず, ライブラリの ``make check`` が失敗した.
``ARMV8`` では実行したすべてのテストが成功する(Pythonのテストは実行していない).
``gpu`` と ``OMP_TARGET_OFFLOAD=MANDATORY`` を指定した :math:`L = 8, 9, 64, 256, 1024, 2048` の実行で,
記録には ``gpu (OpenMP target)`` と, 積の行に ``0 on the host`` が出力され,
状態は ``converged``, 終了ステータスは0であった.
実行中, ``nvidia-smi`` はGPUのプロセスとして ``green_square`` を表示した.
反復回数は同じ計算機での ``cpu`` モードと同じであり,
:math:`G_{00}` の表は出力されたすべての桁で一致した.

.. list-table::
   :header-rows: 1

   * - :math:`L`
     - 8
     - 9
     - 64
     - 256
     - 1024
     - 2048
   * - 反復回数
     - 13
     - 15
     - 358
     - 381
     - 382
     - 382
   * - デバイス上の積の回数
     - 26
     - 30
     - 716
     - 762
     - 764
     - 764
   * - :math:`|G - G_{\rm exact}|` の最大値
     - :math:`1.1 \times 10^{-14}`
     - :math:`4.2 \times 10^{-12}`
     - :math:`2.3 \times 10^{-12}`
     - :math:`1.5 \times 10^{-14}`
     - :math:`5.5 \times 10^{-14}`
     - :math:`9.1 \times 10^{-14}`

以下の時間は記録に出力されたもので, 単位は秒である.
3回の実行の中央値を示し, 括弧内に最小値と最大値を示す.
3つの列はすべて同じ実行ファイルによる.
「ホスト」は ``cpu`` モードで, 積のループは ``OMP_NUM_THREADS`` で指定したスレッド数でホスト上で実行される.
OpenBLASはいずれの場合も1スレッドである.

ソルバーの時間:

.. list-table::
   :header-rows: 1

   * - :math:`L`
     - ホスト, 1スレッド
     - ホスト, 4スレッド
     - GPU
   * - 64
     - 0.028 (0.028 -- 0.028)
     - 0.021 (0.021 -- 0.021)
     - 0.23 (0.22 -- 0.28)
   * - 256
     - 0.46 (0.46 -- 0.46)
     - 0.27 (0.27 -- 0.27)
     - 1.57 (1.41 -- 2.04)
   * - 1024
     - 8.56 (8.55 -- 8.56)
     - 4.66 (4.57 -- 5.11)
     - 7.22 (7.19 -- 7.34)
   * - 2048
     - 35.8 (35.7 -- 35.9)
     - 20.2 (20.2 -- 20.3)
     - 25.0 (25.0 -- 25.1)

そのうち積に費やした時間(GPUでは転送を含む):

.. list-table::
   :header-rows: 1

   * - :math:`L`
     - ホスト, 1スレッド
     - ホスト, 4スレッド
     - GPU
   * - 64
     - 0.020 (0.020 -- 0.020)
     - 0.0095 (0.0095 -- 0.0096)
     - 0.21 (0.20 -- 0.26)
   * - 256
     - 0.33 (0.33 -- 0.33)
     - 0.089 (0.089 -- 0.090)
     - 1.41 (1.25 -- 1.88)
   * - 1024
     - 5.22 (5.22 -- 5.22)
     - 1.32 (1.32 -- 1.32)
     - 3.47 (3.31 -- 3.70)
   * - 2048
     - 20.9 (20.9 -- 20.9)
     - 5.22 (5.22 -- 5.22)
     - 9.91 (9.91 -- 9.92)

この計算機では, :math:`L = 1024` と2048でGPU上の積がホストの1スレッドより短い時間で済み
(ホストの1スレッドの時間はGPUのそれぞれ1.5倍, 2.1倍), それより小さい格子では長くかかった.
ホストの4スレッドと比べると, すべての大きさでGPUの方が長くかかった.
反復の残りの部分(:math:`L = 1024` では8.6秒のうち3.3秒)はホストに残るため,
ソルバー全体の時間には積の時間の差の一部しか現れない.

GPU上の積の時間の内訳を, LLVMのOpenMPライブラリのプロファイル
(``LIBOMPTARGET_PROFILE=file.json``)により, それぞれの大きさについて1回の実行で測定した.
:math:`L = 1024` では, ``target`` 領域内の3.9秒のうち,
デバイスへのコピーが1.8秒, ホストへのコピーが1.4秒, ループ自体の完了待ちが0.6秒であった.
:math:`L = 2048` では10.2秒のうち, それぞれ5.7秒, 3.0秒, 1.4秒であった.
(プロファイルを有効にしたこの1回ずつの実行は, 表の実行よりいくらか長くかかっている.)
すなわち積の時間の5分の4以上が :ref:`tutorialgpucost` の転送である.
この計算機ではデバイスとホストが1つのメモリを共有しているが,
それでも ``map`` した配列はコピーされる.

同じ機種の2台目の計算機で同じ実行を行ったところ,
反復回数と :math:`G_{00}` の表は同じであり, 積の時間はホストで1 %以内,
GPUで20 %以内の差であった(:math:`L = 1024` で4.1秒, :math:`L = 2048` で10.1秒).

これらは, 1つの機種, 1つのコンパイラ, 1つの非常に軽い積についての測定である.
他のGPU, 他のコンパイラ, より重い積でどうなるかを示すものではない.

.. note::

   この例について確認済みのこと:
   ホスト上での積単体と計算全体(``make check`` で実行),
   x86-64上でのGCC 13.3によるNVIDIAデバイス向け(``nvptx-none``)のコンパイルとリンク,
   およびデバイスが見えないときに ``gpu`` が拒否されること,
   aarch64上のClang 22.1.8による上記のGPU上での実行
   (手作業で組み合わせたコンパイラで, ホスト用のOpenMPライブラリはLLVM 20.1.2のもの).
   確認していないこと: GCCでビルドしたプログラムのGPU上での実行, NVIDIA HPCコンパイラ,
   他社のデバイス, 複数のデバイス.
