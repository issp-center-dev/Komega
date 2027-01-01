.. _shiftklib:

ライブラリとPythonフロントエンド
================================

構成
----

本プログラムの計算部分はFortranライブラリ ``libshiftk`` になっています.
ハミルトニアンとベクトルの積(ファイルから読み込んだ行列, または行列を保持しないスピン鎖),
LOBPCG法による基底状態, :math:`K\omega` ライブラリを用いたShifted COCG/BiCG法の反復,
リスタートファイルの入出力がこのライブラリに含まれます.
利用方法は次の3通りです.

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - フロントエンド
     - 用途
   * - ``ShiftK.out``
     - :ref:`shiftkflow` の計算. **MPIによる並列計算** もできます.
   * - ``python3 shiftk.py``
     - 同じ入力ファイルで同じ出力ファイルを書く同じ計算(1プロセス)と,
       **ShiftK.outにない手法** :
       カーネル多項式法(KPM)によるGreen関数, 櫻井・杉浦法による固有値.
       Pythonモジュール(``import shiftk``)としても使えます.
   * - Cインターフェース ``shiftk.h``
     - 自作のC, C++, Fortranプログラムからライブラリを呼び出す場合
       (MPIプログラムからも可. :ref:`shiftklimits` を参照).

``ShiftK.out`` 自体はライブラリを呼び出す数行の主プログラムであり,
3つのフロントエンドは同じコードを実行します.
``make install`` により次のものがインストールされます
(``install_dir`` はインストール先を表します. :ref:`install` を参照).

* ``libshiftk`` が ``install_dir/lib`` に, ``shiftk.h`` が ``install_dir/include`` に,
* ``shiftk.py`` と ``komega.py`` (``shiftk.py`` が使う :math:`K\omega` ライブラリのローダー)
  が ``install_dir/share/komega/python`` に,
* Cのサンプルプログラムが ``install_dir/share/komega/example/c`` に,
* サンプル入力が ``install_dir/share/komega/sample`` に.

本プログラムのモジュールファイル(``.mod``)はインストールされません.
ライブラリのインターフェースはCインターフェースであり,
Fortranプログラムからは ``ISO_C_BINDING`` を通して呼び出せます.

使い方の例はチュートリアルにあります: Pythonコマンド(:ref:`shiftkpython`),
リスタートと再計算(:ref:`shiftkrestart`), Cのサンプル(:ref:`shiftkc`).

Pythonモジュール
----------------

.. code-block:: python

   import numpy as np
   import shiftk       # python/ (インストール後は install_dir/share/komega/python)を PYTHONPATH に追加

   with shiftk.session(logfile="shiftk.log"):       # init ... finalize
       shiftk.set_ham_chain(nsite=8, Jx=1.0, Jy=1.0, Jz=1.0, Dz=0.0)
       shiftk.set_cg(maxloops=300, convfactor=10)
       shiftk.set_rhs_ground()                      # LOBPCG (ShiftK.outと同じ)
       print(shiftk.info())                         # ndim=256, bicg=False, ...
       er = shiftk.energy_range()                   # er.emin = -3.651..., er.emax = 2.0

       z = np.linspace(-2.0, 6.0, 5) + 0.1j
       res = shiftk.green(z)                        # Shifted COCG
       print(res.converged, res.iterations, res.g)

       kpm = shiftk.kpm(z, nmom=1000)               # 同じGをKPMで
       print(abs(kpm.g - res.g).max())              # 1e-13程度

       eig, lin = shiftk.ss(center=-3.0, radius=0.5)
       print(eig.eig, eig.weight, lin.converged)    # -3.1284..., 0.0973...

ライブラリのメッセージは ``init`` / ``session`` に与えたファイルに,
空文字列の場合は標準出力に書かれます.

.. list-table::
   :header-rows: 1
   :widths: 38 62

   * - 関数
     - 意味
   * - ``run(namelist)``
     - ``ShiftK.out namelist`` の計算全体.
   * - ``init(logfile="")``, ``finalize()``, ``session(logfile="")``
     - 計算の開始と終了. ``session`` は両方を行うコンテキストマネージャーです.
   * - ``setup(namelist)``, ``solve()``
     - ``run`` を2段階に分けたもの. ``setup`` のあと,
       入力ファイルのハミルトニアン, ベクトル, 周波数が設定された状態になり
       (``get_z()``, ``get_rhs()``, ``ham_prod`` など),
       ``solve`` が計算してファイルを書き出します.
   * - ``set_ham_file(filename)``, ``set_ham_chain(nsite, Jx, Jy, Jz, Dz)``
     - ファイル(:ref:`ham`)からのハミルトニアン,
       またはネームリスト ``ham`` のスピン鎖.
   * - ``set_cg(maxloops=0, convfactor=8)``
     - ネームリスト ``cg`` (0: 次元). 何度でも呼べます.
       ``maxloops`` :math:`\ge 0`, :math:`0 \le` ``convfactor`` :math:`\le 300`.
   * - ``set_rhs_file(filename)``, ``set_rhs_ground()``, ``set_rhs(vec)``
     - 右辺ベクトル. ファイル(:ref:`vec`)から,
       ``InVec`` なしの ``ShiftK.out`` と同じ生成, または配列から.
   * - ``green(z, mode="normal", outrestart=False)``
     - 複素周波数の配列に対する :math:`G(z)`. ``mode`` は ``calctype`` です.
       ``outrestart`` を指定すると ``output/`` にリスタートファイルを書き出します.
       ``(g, status, iterations, converged)`` を返します.
       収束しなかった計算はエラーにはなりません
       (``converged`` が ``False`` になります. ``maxloops`` に達した場合も同じです).
       ``mode="restart"`` では, ``maxloops`` は保存された反復も含めた回数です
       (下の ``shiftk_green`` を参照).
       反復を行わない ``mode="recalc"`` では ``converged`` は ``None`` です.
   * - ``ham_prod(vec)``
     - 積 :math:`{\hat H}{\boldsymbol v}`.
   * - ``energy_range()``
     - ``(emin, emax, residual, converged)`` : 最小・最大固有値(LOBPCG),
       その残差ノルムの大きい方, それが ``set_cg`` の閾値より小さいかどうか.
   * - ``info()``, ``get_rhs()``, ``get_z()``
     - 次元, 手法, パラメーター. ベクトルおよび入力ファイルの周波数のコピー.
   * - ``kpm(z, nmom=200, kernel="none", ...)``
     - カーネル多項式法によるGreen関数. 区間は :ref:`shiftkpython` に記載のとおり検査されます
       (``RuntimeError`` / ``ValueError``).
       ``emin`` と ``emax`` を与えて ``check=False`` とすると検査を省きます.
   * - ``ss(center, radius, nq=32, nmom=8, tol=1e-12)``
     - 櫻井・杉浦法による円内の固有値.

ライブラリのエラーは ``shiftk.ShiftKError`` を送出します.
その属性 ``code`` は :ref:`shiftkapi` のエラーコードです.
``finalize()`` のあと, ライブラリは再び使えます.

.. _shiftkapi:

Cインターフェースのリファレンス
-------------------------------

``shiftk.h`` で宣言されています.
すべての関数は ``int`` を返し, 0または次のコードのいずれかです.
引数はすべてポインターです. 文字列はヌル終端で, 255文字までです.

.. list-table::
   :header-rows: 1
   :widths: 8 30 62

   * - コード
     - 名前
     - 意味
   * - 0
     - ``SHIFTK_OK``
     - エラーなし.
   * - 1
     - ``SHIFTK_ERR_INPUT``
     - 入力ファイル(ネームリスト)を開けない, または読めない.
   * - 2
     - ``SHIFTK_ERR_HAM``
     - ハミルトニアンのファイルを開けない, 読めない,
       行列が正方でない, または添字が範囲外.
   * - 3
     - ``SHIFTK_ERR_VEC``
     - ベクトルのファイルを開けない, 読めない,
       または次元がハミルトニアンと異なる.
   * - 4
     - ``SHIFTK_ERR_RESTART``
     - ``output/`` のリスタートファイルを開けない, 読めない,
       または次元が正しくない(生成された右辺ベクトルの ``RHSVec.dat*`` を含む).
   * - 5
     - ``SHIFTK_ERR_ARG``
     - 引数またはパラメーターが不正
       (``calctype``, 周波数の数, サイト数など).
   * - 6
     - ``SHIFTK_ERR_STATE``
     - 呼び出しの順序が正しくない(下記参照).
   * - 7
     - ``SHIFTK_ERR_NPROC``
     - このプロセス数では利用できない.
   * - 8
     - ``SHIFTK_ERR_OUTPUT``
     - 出力ファイルを開けない, または書き込めない
       (ディスクが一杯の場合を含む. 出力ファイルは通常のファイルでなければならない).
   * - 9
     - ``SHIFTK_ERR_MEMORY``
     - メモリーを確保できない
       (``libkomega`` 内部の確保は対象外. :ref:`shiftklimits` を参照).

呼び出しの順序: ``shiftk_init`` → ハミルトニアン
(``shiftk_set_ham_file`` または ``shiftk_set_ham_chain``, 1回) →
必要なら ``shiftk_set_cg`` → 右辺ベクトル
(``shiftk_set_rhs*``, 繰り返し可) → ``shiftk_green`` (何回でも)
→ ``shiftk_finalize``.
``shiftk_setup`` は ``shiftk_init`` と ``shiftk_green`` の間の手順を置き換えます.
``shiftk_finalize`` の前に2回目の ``shiftk_init`` (または ``shiftk_run``)を呼ぶと
``SHIFTK_ERR_STATE`` が返ります.
状態はライブラリ内に保持されるため, 1つのプロセスで同時に行える計算は1つであり,
複数のスレッドから関数を呼んではいけません.
エラーのあとは ``shiftk_finalize`` を呼んでやり直してください.

.. code-block:: c

   int shiftk_run(const char *namelist);

``ShiftK.out namelist`` の計算全体
(``shiftk_init`` と ``shiftk_finalize`` の間で呼んではいけません).

.. code-block:: c

   int shiftk_init(const char *logfile);
   int shiftk_finalize(void);

計算の開始と終了. メッセージは ``logfile`` に, 空文字列の場合は標準出力に書かれます.
``shiftk_finalize`` はメモリを解放し, 常に0を返します.

.. code-block:: c

   int shiftk_setup(const char *namelist);
   int shiftk_solve(void);

``shiftk_setup`` は入力ファイル(:ref:`modpara`)を読み込み,
ハミルトニアン, 右辺ベクトル, パラメーターを設定します.
``shiftk_init`` の直後に呼ばなければなりません.
``shiftk_solve`` は入力ファイルの周波数でGreen関数を計算し,
``ShiftK.out`` のファイルを書き出します.

.. code-block:: c

   int shiftk_set_ham_file(const char *filename);
   int shiftk_set_ham_chain(const int *nsite, const double *Jx, const double *Jy,
                            const double *Jz, const double *Dz);
   int shiftk_set_cg(const int *maxloops, const int *convfactor);

ファイル(:ref:`ham`)からのハミルトニアン, またはネームリスト ``ham`` のスピン鎖
(:ref:`spin` . 次元は :math:`2^{\tt nsite}`, 逐次計算では ``nsite`` は1から30).
``shiftk_set_cg`` は反復の最大数
(``maxloops`` :math:`\le 0` : 次元)と閾値
:math:`10^{-{\tt convfactor}}` (:math:`0 \le` ``convfactor`` :math:`\le 300`)を設定します.
呼ばない場合は次元と :math:`10^{-8}` です. これらはLOBPCG法でも使われます.

.. code-block:: c

   int shiftk_set_rhs_file(const char *filename);
   int shiftk_set_rhs_ground(void);
   int shiftk_set_rhs(const double _Complex *vec);

右辺ベクトル. ファイル(:ref:`vec`)から,
``InVec`` なしの ``ShiftK.out`` と同じ生成(LOBPCG法による基底状態),
またはハミルトニアンの次元の配列から.

.. code-block:: c

   int shiftk_green(const int *nz, const double _Complex *z, const int *mode,
                    const int *outrestart, double _Complex *g, int *status);

``nz`` 個の周波数 ``z`` でのGreen関数 → ``g[nz]``.
``mode`` : ``SHIFTK_NORMAL`` (0), ``SHIFTK_RESTART`` (1), ``SHIFTK_RECALC`` (2).
入力ファイルの ``calctype`` に対応します.
``outrestart`` が0でなければ, リスタートファイルを ``output/`` に書き出します
(モード0と1. ``shiftk_set_rhs_ground`` のベクトルの場合は ``RHSVec.dat*`` も書き出し, モード1がこれを読み込みます).
``status[3]`` は :math:`K\omega` ライブラリのステータスです.
反復が収束したとき ``status[1]`` は0で, ``status[0]`` の絶対値が反復回数です
(``SHIFTK_RESTART`` では保存された計算の反復も含みます. ``maxloops`` はこの合計を制限します).
収束しないまま ``maxloops`` に達したときは, リスタートファイルを書き出すかどうかによらず
``status[1]`` は1です.
保存された計算がすでに収束しているか, すでに ``maxloops`` 回以上の反復を行っている場合,
``SHIFTK_RESTART`` は反復を行わずに保存された反復のステータスを返し,
リスタートファイルは書き換えません.
**収束しなかった計算も0を返します** . ``status[1]`` を確認してください.
``SHIFTK_RECALC`` では反復を行わないので, ``status`` は収束について何も示しません.
結果の精度は保存された反復の精度です.
その他のファイルは書き出されません. ``shiftk_setup`` の周波数は保持されます.

.. code-block:: c

   int shiftk_ham_prod(const double _Complex *in, double _Complex *out);
   int shiftk_energy_range(double *e_min, double *e_max, double *res,
                           int *converged);

積 ``out`` :math:`= {\hat H}` ``in``, およびLOBPCG法による最小・最大固有値.
これらはRayleigh商なので真の区間の内側にあります
(``e_min`` は真の値より小さくならず, ``e_max`` は真の値より大きくなりません.
収束していないときは大きく内側になることがあります).
収束した値は保持されます. ``shiftk_set_cg`` のあと,
および収束していない間は呼び出すたびに, 計算し直されます.
``res`` は2つの残差ノルム :math:`|{\hat H}{\boldsymbol x} - e {\boldsymbol x}|` の大きい方,
``converged`` はそれが ``shiftk_set_cg`` の閾値より小さければ1, そうでなければ0です
(反復は ``maxloops`` で制限されます).
収束していない値をスペクトルの範囲として使わないでください.

.. code-block:: c

   int shiftk_get_info(int *ndim, int *lbicg, int *nomega, int *maxloops,
                       double *threshold);
   int shiftk_get_rhs(double _Complex *vec);
   int shiftk_get_z(double _Complex *z);

次元, 手法(1: BiCG, 0: COCG), 入力ファイルの周波数の数
(``shiftk_setup`` を使わない場合と ``shiftk_solve`` のあとは0),
反復のパラメーター(未設定なら0).
右辺ベクトル(``vec[ndim]``)および入力ファイルの周波数(``z[nomega]``)のコピー.

.. _shiftklimits:

制限事項
--------

* **MPI.** 呼び出し側のプログラムが ``shiftk_init`` または ``shiftk_run`` の前に
  ``MPI_Init`` を呼んでいれば(``ShiftK.out`` はそうします),
  ライブラリは ``MPI_COMM_WORLD`` を使い, そうでなければ逐次で動作します.
  ライブラリ自身が ``MPI_Init`` を呼ぶことはありません.
  したがってPythonフロントエンドは, MPIつきでビルドしたライブラリでも逐次です
  (その場合, MPIの共有ライブラリをロードできる必要があります).
  並列計算では, エラー時にコードを返さずジョブを中断し(``MPI_Abort``),
  ベクトルは各プロセスのローカル部分であり,
  ``ShiftK.out`` の条件(スピン鎖のみ, プロセス数は :math:`2^n`)が適用されます.
  すべてのプロセスが同じ呼び出しを行う必要があります.
  ``maxloops`` のデフォルトは1プロセスの次元なので, 値を指定してください.
  MPIビルドの ``make check`` はこの使い方をテストします(``test/test_shiftk_mpi.c``).
* **メモリー.** ``libshiftk`` 自身の確保の失敗はエラーコード9になります.
  ``libkomega`` 内部の確保(ソルバーのベクトル, および ``outrestart``
  のときの ``maxloops`` 反復分の保存領域)にはステータスがなく,
  そこでメモリーが足りなくなるとプロセスが終了します(Pythonインタープリターも同様).
  ``libshiftk`` は事前に同じ量の確保を試み, 明らかに不可能なサイズはこれで検出されますが,
  保証ではありません.
* 1つのプロセスで同時に行える計算は1つで, スレッドセーフではありません(上記).
* ライブラリのメッセージはFortranが出力します.
  標準出力をファイルにリダイレクトした場合, 呼び出し側のCやPythonプログラムの出力との順序は,
  呼び出しの前に毎回自分の出力をフラッシュしたときにのみ保たれます
  (``shiftk.py`` はそうしています). または ``shiftk_init`` のログファイルを使ってください.
* ファイルは ``ShiftK.out`` と同様にカレントディレクトリで読み書きされます
  (``output/``, ``residual.dat``).
  ディスクが一杯でも他の方法では報告されないため,
  書き出したファイルはすべて検査されます(サイズと最終行).
  そのため出力ファイルは通常のファイルでなければなりません(``/dev/null`` へのリンクは不可).
* カーネル多項式法と櫻井・杉浦法のオプションには, 呼び出している
  :math:`K\omega` ライブラリのルーチンの制限があります.
  積はPythonを通して1回ずつ呼び出されます.
