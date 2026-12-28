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
     - 前章の計算. **MPIによる並列計算** もできます.
   * - ``python3 shiftk.py``
     - 同じ入力ファイルで同じ出力ファイルを書く同じ計算(1プロセス)と,
       **ShiftK.outにない手法** :
       多項式展開法(KPM)によるGreen関数, 櫻井-杉浦法による固有値.
       Pythonモジュール(``import shiftk``)としても使えます.
   * - Cインターフェース ``shiftk.h``
     - 自作のC, C++, Fortranプログラムからライブラリを呼び出す場合
       (MPIプログラムからも可. :ref:`shiftklimits` を参照).

``ShiftK.out`` 自体はライブラリを呼び出す数行の主プログラムであり,
3つのフロントエンドは同じコードを実行します.
``make install`` により次のものがインストールされます.

* ``libshiftk`` が ``PREFIX/lib`` に, ``shiftk.h`` が ``PREFIX/include`` に,
* ``shiftk.py`` と ``komega.py`` (``shiftk.py`` が使う :math:`K\omega` ライブラリのローダー)
  が ``PREFIX/share/komega/python`` に,
* Cのサンプルプログラムが ``PREFIX/share/komega/example/c`` に,
* サンプル入力が ``PREFIX/share/komega/sample`` に.

本プログラムのモジュールファイル(``.mod``)はインストールされません.
ライブラリのインターフェースはCインターフェースであり,
Fortranプログラムからは ``ISO_C_BINDING`` を通して呼び出せます.

Pythonコマンド
--------------

必要なもの: Python 3, NumPy, および共有ライブラリとしてビルドされた :math:`K\omega`
(``configure`` のデフォルト).

.. code-block:: bash

   $ cd app/sample/chain_complex
   $ python3 ../../../python/shiftk.py namelist.def

インストール済みの :math:`K\omega` を使う場合は次のようにします.

.. code-block:: bash

   $ cp -r PREFIX/share/komega/sample/chain_complex . ; cd chain_complex
   $ python3 PREFIX/share/komega/python/shiftk.py namelist.def

前章の入力ファイルを読み込み, ``ShiftK.out namelist.def`` と同じメッセージを出力し,
同じファイル
(``output/dynamicalG.dat``, ``output/TriDiagComp.dat``, ``output/ResVec.dat0``,
``residual.dat``)を書き出します.
``calctype = "restart"``, ``"recalc"`` も同様に動作します.
終了ステータスは0, エラーの場合は1です(理由が1行で表示されます).

``libshiftk`` と ``libkomega`` は, ビルドツリー内およびインストール先では何も設定しなくても見つかります
(これらのために ``LD_LIBRARY_PATH`` を設定する必要はありません).
これらが使うBLAS・LAPACKライブラリは, 通常のプログラムと同様にロードできる必要があります
(標準の場所にあるか, ``KOMEGA_BLAS`` (LAPACKが別のライブラリなら ``KOMEGA_LAPACK`` も),
または ``LD_LIBRARY_PATH`` で指定します).
それ以外の場合, または別のビルドを使う場合は次の環境変数を設定してください.

* ``SHIFTK_LIB`` : ``libshiftk.so`` (macOSでは ``.dylib``)のパス.
  ``libkomega`` は対応する場所
  (同じディレクトリ, または同じビルドツリーの ``src/.libs``)のものが使われます.
* ``KOMEGA_LIB``, ``KOMEGA_BLAS``, ``KOMEGA_LAPACK`` : 必要な場合のみ.
  ``python/README.md`` を参照してください
  (例えばBLASライブラリが標準の場所にない場合の
  ``KOMEGA_BLAS=/opt/OpenBLAS/lib/libopenblas.so`` . これらは ``libshiftk`` より先にロードされます).

多項式展開法(KPM)によるGreen関数
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   $ python3 ../../../python/shiftk.py namelist.def --method kpm --nmom 400

     KPM : 400 moments in [-2.103499, 1.891581], kernel none
     output/dynamicalG_kpm.dat, output/kpm_moments.dat are written.

ハミルトニアン, 右辺ベクトル, 周波数は入力ファイルのものを使います.
Chebyshevモーメント
:math:`\mu_n = \langle i | T_n({\tilde H}) | i \rangle` を
高々 ``nmom`` 回のハミルトニアン-ベクトル積で計算し,
そこからすべての周波数でのGreen関数を求めます
(:math:`K\omega` ライブラリの ``komega_kpm_*`` . ライブラリのマニュアルを参照).
ハミルトニアンはエルミートでなければなりません.

* ``output/dynamicalG_kpm.dat`` : コメント2行のあと, 周波数ごとに1行,
  ``dynamicalG.dat`` と同じ4列
  (:math:`z` の実部と虚部, :math:`G` の実部と虚部)を10桁で出力します.
* ``output/kpm_moments.dat`` : 区間(``emin``, ``emax``, ``margin``)を記したコメント行,
  コメント行, そのあとに
  :math:`n`, :math:`{\rm Re}\,\mu_n`, :math:`{\rm Im}\,\mu_n`.

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - オプション
     - 意味
   * - ``--nmom N``
     - モーメントの数(デフォルト200). エネルギー分解能はおよそ
       :math:`\pi (E_{\rm max}-E_{\rm min})/N` であり,
       周波数の虚部より細かくなければなりません.
   * - ``--kernel NAME``
     - ``none`` (デフォルト), ``jackson``, ``lorentz`` のいずれか.
       カーネルなしでも, 虚部がゼロでない周波数では ``nmom`` が十分大きければ級数は収束します.
       カーネルは打ち切った級数の振動を抑えますが, スペクトルをぼかします.
   * - ``--kparam X``
     - Lorentzカーネルのパラメーター(デフォルト4).
   * - ``--emin E``, ``--emax E``
     - スペクトルを含む区間. デフォルトはLOBPCG法で求めた最小・最大固有値を,
       その残差ノルムだけ外側に動かした値. 下記の注意を参照.
   * - ``--margin X``
     - 区間をこの割合だけ広げます(デフォルト0.01).

サンプル ``chain_complex`` (虚部0.1)では, カーネルなしの400モーメントで
``dynamicalG.dat`` の5桁と一致します.
Jacksonカーネルを使うとピークが目に見えて広がります.

区間の外に固有値があると結果が壊れるため, 区間は検査されます.
検査に通らない計算は, ファイルを書かずにメッセージを出して0でない終了ステータスで終わります.

* ``--emin`` と ``--emax`` の両方を与えない限り, LOBPCG法の値が収束している必要があります
  (入力ファイルの ``maxloops`` はLOBPCG法の反復も制限します. 片方だけでは不十分です).
  収束していないときは ``--emin`` と ``--emax`` の両方を与えるか, ``maxloops`` を大きくしてください
  (モジュールでは, より大きい ``maxloops`` で ``set_cg`` を呼び, 再び ``kpm`` を呼びます).
* 与えた区間(``--margin`` で広げたもの)がLOBPCG法の値を含まない場合はエラーです.
  これらの値はスペクトルの内側にあるので,
  この検査は区間が狭すぎることは示せますが, 十分であることは示せません.
  LOBPCG法の値が収束していないときは, 区間を確認できなかった旨の警告が出ます.
* :math:`K\omega` ライブラリのルーチンはChebyshevベクトルが増大すると停止します.
  また, 有限でない結果はエラーです.

櫻井-杉浦法による固有値
~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   $ python3 ../../../python/shiftk.py namelist.def --method ss --center -0.1 --radius 0.45

     Sakurai-Sugiura : 2 eigenvalue(s) in |z - (-0.100000)| < 0.450000 (rank 6)
            -0.3229837217   -5.342e-16   weight   2.016652e-01
             0.1466617401   -5.615e-16   weight   1.889223e-01
     output/ss_eig.dat is written.

円 :math:`|z - {\tt center}| = {\tt radius}` 上の ``nq`` 個の点でのGreen関数を
Shifted COCG/BiCG法で計算し(全点を1つのKrylov部分空間で),
そのモーメントから円内の固有値を求めます
(:math:`K\omega` ライブラリの ``komega_ss_eig``).
入力ファイルの周波数は円のデフォルト値にのみ使われます.
反復には入力ファイルの ``maxloops``, ``convfactor`` が使われます.

* ``output/ss_eig.dat`` : コメント3行(円, ランク, 線形方程式の収束)のあと,
  固有値ごとに1行: 固有値の実部と虚部, 重み
  :math:`|\langle \phi | i \rangle|^2` の実部と虚部.

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - オプション
     - 意味
   * - ``--center E``, ``--radius R``
     - 円(中心は実軸上). デフォルトは, 入力ファイルの
       [Re ``OmegaMin``, Re ``OmegaMax``] を直径とする円.
   * - ``--nq N``
     - 求積点の数(デフォルト32).
   * - ``--nmom N``
     - モーメントの数(``kpm`` と同じオプション. ここでのデフォルトは8). 円の内部および周辺の固有値の数より大きく,
       かつ :math:`2 N \le` ``nq`` でなければなりません.
   * - ``--tol X``
     - 特異値の打ち切り(デフォルト :math:`10^{-12}`).

注意:

* 右辺ベクトルと重なりを持つ固有ベクトルの固有値だけが得られます.
* 重みが無視できるほど小さい(例えば :math:`10^{-12}`)固有値は,
  丸め誤差レベルの偽の解であることがあります. ``nq`` や円を変えると変化します.
* 円内の固有値の数が多いと精度が落ちます
  (ライブラリのマニュアルの ``komega_ss_eig`` の注意を参照).
  小さな円を使ってください.
  表示されるランクが ``nmom`` に達した場合は警告が出力されます.
  線形方程式が収束しなかった場合の終了ステータスは3です.

.. _shiftkrestart:

リスタートと再計算の例
----------------------

サンプル ``app/sample/restart`` (ファイルから読み込む12次元の複素ハミルトニアン)には,
ネームリスト ``cg`` と ``dyn`` だけが異なる3つの入力ファイルがあります.

.. list-table::
   :header-rows: 1
   :widths: 18 82

   * - ファイル
     - 内容
   * - ``step1.def``
     - ``calctype = "normal"``, ``maxloops = 5``, ``outrestart = .TRUE.`` :
       収束前に反復を打ち切り, リスタートファイルを書き出します.
   * - ``step2.def``
     - ``calctype = "restart"``, ``maxloops = 120``, ``outrestart = .TRUE.`` :
       保存された残差ベクトルから収束するまで反復を続け, リスタートファイルを再び書き出します.
   * - ``step3.def``
     - ``calctype = "recalc"``, 別の周波数グリッド(虚部0.05の61点):
       ハミルトニアン-ベクトル積を行いません.

.. code-block:: bash

   $ cd app/sample/restart
   $ python3 ../../../python/shiftk.py step1.def     # または ../../src/ShiftK.out step1.def
      ...
      Not Converged in iteration            5
   $ python3 ../../../python/shiftk.py step2.def
      ...
      Num. of Iteration (Previous Run) :            5
      ...
      Converged in iteration           12
   $ python3 ../../../python/shiftk.py step3.def
      ...
      Num. of Iteration (Previous Run) :           12

2番目のステップのあとの ``output/dynamicalG.dat`` は,
中断しない計算(``calctype = "normal"``, ``maxloops = 120``)のものと同じになり,
3番目のステップのあとは新しいグリッドでのGreen関数が入ります.
2つのフロントエンドは同じリスタートファイルを読み書きするので,
ステップごとに使い分けることができます.

``"recalc"`` はリスタートファイルを変更しません.
そのため別の周波数で繰り返すことができ, そのあとで ``"restart"`` することもできます.
再計算の精度は保存された反復の精度です.
``step1.def`` だけを実行したあとでは, 収束していない結果が得られます.

プログラムが生成する右辺ベクトル
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

右辺ベクトルをプログラムで生成する場合(``InVec = ""``,
または ``set_rhs_ground`` / ``shiftk_set_rhs_ground``), ベクトルは乱数から計算され,
実行のたびに同じベクトルになるとは限りません.
そのため, このベクトルは他のリスタートファイルとともに ``output/RHSVec.dat0``
に書き出され(``outrestart = .TRUE.``), ``calctype = "restart"``
はこれを読み込んで, 保存された計算のベクトルで反復を続けます.
ファイルの形式は ``InVec`` のファイルと同じです
(:ref:`vec` . 同じビット列が読み戻されるよう17桁で書かれます.
MPIではプロセスごとに ``output/RHSVec.dat1`` ...).
このファイルがない場合, リスタートはエラー(コード4)で停止します.
バージョン2.0.0が書いたリスタートファイルは,
生成されたベクトルでのリスタートには使えません.

.. note::

   ``maxloops`` はLOBPCG法の反復の最大数でもあります.
   小さな ``maxloops`` で計算を中断した場合(上の ``step1.def`` のように),
   そのベクトルは収束した基底状態ではありません.
   リスタートは保存されたそのベクトルで矛盾なく続けられ,
   結果はそのベクトルのGreen関数になります.
   (バージョン3.0.0より前は, リスタート時に新しい ``maxloops``
   でベクトルを計算し直していたため, 何のメッセージもなく,
   どちらのベクトルのものでもない結果になっていました.)

Pythonモジュール
----------------

.. code-block:: python

   import numpy as np
   import shiftk       # python/ (インストール後は PREFIX/share/komega/python)を PYTHONPATH に追加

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
       収束しなかった計算はエラーにはなりません.
       反復を行わない ``mode="recalc"`` では ``converged`` は ``None`` です.
   * - ``ham_prod(vec)``
     - 積 :math:`{\hat H}{\boldsymbol v}`.
   * - ``energy_range()``
     - ``(emin, emax, residual, converged)`` : 最小・最大固有値(LOBPCG),
       その残差ノルムの大きい方, それが ``set_cg`` の閾値より小さいかどうか.
   * - ``info()``, ``get_rhs()``, ``get_z()``
     - 次元, 手法, パラメーター. ベクトルおよび入力ファイルの周波数のコピー.
   * - ``kpm(z, nmom=200, kernel="none", ...)``
     - 多項式展開法によるGreen関数. 区間は上記のとおり検査されます
       (``RuntimeError`` / ``ValueError``).
       ``emin`` と ``emax`` を与えて ``check=False`` とすると検査を省きます.
   * - ``ss(center, radius, nq=32, nmom=8, tol=1e-12)``
     - 櫻井-杉浦法による円内の固有値.

ライブラリのエラーは ``shiftk.ShiftKError`` を送出します.
その属性 ``code`` は :ref:`shiftkapi` のエラーコードです.
``finalize()`` のあと, ライブラリは再び使えます.

.. _shiftkc:

Cからライブラリを呼び出す
-------------------------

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

   $ cc -O2 -IPREFIX/include -c shiftk_green.c
   $ gfortran -fopenmp -o shiftk_green shiftk_green.o \
       -LPREFIX/lib -lshiftk -lkomega -llapack -lblas -lm
   $ LD_LIBRARY_PATH=PREFIX/lib:$LD_LIBRARY_PATH ./shiftk_green
   # dimension 64, BiCG, 43 iterations
   ...
   max |G - G_direct| = 2.943e-11

``PREFIX/lib`` がシステムのディレクトリでない場合は, 上のように実行時に ``LD_LIBRARY_PATH``
に含める(または ``-Wl,-rpath,PREFIX/lib`` をつけてリンクする)必要があります.
``PREFIX/share/komega/example/c`` の ``Makefile`` は両方の手順を行います.
このディレクトリを書き込み可能な場所にコピーして
``make KOMEGA=PREFIX BLAS_LIBS=... LAPACK_LIBS=... run_shiftk`` としてください
(``run_shiftk`` の代わりに ``shiftk_green`` とするとビルドのみ).
ライブラリのビルドディレクトリでの ``make check`` も, このサンプルをビルドして実行します.
ヘッダーはC++からもインクルードできます.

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
反復が収束したとき ``status[1]`` は0で, ``status[0]`` の絶対値が反復回数です.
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
* 多項式展開法と櫻井-杉浦法のオプションには, 呼び出している
  :math:`K\omega` ライブラリのルーチンの制限があります.
  積はPythonを通して1回ずつ呼び出されます.
