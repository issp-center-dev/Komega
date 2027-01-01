.. _shiftkpython:

PythonからShiftKを使う (shiftk.py)
----------------------------------

必要なもの: Python 3, NumPy, および共有ライブラリとしてビルドされた :math:`K\omega`
(``configure`` のデフォルト).

.. code-block:: bash

   $ cd app/sample/chain_complex
   $ python3 ../../../python/shiftk.py namelist.def

インストール済みの :math:`K\omega` を使う場合は次のようにします
(``install_dir`` はインストール先の絶対パスを表します).

.. code-block:: bash

   $ cp -r install_dir/share/komega/sample/chain_complex . ; cd chain_complex
   $ python3 install_dir/share/komega/python/shiftk.py namelist.def

``ShiftK.out`` の入力ファイル(:ref:`fileformat`)を読み込み, ``ShiftK.out namelist.def`` と同じメッセージを出力し,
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

カーネル多項式法(KPM)によるGreen関数
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   $ python3 ../../../python/shiftk.py namelist.def --method kpm --nmom 400

     KPM : 400 moments in [-2.103499, 1.891581], kernel none
     output/dynamicalG_kpm.dat, output/kpm_moments.dat are written.

ハミルトニアン, 右辺ベクトル, 周波数は入力ファイルのものを使います.
Chebyshevモーメント
:math:`\mu_n = \langle i | T_n({\tilde H}) | i \rangle` を
高々 ``nmom`` 回のハミルトニアン-ベクトル積で計算し,
そこからすべての周波数でのGreen関数を求めます
(:math:`K\omega` ライブラリの ``komega_kpm_*`` . :ref:`kpm` を参照).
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

櫻井・杉浦法による固有値
~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   $ python3 ../../../python/shiftk.py namelist.def --method ss --center -0.1 --radius 0.45

     Sakurai-Sugiura : 2 eigenvalue(s) in |z - (-0.100000)| < 0.450000 (rank 6)
            -0.3229837217   -5.342e-16   weight   2.016652e-01
             0.1466617401   -5.615e-16   weight   1.889223e-01
     output/ss_eig.dat is written.

円 :math:`|z - {\tt center}| = {\tt radius}` 上の ``nq`` 個の点でのGreen関数を
Shifted COCG/BiCG法で計算し(全点を1つのクリロフ部分空間で),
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
  (:ref:`ss` の ``komega_ss_eig`` の注意を参照).
  小さな円を使ってください.
  表示されるランクが ``nmom`` に達した場合は警告が出力されます.
  線形方程式が収束しなかった場合の終了ステータスは3です
  (この場合も ``output/ss_eig.dat`` は出力され, 2行目に ``NOT converged`` と書かれます.
  この固有値は使わないでください).

