.. _shiftkrestart:

ShiftK: リスタートと再計算の例
------------------------------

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

インストールされた :math:`K\omega` を使う場合は(``install_dir`` はインストール先の絶対パスを表します),
サンプルをコピーして, インストールされたフロントエンドを使います.

.. code-block:: bash

   $ cp -r install_dir/share/komega/sample/restart . ; cd restart
   $ python3 install_dir/share/komega/python/shiftk.py step1.def     # または install_dir/bin/ShiftK.out step1.def
   $ python3 install_dir/share/komega/python/shiftk.py step2.def
   $ python3 install_dir/share/komega/python/shiftk.py step3.def

2番目のステップのあとの ``output/dynamicalG.dat`` は,
中断しない計算(``calctype = "normal"``, ``maxloops = 120``)のものと同じになり,
3番目のステップのあとは新しいグリッドでのGreen関数が入ります.
2つのフロントエンドは同じリスタートファイルを読み書きするので,
ステップごとに使い分けることができます.

``"recalc"`` はリスタートファイルを変更しません.
そのため別の周波数で繰り返すことができ, そのあとで ``"restart"`` することもできます.
再計算の精度は保存された反復の精度です.
``step1.def`` だけを実行したあとでは, 収束していない結果が得られます.

``"restart"`` の ``maxloops`` は保存された反復も含めた回数です.
``step2.def`` は全部で120回, つまり ``step1.def`` の5回のあと115回までの反復を許します.
すでに収束した計算の ``"restart"`` (``step2.def`` をもう一度実行した場合)と,
``maxloops`` が保存された反復回数以下の ``"restart"`` は, 反復を行いません.
保存された反復の結果を出力し, リスタートファイルは変更しません.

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

