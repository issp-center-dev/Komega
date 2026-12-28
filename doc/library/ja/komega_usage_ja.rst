.. _usage:

使用方法
========

各ライブラリともユーザーはライブラリ名および型を指定し,

-  初期設定 (:ref:`init`)

-  アップデート (:ref:`update`)

-  (オプション) 再計算用の情報を取り出す. (:ref:`getcoef`, :ref:`getvec`)

-  終了関数 (:ref:`finalize`)

の手順で関数を使用することで, 計算が実施される. なお,
リスタートを行う場合には

-  前回の計算で残した再計算用の情報を用いた初期設定(:ref:`restart`)

-  アップデート (:ref:`update`)

-  (オプション) 更なる再計算用の情報を取り出す. (:ref:`getcoef`, :ref:`getvec`)

-  終了関数 (:ref:`finalize`)

の手順で実行する.

.. warning::

   :math:`K\omega` はスレッドセーフ **ではない** ので,
   これらのルーチンは必ずOpenMPのパラレルリージョンの外から
   呼ばなければならない.
   もしもパラレルリージョンの内側で :math:`K\omega` を呼び出したい
   (それぞれのスレッドで異なる問題を解きたい)場合には,
   ``configure`` のオプション ``--enable-threadsafe`` を利用する
   (:ref:`configoption` 参照). ただしこのモードは試験的なものである.

fortran から呼び出すときには

.. code-block:: fortran

   USE komega_cg_r ! 実ベクトルに対する共役勾配法
   USE komega_cg_c ! 複素ベクトルに対する共役勾配法
   USE komega_cocg ! 共線直交共役勾配法
   USE komega_bicg ! 双共役勾配法

のようにモジュールを呼び出す(すべてのモジュールを呼び出す必要はなく,
行う計算の種類に対応するものだけでよい). 

C/C++で書かれたプログラムから呼び出すときには、

.. code-block:: c

    #include komega.h
    
のようにヘッダーファイルを読み込む。
また、スカラー引数はすべてポインタとして渡す。

またMPI/ハイブリッド並列のときにライブラリに渡すコミュニケーター変数を, 
次のようにC/C++のものからfortranのものに変換する。

.. code-block:: c

   comm_f = MPI_Comm_c2f(comm_c);

各ルーチンの説明
----------------

.. _init:

\*_init
~~~~~~~

ライブラリ内部変数の割り付けおよび初期化を行う.
シフト線形方程式を解く前に, 一番初めに実行する.

構文

   Fortran

   .. code-block:: fortran

      CALL komega_cg_r_init(ndim, nl, nz, x, z, itermax, threshold, comm)
      CALL komega_cg_c_init(ndim, nl, nz, x, z, itermax, threshold, comm)
      CALL komega_cocg_init(ndim, nl, nz, x, z, itermax, threshold, comm)
      CALL komega_bicg_init(ndim, nl, nz, x, z, itermax, threshold, comm)

   C/C++

   .. code-block:: c

      komega_cg_r_init(&ndim, &nl, &nz, x, z, &itermax, &threshold, &comm);
      komega_cg_c_init(&ndim, &nl, &nz, x, z, &itermax, &threshold, &comm);
      komega_cocg_init(&ndim, &nl, &nz, x, z, &itermax, &threshold, &comm);
      komega_bicg_init(&ndim, &nl, &nz, x, z, &itermax, &threshold, &comm);

パラメーター

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: ndim
   ..

      線形方程式の次元.
      以降のサブルーチンのパラメーターの次元で現れる ``ndim`` は
      これと同じものになる.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nl
   ..

      射影された解ベクトルの次元.
      以降のサブルーチンのパラメーターの次元で現れる ``nl`` は
      これと同じものになる.

   .. code-block:: fortran
                
      INTEGER,INTENT(IN) :: nz
   ..

      シフト点の数.
      以降のサブルーチンのパラメーターの次元で現れる ``nz`` は
      これと同じものになる.

   .. code-block:: fortran

      REAL(8),INTENT(OUT) :: x(nl*nz) ! ("CG_R_init", "cg_c_init" の場合)
      COMPLEX(8),INTENT(OUT) :: x(nl*nz) ! (それ以外)
   ..

      解ベクトル. ``0`` ベクトルが返される.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: z(nz) ! ("CG_R_init", "cg_c_init" の場合)
      COMPLEX(8),INTENT(IN) :: z(nz) ! (それ以外)
   ..

      シフト点.
         
   .. code-block:: fortran
                   
      INTEGER,INTENT(IN) :: itermax
   ..

      リスタート用配列の割り付けのための最大反復回数.
      これを ``0`` にした場合にはリスタート用配列を割りつけない
      (したがって後述のリスタート用変数の出力を行えない)

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: threshold
   ..

      収束判定用しきい値.
      シード方程式の残差ベクトルの2-ノルムがこの値を下回った時に収束したと判定する.

   .. code-block:: fortran
                   
      INTEGER,INTENT(IN),OPTIONAL :: comm
   ..

      オプショナル引数. 
      MPIのコミニュケーター( ``MPI_COMM_WORLD`` など)を入れる.
      :math:`K\omega` を内部でMPI/Hybrid並列するときのみ入力する.
      C言語では使用しないときには ``NULL`` を入れる.

.. _restart:
   
\*_restart
~~~~~~~~~~

リスタートを行う場合に :ref:`init` の代わりに用いる.
ライブラリ内部変数の割り付けおよび初期化を行う.
シフト線形方程式を解く前に, 一番初めに実行する.

構文

   Fortran

   .. code-block:: fortran
                   
      CALL komega_cg_r_restart(ndim, nl, nz, x, z, itermax, threshold, status, &
      &                 iter_old, v2, v12, alpha_save, beta_save, z_seed, r_l_save, comm)
      CALL komega_cg_c_restart(ndim, nl, nz, x, z, itermax, threshold, status, &
      &                 iter_old, v2, v12, alpha_save, beta_save, z_seed, r_l_save, comm)
      CALL komega_cocg_restart(ndim, nl, nz, x, z, itermax, threshold, status, &
      &                 iter_old, v2, v12, alpha_save, beta_save, z_seed, r_l_save, comm)
      CALL komega_bicg_restart(ndim, nl, nz, x, z, itermax, threshold, status, &
      &                 iter_old, v2, v12, v4, v14, alpha_save, beta_save, &
      &                 z_seed, r_l_save, comm)

   C/C++

   .. code-block:: c

      komega_cg_r_restart(&ndim, &nl, &nz, x, z, &itermax, &threshold, status, &
      &                 &iter_old, v2, v12, alpha_save, beta_save, &z_seed, r_l_save, &comm);
      komega_cg_c_restart(&ndim, &nl, &nz, x, z, &itermax, &threshold, status, &
      &                 &iter_old, v2, v12, alpha_save, beta_save, &z_seed, r_l_save, &comm);
      komega_cocg_restart(&ndim, &nl, &nz, x, z, &itermax, &threshold, status, &
      &                 &iter_old, v2, v12, alpha_save, beta_save, &z_seed, r_l_save, &comm);
      komega_bicg_restart(&ndim, &nl, &nz, x, z, &itermax, &threshold, status, &
      &                 &iter_old, v2, v12, v4, v14, alpha_save, beta_save, &
      &                 &z_seed, r_l_save, &comm);

パラメーター

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: ndim
      INTEGER,INTENT(IN) :: nl
      INTEGER,INTENT(IN) :: nz
      REAL(8),INTENT(OUT) :: x(nl*nz)
      REAL(8),INTENT(IN) :: z(nz) ! ("CG_R_restart", "cg_c_restart" の場合)
      COMPLEX(8),INTENT(IN) :: z(nz) ! (それ以外)
      INTEGER,INTENT(IN) :: itermax
      REAL(8),INTENT(IN) :: threshold
      INTEGER,INTENT(IN),OPTIONAL :: comm
   ..
   
      :ref:`init` と同様.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status(3)
   ..
   
      エラーコードを返す.

      第一成分( ``status(1)``)
      
         反復を止めるべき場合
         (解が収束した場合, ``itermax`` に達した場合, 計算が破綻した場合, NaN/Infが現れた場合)
         には現在の総反復回数にマイナスが付いた値が返される.
         それ以外の場合には現在の総反復回数(マイナスが付かない)が返される.
         ``status(1)`` が正の値の時のみ反復を続行できる.
         それ以外の場合は反復を進めても有意な結果は得られない.

      第二成分( ``status(2)``)
   
         ``itermax`` を有限にして, かつ ``itermax`` 回の反復で
         収束に達しなかった場合には ``1`` が返される.
         :math:`\pi_{\rm seed}` が0になった場合には ``3`` が返される.
         保存されたデータにNaNもしくはInfが含まれる場合, またはその再計算中に現れた場合には ``5`` が返される.
         それ以外の場合には ``0`` が返される.
         (:ref:`update` の ``2`` と ``4`` は, 保存された係数を再計算するだけのこのルーチンからは返されない.)
         ``itermax`` が正で ``iter_old`` より小さい場合, 反復回数の上限は ``iter_old`` とみなされる.
         すなわち, 収束していなければ ``1`` が返される(``5`` に該当する場合を除く).

      第三成分( ``status(3)``)
      
         シード点のindexが返される.

   .. code-block:: fortran
                   
      INTEGER,INTENT(IN) :: iter_old
   ..
   
      先行する計算での反復回数.

   .. code-block:: fortran

      REAL(8),INTENT(INOUT) :: v2(ndim) ! ("CG_R_restart" の場合)
      COMPLEX(8),INTENT(INOUT) :: v2(ndim) ! (それ以外)
   ..
   
      先行する計算での最後の残差ベクトル.

   .. code-block:: fortran

      REAL(8),INTENT(INOUT) :: v12(ndim) ! ("CG_R_restart" の場合)
      COMPLEX(8),INTENT(INOUT) :: v12(ndim) ! (それ以外)
   ..

      先行する計算での最後から2番目の残差ベクトル.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: alpha_save(iter_old) ! ("CG_R_restart", "cg_c_restart"の場合)
      COMPLEX(8),INTENT(IN) :: alpha_save(iter_old) ! (それ以外)
   ..                   

      先行する計算での各反復での(Bi)CG法のパラメーター :math:`\alpha`.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: beta_save(iter_old) ! ("CG_R_restart", "cg_c_restart"の場合)
      COMPLEX(8),INTENT(IN) :: beta_save(iter_old) ! (それ以外)
   ..                   

      先行する計算での各反復での(Bi)CG法のパラメーター :math:`\beta`.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: z_seed ! ("CG_R_restart", "cg_c_restart"の場合)
      COMPLEX(8),INTENT(IN) :: z_seed ! (それ以外)
   ..                   

      先行する計算でのシードシフト.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: r_l_save(nl,iter_old) ! ("CG_R_restart"の場合)
      COMPLEX(8),INTENT(IN) :: r_l_save(nl,iter_old) ! (それ以外)
   ..                   

      先行する計算での各反復での射影された残差ベクトル.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v4(ndim) ! BiCG only
   ..
   
      ``BiCG_restart`` の場合のみ使用.
      先行する計算での最後の影の残差ベクトル.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v14(ndim) ! BiCG only
   ..

      ``BiCG_restart`` の場合のみ使用.
      先行する計算での最後から2番目の影の残差ベクトル.

   BiCGでは4本の残差ベクトルを係数とともに保存する. restart時の
   v12, v14 は getvec が返す前ステップの残差であり, 行列積ではない.
   restartのルーチン自体は保存された反復を再生するだけなので,
   新たなシフトが未収束の場合もある. status と残差推定値を確認すること.
   ``status(1)`` が正の場合(:ref:`init` と同様に反復回数の上限なし・リスタート用データの保存なしを意味する
   ``itermax=0`` の場合を含む)は, :ref:`update` で反復を続行できる.

.. _update:
      
\*_update
~~~~~~~~~

ループ内で行列ベクトル積と交互に呼ばれて解を更新する.

構文

   Fortran

   .. code-block:: fortran

      CALL komega_cg_r_update(v12, v2, x, r_l, status)
      CALL komega_cg_c_update(v12, v2, x, r_l, status)
      CALL komega_cocg_update(v12, v2, x, r_l, status)
      CALL komega_bicg_update(v12, v2, v14, v4, x, r_l, status)

   C/C++

   .. code-block:: c

      komega_cg_r_update(v12, v2, x, r_l, status);
      komega_cg_c_update(v12, v2, x, r_l, status);
      komega_cocg_update(v12, v2, x, r_l, status);
      komega_bicg_update(v12, v2, v14, v4, x, r_l, status);

   パラメーター

   .. code-block:: fortran

      REAL(8),INTENT(INOUT) :: v12(ndim) ! ("CG_R_update" の場合)
      COMPLEX(8),INTENT(INOUT) :: v12(ndim) ! (それ以外)
   ..

      入力は残差ベクトル( ``v2``)と行列の積. 出力は,
      更新された残差ベクトルの2-ノルムが,
      先頭の要素に格納される(これは収束の具合を表示して調べる時などに用いる).

   .. code-block:: fortran

      REAL(8),INTENT(INOUT) :: v2(ndim) ! ("CG_R_update" の場合)
      COMPLEX(8),INTENT(INOUT) :: v2(ndim) ! (それ以外)
   ..
   
      入力は残差ベクトル.
      出力は更新された残差ベクトル.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v14(ndim) ! BiCG only
   ..

      BiCGの入力では随伴行列との積 :math:`H^\dagger v_4` を格納する
      (シフト項は含めない). 出力時には上書きされる. エルミート行列の場合のみ
      :math:`Hv_4` と等しい.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v4(ndim) ! BiCG only
   ..

      入力は影の残差ベクトル.
      出力は更新された影の残差ベクトル.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status(3)
   ..
   
      エラーコードを返す.

      第一成分( ``status(1)``)
      
         反復を止めるべき場合
         (解が収束した場合, ``itermax`` に達した場合, 計算が破綻した場合, NaN/Infが現れた場合)
         には現在の総反復回数にマイナスが付いた値が返される.
         それ以外の場合には現在の総反復回数(マイナスが付かない)が返される.
         ``status(1)`` が正の値の時のみ反復を続行できる.
         それ以外の場合は反復を進めても有意な結果は得られない.

      第二成分( ``status(2)``)
      
         :ref:`init` ルーチンで, ``itermax`` を有限にして,
         かつ ``itermax`` 回の反復で
         収束に達しなかった場合には ``1`` が返される.
         :math:`\alpha` が発散した場合には ``2`` が返される.
         :math:`\pi_{\rm seed}` が0になった場合には ``3`` が返される.
         ``COCG_update`` もしくは ``BiCG_update`` で,
         残差ベクトルと影の残差ベクトルが直交した場合には ``4`` が返される.
         NaNもしくはInfが現れた場合(ユーザーが与えたベクトルに含まれる場合など)には ``5`` が返される.
         解の更新より前に検出された場合, ``x`` は前の反復での値を保つ.
         それ以外の場合には ``0`` が返される.

      第三成分( ``status(3)``)
      
         シード点のindexが返される.
         特定のシフト点で破綻やNaN/Infが見つかって反復が止まった場合には,
         そのシフト点のindexが返される.

.. _getcoef:
         
\*_getcoef
~~~~~~~~~~

後でリスタートをするときに必要な係数を取得する.
このルーチンを呼び出すためには,
:ref:`init` ルーチンで ``itermax`` を ``0`` 以外の値にしておく必要がある.
     
また, このルーチンで使われる総反復回数 (``iter_old``) は :ref:`update` の出力 ``status``
を用いて次のように計算される.

.. code-block:: fortran

   iter_old = ABS(status(1))

構文

   Fortran

   .. code-block:: fortran

       CALL komega_cg_r_getcoef(alpha_save, beta_save, z_seed, r_l_save)
       CALL komega_cg_c_getcoef(alpha_save, beta_save, z_seed, r_l_save)
       CALL komega_cocg_getcoef(alpha_save, beta_save, z_seed, r_l_save)
       CALL komega_bicg_getcoef(alpha_save, beta_save, z_seed, r_l_save)

   C/C++

   .. code-block:: c

       komega_cg_r_getcoef(alpha_save, beta_save, &z_seed, r_l_save);
       komega_cg_c_getcoef(alpha_save, beta_save, &z_seed, r_l_save);
       komega_cocg_getcoef(alpha_save, beta_save, &z_seed, r_l_save);
       komega_bicg_getcoef(alpha_save, beta_save, &z_seed, r_l_save);

パラメーター

   .. code-block:: fortran

      REAL(8),INTENT(OUT) :: alpha_save(iter_old) ! ("CG_R_restart", "cg_c_restart"の場合)
      COMPLEX(8),INTENT(OUT) :: alpha_save(iter_old) ! (それ以外)
   ..
   
      各反復での(Bi)CG法のパラメーター :math:`\alpha`.

   .. code-block:: fortran

      REAL(8),INTENT(OUT) :: beta_save(iter_old) ! ("CG_R_restart", "cg_c_restart"の場合)
      COMPLEX(8),INTENT(OUT) :: beta_save(iter_old) ! (それ以外)
   ..                   

      各反復での(Bi)CG法のパラメーター :math:`\beta`.

   .. code-block:: fortran

      REAL(8),INTENT(OUT) :: z_seed ! ("CG_R_restart", "cg_c_restart"の場合)
      COMPLEX(8),INTENT(OUT) :: z_seed ! (それ以外)
   ..                   

      シードシフト.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: r_l_save(nl,iter_old) ! ("CG_R_restart"の場合)
      COMPLEX(8),INTENT(IN) :: r_l_save(nl,iter_old) ! (それ以外)
   ..                   

      各反復での射影された残差ベクトル.

.. _getvec:
      
\*_getvec
~~~~~~~~~

後でリスタートをするときに必要な残差ベクトルを取得する.
このルーチンを呼び出すためには,
:ref:`init` ルーチンで ``itermax`` を ``0`` 以外の値にしておく必要がある.

構文

   Fortran

   .. code-block:: fortran

       CALL komega_cg_r_getvec(r_old)
       CALL komega_cg_c_getvec(r_old)
       CALL komega_cocg_getvec(r_old)
       CALL komega_bicg_getvec(r_old, r_tilde_old)

   C/C++

   .. code-block:: c

       komega_cg_r_getvec(r_old);
       komega_cg_c_getvec(r_old);
       komega_cocg_getvec(r_old);
       komega_bicg_getvec(r_old, r_tilde_old);

パラメーター

   .. code-block:: fortran

      REAL(8),INTENT(OUT) :: r_old(ndim) ! ("CG_R_getvec" の場合)
      COMPLEX(8),INTENT(OUT) :: r_old(ndim) ! (それ以外)
   ..

      先行する計算での最後から2番目の残差ベクトル.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: r_tilde_old(ndim)
   ..

      ``BiCG_getvec`` の場合のみ使用.
      先行する計算での最後から2番目の影の残差ベクトル.

\*_getresidual
~~~~~~~~~~~~~~

各シフト点での残差ベクトルの2-ノルムを取得する. 
このルーチンは :ref:`init` と :ref:`finalize` の間の
任意の場所で呼び出すことが出来る. また,
いつ何回呼び出しても最終的な計算結果には影響を与えない.

構文

   Fortran

   .. code-block:: fortran

       CALL komega_cg_r_getresidual(res)
       CALL komega_cg_c_getresidual(res)
       CALL komega_cocg_getresidual(res)
       CALL komega_bicg_getresidual(res)

   C/C++

   .. code-block:: c

       komega_cg_r_getresidual(res);
       komega_cg_c_getresidual(res);
       komega_cocg_getresidual(res);
       komega_bicg_getresidual(res);

パラメーター

   .. code-block:: fortran

      REAL(8),INTENT(OUT) :: res(nz)
   ..

      各シフト点での残差ベクトルの2-ノルム.
      収束したシフト点の解はそれ以降更新されないので,
      収束した反復での値を返す
      (リスタートで再生した反復の途中で十分に収束していた場合は0).

komega_bicg_getdiag
~~~~~~~~~~~~~~~~~~~

直前の ``komega_bicg_update`` の呼び出しで計算されたスカラー量を取得する
(Shifted BiCG法のみ).
計算の破綻 (``status(2)`` = 2, 3, 4) やNaN/Inf (``status(2)`` = 5) が
どこで起きたかを調べるためのルーチンである.
通信を行わないので, :ref:`init` と :ref:`finalize` の間であれば
どのプロセスでも任意の場所で呼び出すことができる.
計算結果には影響を与えない.

構文

   Fortran

   .. code-block:: fortran

       CALL komega_bicg_getdiag(stage, iter, seed, values)

   C/C++

   .. code-block:: c

       komega_bicg_getdiag(&stage, &iter, &seed, values);

パラメーター

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: stage
   ..

      updateがどこまで進んだかを表す.
      ``0``: まだupdateが呼ばれていない. ``2``: :math:`\rho` を計算した. ``3``: :math:`\beta`.
      ``5``: :math:`\alpha` の分母. ``6``: :math:`\alpha`.
      ``7``: 射影された残差 ``r_l`` およびシフト方程式の漸化式を検査中.
      ``8``: 検査を通過した. ``9``: リスタート用のデータを保存し, ``x`` を更新した.
      ``10``: 残差ベクトルを更新した. ``11``: シード切り替え. ``13``: 残差のノルムを計算した.
      ``15``: updateが完了した.
      破綻やNaN/Infでupdateが止まった場合は, 最後に到達した段階が返される.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: iter, seed
   ..

      そのupdateの反復回数と, シード点のインデックス.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: values(14)
   ..

      (要素数は ``komega.h`` の ``KOMEGA_BICG_DIAG_VALUE_COUNT`` である.)
      ``values(1)``, ``values(2)``: 影の残差ベクトルと残差ベクトルの内積
      (:math:`\rho`) の, このプロセスでの値と全プロセスで和をとった値.
      ``values(3)``: :math:`\beta`.
      ``values(4)``, ``values(5)``: 影の残差ベクトルと, 残差ベクトルに
      :math:`(z_{\rm seed} - H)` を掛けたものとの内積の, このプロセスでの値と和をとった値.
      ``values(6)``: :math:`\alpha` の分母.
      ``values(7)``, ``values(8)``: 前回および今回の :math:`\alpha`.
      ``values(9)``, ``values(10)``: 更新後の残差ベクトルおよび影の残差ベクトルの,
      このプロセスでの最初の要素.
      ``values(11)``, ``values(12)``: 残差ベクトルのノルムの2乗の, このプロセスでの値と和をとった値.
      ``values(13)``, ``values(14)``: :math:`z_{\rm seed}` と :math:`\pi_{\rm seed}`.
      updateが止まるまでに計算されなかった要素は0である.

.. _finalize:
      
\*_finalize
~~~~~~~~~~~

ライブラリ内部で割りつけた配列のメモリを解放する.

構文

   Fortran

   .. code-block:: fortran

       CALL komega_cg_r_finalize()
       CALL komega_cg_c_finalize()
       CALL komega_cocg_finalize()
       CALL komega_bicg_finalize()

   C/C++

   .. code-block:: c

       komega_cg_r_finalize();
       komega_cg_c_finalize();
       komega_cocg_finalize();
       komega_bicg_finalize();

Shifted BiCGライブラリを使用したソースコードの例
------------------------------------------------

以下, 代表的な例としてShifted BiCGライブラリの場合の使用方法を記載する.

.. code-block:: fortran

   PROGRAM my_prog
     !
     USE komega_bicg, ONLY : komega_bicg_init, komega_bicg_restart, &
     &                       komega_bicg_update, komega_bicg_getcoef, &
     &                       komega_bicg_getvec, komega_bicg_finalize
     USE solve_cc_routines, ONLY : input_size, input_restart, &
     &                             projection, &
     &                             hamiltonian_prod, generate_system, &
     &                             output_restart, output_result
     !
     IMPLICIT NONE
     !
     INTEGER,SAVE :: &
     & ndim,    & ! Size of Hilvert space
     & nz,      & ! Number of frequencies
     & nl,      & ! Number of Left vector
     & itermax, & ! Max. number of iteraction
     & iter_old   ! Number of iteraction of previous run
     !
     REAL(8),SAVE :: &
     & threshold ! Convergence Threshold
     !
     COMPLEX(8),SAVE :: &
     & z_seed ! Seed frequency
     !
     COMPLEX(8),ALLOCATABLE,SAVE :: &
     & z(:)         ! (nz): Frequency
     !
     COMPLEX(8),ALLOCATABLE,SAVE :: &
     & ham(:,:), &
     & rhs(:), &
     & v12(:), v2(:), & ! (ndim): Working vector
     & v14(:), v4(:), & ! (ndim): Working vector
     & r_l(:), & ! (nl) : Projeccted residual vector 
     & x(:,:) ! (nl,nz) : Projected result 
     !
     ! Variables for Restart
     !
     COMPLEX(8),ALLOCATABLE,SAVE :: &
     & alpha(:), beta(:) ! (iter_old) 
     !
     COMPLEX(8),ALLOCATABLE,SAVE :: &
     & r_l_save(:,:) ! (nl,iter_old) Projected residual vectors
     !
     ! Variables for Restart
     !
     INTEGER :: &
     & iter,    & ! Counter for Iteration
     & status(3)
     !
     LOGICAL :: &
     & restart_in, & ! If .TRUE., sestart from the previous result
     & restart_out   ! If .TRUE., save datas for the next run
     !
     ! Input Size of vectors, numerical conditions
     !
     CALL input_size(ndim,nl,nz)
     CALL input_condition(itermax,threshold,restart_in,restart_out)
     !
     ALLOCATE(v12(ndim), v2(ndim), v14(ndim), v4(ndim), r_l(nl), &
     &        x(nl,nz), z(nz), ham(ndim,ndim), rhs(ndim))
     !
     CALL generate_system(ndim, ham, rhs, z)
     !
     WRITE(*,*)
     WRITE(*,*) "#####  CG Initialization  #####"
     WRITE(*,*)
     !
     IF(restart_in) THEN
       !
       CALL input_restart(iter_old, zseed, alpha, beta, r_l_save)
       !
       IF(restart_out) THEN
          CALL komega_bicg_restart( &
          &    ndim, nl, nz, x, z, itermax, threshold, &
          &    status, iter_old, v2, v12, v4, v14, alpha, &
          &    beta, z_seed, r_l_save)
       ELSE
          CALL komega_bicg_restart( &
          &    ndim, nl, nz, x, z, 0, threshold, &
          &    status, iter_old, v2, v12, v4, v14, alpha, &
          &    beta, z_seed, r_l_save)
       END IF
       !
       ! These vectors were saved in BiCG routine
       !
       DEALLOCATE(alpha, beta, r_l_save)
       !
       IF(status(1) /= 0) GOTO 10
       !
     ELSE
        !
        ! Generate Right Hand Side Vector
        !
        v2(1:ndim) = rhs(1:ndim)
        v4(1:ndim) = v2(1:ndim)
        !
        IF(restart_out) THEN
           CALL komega_bicg_init(ndim, nl, nz, x, z, itermax, threshold)
        ELSE
           CALL komega_bicg_init(ndim, nl, nz, x, z, 0, threshold)
        END IF
        !
     END IF
     !
     ! BiCG Loop
     !
     WRITE(*,*)
     WRITE(*,*) "#####  CG Iteration  #####"
     WRITE(*,*)
     !
     DO iter = 1, itermax
        !
        ! Projection of Residual vector into the space
        ! spaned by left vectors
        !
        r_l(1:nl) = projection(v2(1:nl))
        !
        ! Matrix-vector product
        !
        CALL hamiltonian_prod(Ham, v2, v12)
        ! This example assumes Hermitian Ham. For general Ham,
        ! replace the next call by the adjoint product H^dagger*v4.
        CALL hamiltonian_prod(Ham, v4, v14)
        !
        ! Update result x with BiCG
        !
        CALL komega_bicg_update(v12, v2, v14, v4, x, r_l, status)
        !
        WRITE(*,'(a,i,a,3i,a,e15.5)') "lopp : ", iter, &
        &                             ", status : ", status(1:3), &
        &                             ", Res. : ", DBLE(v12(1))
        IF(status(1) < 0) EXIT
        !
     END DO
     !
     IF(status(2) == 0) THEN
        WRITE(*,*) "  Converged in iteration ", ABS(status(1))
     ELSE IF(status(2) == 1) THEN
        WRITE(*,*) "  Not Converged in iteration ", ABS(status(1))
     ELSE IF(status(2) == 2) THEN
        WRITE(*,*) "  Alpha becomes infinity", ABS(status(1))
     ELSE IF(status(2) == 3) THEN
        WRITE(*,*) "  Pi_seed becomes zero", ABS(status(1))
     ELSE IF(status(2) == 4) THEN
     WRITE(*,*) "  Residual & Shadow residual are orthogonal", &
     &          ABS(status(1))
     END IF
     !
     ! Total number of iteration
     !
     iter_old = ABS(status(1))
     !
     ! Get these vectors for restart in the Next run
     !
     IF(restart_out) THEN
        !
        ALLOCATE(alpha(iter_old), beta(iter_old), r_l_save(nl,iter_old))
        !
        CALL komega_bicg_getcoef(alpha, beta, z_seed, r_l_save)
        CALL komega_bicg_getvec(v12,v14)
        !
        CALL output_restart(iter_old, z_seed, alpha, beta, &
        &                   r_l_save, v12, v14)
        !
        DEALLOCATE(alpha, beta, r_l_save)
        !     
     END IF
     !
   10 CONTINUE
     !
     ! Deallocate all intrinsic vectors
     !
     CALL komega_bicg_finalize()
     !
     ! Output to a file
     !
     CALL output_result(nl, nz, z, x, r_l)
     !
     DEALLOCATE(v12, v2, v14, v4, r_l, x, z)
     !
     WRITE(*,*)
     WRITE(*,*) "#####  Done  #####"
     WRITE(*,*)
     !
   END PROGRAM my_prog


.. _cwrapper:

C/C++向けの補助ヘッダ (komega_wrap.h)
-------------------------------------

``komega_wrap.h`` は, C/C++のプログラムからShifted BiCGライブラリを使うための
ヘッダのみの補助層である.
上記のルーチンを呼び出す ``static inline`` 関数だけからなるので, 追加でリンクするライブラリはない.
:ref:`init` (もしくは :ref:`restart`), :ref:`update`,
:ref:`getcoef`, :ref:`getvec`, :ref:`finalize` の一連の呼び出しを行い,
行列ベクトル積はユーザーがコールバック関数として与える.

.. code-block:: c

   #include <mpi.h>          /* MPIプログラムの場合のみ. komega_wrap.h より前に置く */
   #include "komega_wrap.h"

   /* out = H v および out = H^dagger v (シフトを含まない積) */
   void my_matvec(const double _Complex *v, double _Complex *out, void *ctx);
   void my_matvec_dagger(const double _Complex *v, double _Complex *out, void *ctx);
   /* r_l[i] = <l_i|v>, i = 0, ..., nl-1 */
   void my_project(const double _Complex *v, double _Complex *r_l, void *ctx);

   komega_bicg_problem p = {0};
   komega_bicg_state state = {0};   /* リスタート用データ. 省略可能 */
   int code, iter;

   p.ndim = ndim;                   /* long. intの範囲に収まるか検査される */
   p.nl = nl;
   p.nz = nz;
   p.z = z;
   p.itermax = itermax;
   p.threshold = threshold;
   p.matvec = my_matvec;
   p.matvec_dagger = my_matvec_dagger;
   p.project = my_project;          /* NULL: 先頭のnl成分 */
   p.ctx = &my_data;                /* コールバックに渡される */
   komega_bicg_set_comm(&p, MPI_COMM_WORLD);   /* MPIプログラムの場合のみ */

   code = komega_bicg_solve(&p, rhs, x, &state, residual, &iter);
   if (code != KOMEGA_CONVERGED)
     printf("%s\n", komega_status_message(code));

   /* 同じ計算を最大 p.itermax 回の反復だけ続ける */
   code = komega_bicg_solve(&p, NULL, x, &state, residual, &iter);

   /* 行列ベクトル積なしで別のシフト点での解を求める */
   p.nz = nz_new;
   p.z = z_new;
   code = komega_bicg_recalc(&p, &state, x_new, residual_new);

   komega_bicg_state_free(&state);

-  引数: ``z`` は ``double _Complex[nz]``, ``rhs`` は ``double _Complex[ndim]``,
   ``x`` は ``double _Complex[nl * nz]``, ``residual`` は ``double[nz]``
   (各シフト点での残差ベクトルの2-ノルム)である.
   ``komega_bicg_solve`` は射影された解を
   ``x[i + nl * k]`` (``i``: 成分, ``k``: シフト点)に返す.
   ``state``, ``residual``, ``iter`` は不要であれば ``NULL`` としてよい
   (``komega_bicg_recalc`` の ``residual`` も同様).

-  ``state`` が ``NULL`` もしくは空(``= {0}`` で初期化した直後, あるいは ``komega_bicg_state_free`` の後)の場合,
   ``komega_bicg_solve`` は ``rhs`` から新しい計算を始める.
   ``state`` に前回の呼び出しのデータが入っている場合はその計算を続行する.
   このとき ``rhs`` は使われず, ``ndim``, ``nl`` および射影は保存された計算と同じでなければならない.
   ``x`` は保存されたデータから計算し直され, その後に反復が続けられる.
   ``p.itermax`` (1以上)は1回の呼び出しでの反復回数であり,
   ``iter`` には以前の呼び出しの分も含めた総反復回数が返される.
   同じ ``state`` を別の問題に使う前, およびデータが不要になったときには
   ``komega_bicg_state_free`` を呼び出すこと.

-  ``komega_bicg_recalc`` が使うのは問題の記述のうち ``ndim``, ``nl``, ``nz``, ``z``, ``threshold``
   とコミュニケーターであり, コールバックと ``itermax`` は使われない.

-  インターフェースにはC99の型 ``double _Complex`` を用いている.
   C++ではこの型はコンパイラの拡張である(GCCおよびClangでは使える).
   ``std::complex<double>`` の配列は同じメモリ配置なので,
   ``reinterpret_cast<double _Complex *>`` で渡すことができる.

-  戻り値は次のいずれかである.
   ``komega_status_message`` で対応するメッセージが得られる.

   .. list-table::
      :header-rows: 1

      * - 名前
        - 値
        - 意味
      * - ``KOMEGA_CONVERGED``
        - 0
        - 収束した.
      * - ``KOMEGA_ITERMAX``
        - 1
        - ``itermax`` 回の反復で収束しなかった.
      * - ``KOMEGA_ALPHA_DIVERGED``
        - 2
        - 破綻: :math:`\alpha` が発散した.
      * - ``KOMEGA_PI_SEED_ZERO``
        - 3
        - 破綻: :math:`\pi_{\rm seed}` が0になった.
      * - ``KOMEGA_SHADOW_ORTHOGONAL``
        - 4
        - 破綻: 残差ベクトルと影の残差ベクトルが直交した.
      * - ``KOMEGA_NONFINITE``
        - 5
        - NaNもしくはInfが現れた.
      * - ``KOMEGA_ERR_ARG``
        - -1
        - 引数が不正である(``ndim`` が ``INT_MAX`` を超えるなど). ライブラリは呼び出されない.
      * - ``KOMEGA_ERR_NOMEM``
        - -2
        - メモリの確保に失敗した.

-  戻り値が ``KOMEGA_CONVERGED`` もしくは ``KOMEGA_ITERMAX`` のとき,
   ``nl`` によらずリスタート用のデータが ``komega_bicg_state`` に保存される.
   そのメンバーは ``iter``, ``z_seed``, ``alpha[iter]``, ``beta[iter]``,
   ``r_l[nl*iter]``, ``v2[ndim]``, ``v12[ndim]``, ``v4[ndim]``, ``v14[ndim]`` である.
   ``ndim`` と ``nl`` もメンバーである.
   ファイルに保存する場合は ``ndim``, ``nl``, ``iter``, ``z_seed`` と各配列の内容を書き出す.
   読み込む場合は, ``= {0}`` で初期化した ``state`` に対して
   ``komega_bicg_state_alloc(&state, ndim, nl, iter)`` を呼び出し
   (成功すると ``KOMEGA_CONVERGED`` を返し, ``ndim``, ``nl``, ``iter`` を設定する),
   その後 ``state.z_seed`` を設定して各配列に値を入れる.

-  ``komega_bicg_recalc`` は保存された反復を延長できない.
   それらで収束しないシフト点がある場合は ``KOMEGA_ITERMAX`` を返す.

-  MPIプログラムでは, ``ndim`` はローカルな次元であり,
   コールバックはベクトルのローカルな部分に作用する.
   射影のコールバック(``NULL`` にはできない)は全プロセスで集約した値を返さなければならない.
   関数は全プロセスで同時に呼び出すこと.
   1つのプロセスだけで引数の不正やメモリ確保の失敗が起きた場合にも, 全プロセスにそれが報告され
   (``KOMEGA_ERR_ARG`` / ``KOMEGA_ERR_NOMEM``), どのプロセスもソルバーには入らない.
   これには ``komega_wrap.h`` より前に ``<mpi.h>`` がインクルードされている必要がある.

-  本ライブラリの計算は(4種類の解法のどれであっても)同時に1つしか実行できない
   (ライブラリが4種類の解法で共有される大域変数に状態を保持しているため).
   また, コールバックの中から本ライブラリのルーチンを呼んではならない.

.. _ss:

櫻井・杉浦法 (libkomega_ss)
---------------------------

以下の2つのルーチンは, 複素平面上の円の内部にある :math:`{\hat H}` の固有値とその重みを,
シフト線形方程式ソルバーの射影された解から計算する( :ref:`ssalgorithm` 参照).
これらは別のライブラリ ``libkomega_ss`` に入っており,
``libkomega`` に加えてリンクする必要がある(``-lkomega_ss -lkomega``).
また, LAPACKを必要とする.
Fortranのモジュール名は ``komega_ss`` であり, C/C++用のプロトタイプは ``komega.h`` にある.
これらのルーチンは内部状態を持たず, 通信も行わないので, いつでも呼び出すことができる.
MPIプログラムではどのプロセスで呼んでもよい
(入力 ``g`` は全プロセスで和をとった射影でなければならない).

手順は次の通りである.

#. ``komega_ss_points`` で円周上の求積点 ``z(1:nq)`` を得る.
#. ``komega_bicg_*`` もしくは ``komega_cocg_*`` で, すべての求積点について
   :math:`(z_j - {\hat H}) {\boldsymbol x}_j = {\boldsymbol v}_b` を同時に解く
   (``nz = nq`` とし, シフト点を ``z`` とする).
   射影は ``r_l(a)`` :math:`= {\boldsymbol u}_a^\dagger {\boldsymbol r}` (``a = 1, ..., nl``) とする.
   ブロック版 (``nl > 1``) では, これを右辺ベクトル
   :math:`{\boldsymbol v}_1, \ldots, {\boldsymbol v}_{nl}` のそれぞれについて行う.
   射影された解 ``x(1:nl,1:nq)`` が ``g(1:nl,b,1:nq)`` である.
#. ``komega_ss_eig`` を呼び出す.

komega_ss_points
~~~~~~~~~~~~~~~~

構文

   Fortran

   .. code-block:: fortran

       CALL komega_ss_points(nq, center, radius, z)

   C/C++

   .. code-block:: c

       komega_ss_points(&nq, &center, &radius, z);

パラメーター

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nq
   ..

      求積点の数. 固有値が円周から十分離れていれば16 - 32程度,
      円周の近くに多くの固有値がある場合はより多く(たとえば64 - 128)とる.
      点を増やしてもソルバーの1反復あたりの行列ベクトル積の回数は増えない
      (:ref:`tutorialss` を参照).

   .. code-block:: fortran

      COMPLEX(8),INTENT(IN) :: center
      REAL(8),INTENT(IN) :: radius
   ..

      円の中心 :math:`\gamma` と半径 :math:`\rho`.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: z(nq)
   ..

      求積点
      :math:`z_j = \gamma + \rho \exp[2 \pi i (j - 1/2) / n_q]`.

komega_ss_eig
~~~~~~~~~~~~~

構文

   Fortran

   .. code-block:: fortran

       CALL komega_ss_eig(nq, nl, center, radius, g, nmom, tol, neig, eig, weight, status)

   C/C++

   .. code-block:: c

       komega_ss_eig(&nq, &nl, &center, &radius, g, &nmom, &tol, &neig, eig, weight, status);

パラメーター

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nq
      COMPLEX(8),INTENT(IN) :: center
      REAL(8),INTENT(IN) :: radius
   ..

      ``komega_ss_points`` に与えたものと同じ値.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nl
   ..

      射影ベクトルおよび右辺ベクトルの数.
      ``1`` が通常の方法である. ``nl > 1`` (ブロック版)では,
      ``nl`` 重までの縮退した固有値を分離できる.

   .. code-block:: fortran

      COMPLEX(8),INTENT(IN) :: g(nl,nl,nq)
   ..

      ``g(a,b,j)`` :math:`= {\boldsymbol u}_a^\dagger (z_j - {\hat H})^{-1} {\boldsymbol v}_b`.
      C/C++ (添字は0から)ではこの要素は ``g[a + nl*(b + nl*j)]`` であり,
      後述の ``weight(a,b,i)`` は ``weight[a + nl*(b + nl*i)]`` である.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nmom
   ..

      (ブロック)モーメントの数. Hankel行列の次元は ``nl*nmom`` であり,
      これは円の内部およびその近くにある固有値の数より大きくなければならない.
      ``2*nmom`` は ``nq`` を超えてはならない.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: tol
   ..

      Hankel行列の特異値のうち, 最大のものの ``tol`` 倍以下のものは捨てられる
      (:math:`0 \le` ``tol`` :math:`< 1`. 例: ``1d-12``).
      Hankel行列は, ``g(a,b,:)`` に :math:`2^{p_a + q_b}` を掛けたものから作られる.
      整数 :math:`p_a`, :math:`q_b` は, 0でない要素の大きさが1程度になるように選ばれる
      (:math:`|g_{ab}|` を ``g(a,b,:)`` の最大の要素として,
      :math:`(\log_2 |g_{ab}| + p_a + q_b)^2` の和を最小にするものを整数に丸める).
      これにより, 結果は :math:`{\boldsymbol u}_a`, :math:`{\boldsymbol v}_b` の長さによらない.
      また ``tol`` の値によらず,
      ``nl*nmom`` :math:`\times` ``(2*nmom+2)`` :math:`\times \varepsilon \times g_{\rm max}`
      以下の特異値も捨てられる(:math:`\varepsilon`: 計算機イプシロン,
      :math:`g_{\rm max}`: スケールした ``g`` の最大の要素).
      これはモーメントの丸め誤差の水準であり, ``tol = 0`` はこの水準を意味する.
      すべてのモーメントがこの水準を下回る場合(たとえば ``g`` が定数の場合),
      ランクと ``neig`` は0になる.
      円の外側にあっても無視できない固有値(「注意」を参照)は, ランクに数えられる.
      留数が, スケールした ``g`` の他の要素に対してこの水準を下回る極は検出できない.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: neig
   ..

      円の内部に見つかった固有値の数.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: eig(nl*nmom)
   ..

      固有値(最初の ``neig`` 要素). 実部の昇順に並ぶ.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: weight(nl,nl,nl*nmom)
   ..

      ``weight(a,b,i)`` は ``g(a,b)`` の ``eig(i)`` における留数である.
      :math:`{\hat H}` がエルミートの場合には, 固有ベクトル :math:`\phi_i` を用いて
      :math:`\langle {\boldsymbol u}_a | \phi_i \rangle \langle \phi_i | {\boldsymbol v}_b \rangle`
      となる.
      縮退した固有値は分離できた数だけ現れ(``nl = 1`` では1回),
      それらの重みは和のみが意味を持つ.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status(2)
   ..

      ``status(1)``: 成功した場合は ``0``, 引数が不正な場合は ``1``,
      LAPACKが失敗した場合や結果がオーバーフローした場合は ``2``, 入力にNaNもしくはInfが含まれる場合は ``3``.
      ``status(1)`` が0でない場合, ``neig`` は0である.

      ``status(2)``: Hankel行列の数値的なランク.
      これが ``nl*nmom`` に等しい場合はHankel行列が小さすぎる可能性があるので,
      ``nmom`` (もしくは ``nl``)を増やすこと.

注意

-  円の外側にあり, スケールした距離が
   :math:`|\xi| = |\lambda - \gamma| / \rho > 1` である固有値も,
   :math:`1 / (1 + \xi^{n_q})` 倍されてモーメントに寄与する.
   そのため, 円に近い固有値は ``nl*nmom`` 個の次元の一部を消費する
   (それらも計算された上で捨てられる).
   円周が固有値の近くを通らないように円を選ぶこと.
-  固有ベクトルは計算されない.
-  精度は ``g`` の精度で決まるので, ソルバーの収束判定の閾値は小さくとること.
-  ``nmom`` や ``nq`` が小さすぎることを知らせるエラーコードはない.
   ``status(2)`` が ``nl*nmom`` に等しい場合は結果を信用してはならない.
   別の ``nmom``, ``nq`` で得た固有値と比べること.
   :ref:`tutorialss` に実例がある.
-  **円の内側の固有値の数が増えると精度が低下することがあり, それを知らせるものはない.**
   以下の数値は, 厳密に与えたモデル

   .. math::

      g_{ab}(z) = \sum_i \frac{a^{(i)}_a a^{(i)*}_b}{z - \lambda_i}

   について, 中心0, 半径1の円で ``nq`` = 128, ``nmom`` = 32, ``tol`` = :math:`10^{-12}` として測定したものである.
   :math:`\lambda_i` は実数で, -0.8から0.8まで等間隔に並べた.
   ``nl`` = 1 では重みはすべて1, ``nl`` > 1 では :math:`{\boldsymbol a}^{(i)}` の成分を
   独立な分散1の複素正規乱数とし, 5組の中央値を示す.
   表は固有値の最大誤差(半径を単位とする)を, 1チャンネルあたりの固有値の数(固有値の数を ``nl`` で割ったもの)
   に対して示したものである.
   これらはこのモデルでの測定値であり, 他の問題に対する上界ではない.

   .. csv-table::
      :header: "1チャンネルあたりの固有値の数", "``nl`` = 1", "``nl`` = 2", "``nl`` = 3", "``nl`` = 4"

      2, 4e-16, 1e-15, 1e-15, 4e-15
      4, 8e-15, 2e-13, 1e-12, 2e-13
      6, 1e-12, 2e-11, 5e-11, 8e-11
      8, 1e-10, 5e-09, 5e-09, 2e-08
      10, 2e-08, 6e-07, 2e-06, 4e-06

   これらの計算では:

   -  1チャンネルあたりの固有値が1つ増えるごとに, 誤差はおよそ1桁大きくなった;
   -  重みの相対誤差は固有値の誤差の1倍から40倍であった;
   -  ``status(1)`` は0で, ランク ``status(2)`` は固有値の数に等しく, ``nl*nmom`` より小さかった;
   -  (``nq``, ``nmom``) = (32, 8), (64, 16), (64, 32), (128, 64), (256, 64)
      (このうち ``nl*nmom`` が固有値の数より大きいもの)でも, 中央値は4倍以内の違いであった.
      ただし ``nmom`` = 64 では, ``nl`` = 4 の最後の行の固有値40個のうち1個が,
      5組中2組で得られなかった(ランク39, 誤差4e-02).

   ``nl`` = 1 では固有値12個で3e-06であり, 14個および16個の場合はそれぞれ13個, 14個しか得られなかった
   (誤差6e-02, 7e-02).
   固有値8個, ``nl`` = 1 の場合(表の1e-10)の条件を変えると:

   -  固有値を :math:`-s` から :math:`s` に並べた場合: :math:`s` = 0.6で4e-09, 0.4で1e-06, 0.2で3e-02;
   -  重みを :math:`10^{-d u_i}` (:math:`u_i` は[0, 1]の一様乱数.
      最初の重みは1, 最後の重みは :math:`10^{-d}`)とした場合(5組の中央値):
      :math:`d` = 2, 4, 6, 8 に対して4e-10, 3e-08, 2e-06, 2e-01;
   -  位置を乱数とした場合([-0.85, 0.85]の一様乱数で, 間隔が0.3 / (固有値の数)以上のもの):
      20組の中央値が2e-08, 最悪の組が1e-06 (固有値10個では9e-07と2e-02);
   -  パラメーターを変えた場合: ``nq`` = 32から512, ``nmom`` = 9から128, ``tol`` = 0から :math:`10^{-8}`
      で, 誤差は3e-11から5e-10の間であった.
      すなわち ``nq`` や ``nmom`` を増やしても ``tol`` を変えても精度は回復しなかった.
      ただしこれらのパラメーターは, 前述の注意の通り求積の誤差とランクを決めるものである;
   -  円の外側の1.05から3の位置に固有値を1個から4個(重み1)加えた場合: 1e-10から4e-10
      (内側の固有値から十分離れており, ``nq`` = 128, ``nmom`` = 32 でそれらのための枠が足りている場合).

   したがって, ステータスが0であること, ランクが ``nl*nmom`` より小さいこと,
   異なる ``nmom``, ``nq`` の結果が一致すること(前項)のいずれによっても, この精度低下が分からないことがある.
   これらの実験で有効であった対策は次の通りである:

   -  円の内側の固有値を少なくし, かつそれらが円全体に広がるようにする
      (大きな円1つの代わりに小さな円をいくつか使う);
   -  チャンネルを増やす. ただしそれらのベクトルが独立である場合に限る.
      1つの円に24個の固有値がある場合の誤差は, ``nl`` = 1 で5e-02 (得られた固有値は16個),
      ``nl`` = 2 で4e-02, ``nl`` = 3 で5e-09, ``nl`` = 4 で8e-11であった(表と同じ中央値).
      同じベクトルや比例するベクトルを2つ目のチャンネルとしても何も変わらなかった
      (固有値8個で1e-10. 独立な乱数ベクトルでは2e-13).
      複数の右辺ベクトルは :ref:`block` でまとめて解くことができる;
   -  確認として, 中心と半径を変えた別の円から同じ固有値を求める.
      上記のモデル(``nl`` = 1 で固有値4個から12個, ``nl`` = 2から4で8個から40個)について,
      中心0.07, 半径1.05の円(``nq``, ``nmom`` は同じ)で試し,
      得られた各固有値を2つ目の円の最も近い固有値と対応させた.
      真の誤差が :math:`10^{-13}` より大きい固有値1289個のうち91 %では,
      同じ固有値の2つの推定値の差は真の誤差の1/10から10倍の範囲にあった.
      4 %では真の誤差が差の10倍より大きく, 最大で9e+03倍であった.
      これは目安であり, 上界ではない.
      重みの差による確認はこれより弱い(90 %で真の誤差の1/10から10倍の範囲にあったが,
      真の誤差が最大で2e+07倍大きい例があった).

   考えられる理由は :ref:`ssalgorithm` で述べる.

.. _kpm:

カーネル多項式法
----------------

以下のルーチンは, エルミート行列 :math:`{\hat H}` のチェビシェフモーメント

.. math::

   \mu_n^{(a)} = \langle {\boldsymbol l}_a | T_n({\tilde H}) | {\boldsymbol r} \rangle ,
   \qquad {\tilde H} = \frac{{\hat H} - b}{a}

を計算し, それからスペクトル関数
:math:`\langle {\boldsymbol l}_a | \delta(E - {\hat H}) | {\boldsymbol r} \rangle`
およびグリーン関数
:math:`\langle {\boldsymbol l}_a | (z - {\hat H})^{-1} | {\boldsymbol r} \rangle` を再構成する
( :ref:`kpmalgorithm` 参照).
これらは ``libkomega`` に入っており, BLASのみを必要とする.
Fortranのモジュール名は ``komega_kpm`` であり, C/C++用のプロトタイプは ``komega.h`` にある.

エネルギーは

.. math::

   a = \frac{(E_{\rm max} - E_{\rm min}) (1 + \epsilon)}{2}, \qquad
   b = \frac{E_{\rm max} + E_{\rm min}}{2}

によりスケールされる.
``emin``, ``emax``, ``margin`` (:math:`\epsilon \ge 0`)はユーザーが与える.
:math:`{\hat H}` **のすべての固有値が** ``[emin, emax]`` **に入っていなければならない**.
安全な範囲は, たとえばGershgorinの円から,
もしくはLanczos法の両端のRitz値を十分に広げることで得られる
(Ritz値そのものはスペクトルの内側にある).
厳密である必要はないが, エネルギー分解能は :math:`a` に比例する.
ライブラリがこの範囲を検証することはできない(この節の最後の「注意」を参照).

``komega_kpm_init``, ``komega_kpm_update``, ``komega_kpm_finalize`` は,
ソルバーと同様にリバースコミュニケーションでモーメントを計算する.
これらの内部状態はソルバーのものとは独立であり,
ソルバーの使用中(その ``*_init`` と ``*_finalize`` の間)にも使うことができる.
ただし, 同時に計算できるモーメントは1組だけである
(ライブラリを ``--enable-threadsafe`` でビルドした場合はスレッドごとに1組).
``komega_kpm_dos`` と ``komega_kpm_green`` は内部状態を持たず, 通信も行わない.
モーメントを保存しておけば, 後から任意のエネルギー, 任意のカーネルで使うことができる.

ベクトルは ``COMPLEX(8)`` である. 実対称行列の場合も複素ベクトルを用いる.

MPIプログラムでは, ``komega_kpm_init``, ``komega_kpm_update``, ``komega_kpm_finalize``
は集団的(collective)なルーチンである. ソルバーの場合と同様に,
コミュニケーターのすべてのプロセスが同じ順序で呼び出さなければならない.
異なる順序で呼び出すプロセスがあっても, ライブラリはそれを検出しない
(たとえば1つのプロセスだけが ``komega_kpm_finalize`` を呼んだ後に ``komega_kpm_update`` を呼ぶと,
そのプロセスは ``status(2) = 4`` で戻るが, 他のプロセスは和の計算の中でそのプロセスを待ち続ける).

手順は次の通りである.

.. code-block:: fortran

   v2(1:ndim) = r(1:ndim)                 ! 右辺ベクトル
   CALL komega_kpm_init(ndim, nl, nmom, emin, emax, margin, idouble, v2, status)
   IF(status(1) < 0) STOP "invalid argument"
   DO
      v_l(1:nl) = [ projection of v2 ]     ! idouble = 1 では不要
      v12(1:ndim) = [ H v2 ]               ! idouble = 0 の最後の呼び出しでは不要
      CALL komega_kpm_update(v12, v2, v_l, mu, status)
      IF(status(1) < 0) EXIT
   END DO
   CALL komega_kpm_finalize()
   IF(status(2) /= 0) STOP "failed"
   CALL komega_kpm_dos(nl, nmom, mu, emin, emax, margin, kernel, kparam, ne, e, dos, istat)

komega_kpm_init
~~~~~~~~~~~~~~~

構文

   Fortran

   .. code-block:: fortran

       CALL komega_kpm_init(ndim, nl, nmom, emin, emax, margin, idouble, v2, status)
       CALL komega_kpm_init(ndim, nl, nmom, emin, emax, margin, idouble, v2, status, comm)

   C/C++

   .. code-block:: c

       komega_kpm_init(&ndim, &nl, &nmom, &emin, &emax, &margin, &idouble, v2, status, &comm);

パラメーター

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: ndim
   ..

      ベクトルの次元(MPIプログラムではそのプロセスが持つ次元). ``ndim >= 0``.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nl
   ..

      ベクトル :math:`{\boldsymbol l}_a` の数. ``nl >= 1``.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nmom
   ..

      モーメントの数(:math:`n = 0, \ldots,` ``nmom-1``). ``nmom >= 1``.
      エネルギー分解能は ``1/nmom`` に比例する(``komega_kpm_dos`` を参照).

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: emin, emax, margin
   ..

      すべての固有値を含む区間と, 相対的な余裕 :math:`\epsilon` (例: ``0.01``).
      後者は, 再構成が特異になるスケール後の区間の両端から固有値を離すためのものである.
      ``emin < emax``, ``margin >= 0``.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: idouble
   ..

      ``0``: ``komega_kpm_update`` の1回の呼び出しでモーメントを1つ得る
      (呼び出しは ``nmom`` 回, 行列ベクトル積は ``nmom-1`` 回).

      ``1``: :math:`{\boldsymbol l} = {\boldsymbol r}` の場合のみ
      (``nl`` は1, ``nmom`` は偶数でなければならない).
      チェビシェフベクトルの内積から, 1回の呼び出しでモーメントを2つ得る
      (呼び出しと行列ベクトル積は ``nmom/2`` 回). ``v_l`` は使われない.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v2(ndim)
   ..

      入力: 右辺ベクトル :math:`{\boldsymbol r}`.
      出力: :math:`{\boldsymbol r} / 2^k`. ここで :math:`k` は
      :math:`{\boldsymbol r}` の最大の要素
      (全プロセスにわたる, 実部および虚部の絶対値の最大値)の2進指数であり,
      最大の要素は :math:`[1/2, 1)` に入る.
      呼び出し側が最初の積 :math:`{\hat H}` ``v2`` を計算する前に, ここでベクトルを規格化する.
      指数は保持され, ``mu`` に格納されるモーメントは :math:`{\boldsymbol r}` そのものに対するものである.

      保証されること: ライブラリが計算するベクトルのノルムの2乗と内積は,
      :math:`{\boldsymbol r}` の全体のスケールのためにオーバーフローもアンダーフローもしない.
      また, このスケーリング自体は厳密であり, :math:`{\boldsymbol r}` の要素が丸められたり失われたりすることはない.
      後者のために, 割り算によって0でない最小の要素が最小の正規化数
      (:math:`2.2 \times 10^{-308}`)の :math:`2^{53}` 倍を下回る場合は, より小さい :math:`k \ge 0` を用いる.
      これが起こるのは, 最大の要素が1を超え, かつ要素の大きさがおよそ290桁以上にわたる場合だけである.
      このとき最大の要素は1より大きくなる.
      要素の大きさの幅が広すぎてノルムの2乗がオーバーフローする場合は,
      ``komega_kpm_update`` が最初の呼び出しで ``status(2) = 3`` を返し, モーメントは格納されない.

      保証されないこと: 呼び出し側が計算する積 :math:`{\hat H}` ``v2`` および射影 ``v_l`` については, 何も保証されない.
      行列の要素, ベクトル :math:`{\boldsymbol l}_a` の要素, もしくは返された ``v2`` の要素の大きさが
      数百桁にわたって異なる場合, これらはオーバーフローしたり, アンダーフローによって小さな項を失ったりすることがある.
      後者をライブラリが検出することはできない.
      返されたベクトルをそのまま ``komega_kpm_update`` の最初の呼び出しに渡すこと.
      このルーチンが失敗した場合は変更されない.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status(3)
   ..

      ``status(1)``: 成功した場合は ``0``, 失敗した場合は ``-1``.

      ``status(2)``: 成功した場合は ``0``, 引数が不正な場合,
      もしくは ``nl``, ``nmom``, ``emin``, ``emax``, ``margin``, ``idouble`` のいずれかが全プロセスで同じでない場合は ``1``,
      ``v2`` にNaNもしくはInfがある場合は ``3``,
      ``komega_kpm_finalize`` を呼ばずに ``komega_kpm_init`` を再度呼んだ場合は ``4``
      (このとき進行中の計算は影響を受けない).
      これらはいずれも全プロセスをまとめて判定される.
      いずれかのプロセスで該当すれば, すべてのプロセスが同じ値を返し, どのプロセスも初期化されない.

      ``status(3)``: ``0``.

   .. code-block:: fortran

      INTEGER,INTENT(IN),OPTIONAL :: comm
   ..

      オプショナル引数. 内積の和をとるMPIコミュニケーター.
      ソルバーと同様である(C/C++ではFortranのハンドルへのポインター. MPIを使わない場合は ``NULL``).
      プロセスごとに異なってよいのは ``ndim`` とベクトルのローカルな部分だけである.
      ``nl``, ``nmom``, ``emin``, ``emax``, ``margin``, ``idouble`` は全プロセスで同じでなければならない
      (そうでなければ全プロセスで ``status(2) = 1``).
      コミュニケーターも同じでなければならないが, これは検査できない.

komega_kpm_update
~~~~~~~~~~~~~~~~~

構文

   Fortran

   .. code-block:: fortran

       CALL komega_kpm_update(v12, v2, v_l, mu, status)

   C/C++

   .. code-block:: c

       komega_kpm_update(v12, v2, v_l, mu, status);

パラメーター

   .. code-block:: fortran

      COMPLEX(8),INTENT(IN) :: v12(ndim)
   ..

      :math:`{\hat H}` と ``v2`` の積.
      ``idouble = 0`` の最後の呼び出し(最後のモーメントを格納する呼び出し)では参照されないので,
      この積は省略できる.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v2(ndim)
   ..

      入力: 最初の呼び出しでは ``komega_kpm_init`` が返したベクトル.
      2回目以降は前回の呼び出しで返されたベクトル.
      出力: 次に :math:`{\hat H}` を掛けるベクトル.
      これらのベクトルは :math:`{\boldsymbol r} / 2^k` のチェビシェフベクトルである
      (``komega_kpm_init`` を参照).

   .. code-block:: fortran

      COMPLEX(8),INTENT(IN) :: v_l(nl)
   ..

      入力時の ``v2`` そのものに対する ``v_l(a)`` :math:`= {\boldsymbol l}_a^\dagger` ``v2``
      (MPIプログラムでは全プロセスで和をとったもの).
      :math:`2^k` はライブラリが掛ける.
      ``idouble = 1`` では参照されない.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: mu(nl,nmom)
   ..

      モーメント. ``mu(a,n+1)`` :math:`= \mu_n^{(a)}`
      (C/C++では ``mu[a + nl*n]``).
      すべての呼び出しに同じ配列を渡すこと.
      1回の呼び出しで1列(``idouble = 1`` では2列)が格納される.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status(3)
   ..

      ``status(1)``: これまでの呼び出しの回数.
      ループを抜けるべきとき(すべてのモーメントが格納されたとき, もしくは失敗したとき)は負の値になる.

      ``status(2)``: 成功した場合は ``0``.
      ``2``: チェビシェフベクトルのノルムが :math:`{\boldsymbol r}` のノルムを超えた.
      すなわち :math:`{\hat H}` が ``[emin, emax]`` の外に固有値を持つ
      (もしくはエルミートでない).
      ``3``: ベクトル, ``v_l``, もしくはモーメントにNaNもしくはInfが現れた
      (モーメントがオーバーフローした場合を含む).
      ``4``: ``komega_kpm_init`` の前, もしくは終了後に呼ばれた
      (各プロセスが個別に判定する. 上記の集団的な呼び出しについての注意を参照).

      ``status(3)``: これまでに ``mu`` に格納されたモーメントの数.
      失敗した場合でも, ``mu`` の最初の ``status(3)`` 列は書き込まれており, 有限の値である
      (それ以外の列は不定である).
      ただし ``status(2) = 2`` の後は, これらを信頼してはならない.
      区間の外の固有値は, ノルムが :math:`{\boldsymbol r}` のノルムを超えるより前に
      モーメントを損なっていることがある(この節の最後の注意を参照).

      MPIプログラムでは, すべてのプロセスが同じ順序でルーチンを呼んでいれば,
      ``status`` はすべてのプロセスで同じ値になる.

komega_kpm_finalize
~~~~~~~~~~~~~~~~~~~

``komega_kpm_init`` が確保した作業用ベクトル(``ndim`` 要素のベクトル1本)を解放する.
失敗の後を含め, いつでも呼ぶことができる.

構文

   Fortran

   .. code-block:: fortran

       CALL komega_kpm_finalize()

   C/C++

   .. code-block:: c

       komega_kpm_finalize();

komega_kpm_dos
~~~~~~~~~~~~~~

構文

   Fortran

   .. code-block:: fortran

       CALL komega_kpm_dos(nl, nmom, mu, emin, emax, margin, kernel, kparam, ne, e, dos, status)

   C/C++

   .. code-block:: c

       komega_kpm_dos(&nl, &nmom, mu, &emin, &emax, &margin, &kernel, &kparam, &ne, e, dos, &status);

パラメーター

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nl, nmom
      COMPLEX(8),INTENT(IN) :: mu(nl,nmom)
   ..

      ``komega_kpm_update`` で計算したモーメント.
      計算時より小さい ``nmom`` を与えてもよい(最初の ``nmom`` 列が使われる).
      その場合, 分解能は低くなる.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: emin, emax, margin
   ..

      ``komega_kpm_init`` に与えた値.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: kernel
      REAL(8),INTENT(IN) :: kparam
   ..

      カーネル, すなわちモーメントを減衰させる因子 :math:`g_n` の種類
      (:math:`N =` ``nmom``).

      ``0``: なし(:math:`g_n = 1`). 打ち切られた級数はピークの周りで振動し, 正とは限らない.

      ``1``: Jacksonカーネル. :math:`{\boldsymbol l} = {\boldsymbol r}` の場合に結果は非負であり,
      各固有値は幅 :math:`\sigma \approx (\pi a / N) \sqrt{1 - x^2}`
      (区間の中央では :math:`\pi a / N`. :math:`x = (E - b) / a`)
      のガウス関数に近いピークとして現れる. ``kparam`` は使われない.

      ``2``: Lorentzカーネル. :math:`\lambda =` ``kparam`` :math:`> 0` (例: ``4``).
      各固有値は半値半幅 :math:`\lambda a \sqrt{1 - x^2} / N` のローレンツ関数に近いピークとして現れる.
      正の有限の :math:`\lambda` はすべて受け付ける.
      :math:`\lambda \to 0` で因子は :math:`g_n = 1 - n / N` (Fejérカーネル)に近づく.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: ne
      REAL(8),INTENT(IN) :: e(ne)
   ..

      エネルギー. ``ne >= 0``.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: dos(nl,ne)
   ..

      ``dos(a,i)`` :math:`\approx \langle {\boldsymbol l}_a | \delta(` ``e(i)`` :math:`- {\hat H}) | {\boldsymbol r} \rangle`
      (C/C++では ``dos[a + nl*i]``).
      :math:`{\boldsymbol l}_a = {\boldsymbol r}` の場合は, 丸め誤差を除いて実数である.
      スケール後の区間 :math:`(b - a, b + a)` の内側にないエネルギーでは ``0`` になる.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status
   ..

      成功した場合は ``0``, 引数が不正な場合は ``1`` (``dos`` は参照されない),
      ``mu``, ``e``, もしくは結果にNaNもしくはInfがある場合(オーバーフロー)は ``3``.

komega_kpm_green
~~~~~~~~~~~~~~~~

構文

   Fortran

   .. code-block:: fortran

       CALL komega_kpm_green(nl, nmom, mu, emin, emax, margin, kernel, kparam, nz, z, g, status)

   C/C++

   .. code-block:: c

       komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &kernel, &kparam, &nz, z, g, &status);

パラメーター

   ``nl``, ``nmom``, ``mu``, ``emin``, ``emax``, ``margin``, ``kernel``, ``kparam``
   は ``komega_kpm_dos`` と同じである.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nz
      COMPLEX(8),INTENT(IN) :: z(nz)
   ..

      複素エネルギー. ``nz >= 0``.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: g(nl,nz)
   ..

      ``g(a,i)`` :math:`\approx \langle {\boldsymbol l}_a | (` ``z(i)`` :math:`- {\hat H})^{-1} | {\boldsymbol r} \rangle`
      (C/C++では ``g[a + nl*i]``).
      区間 ``[emin, emax]`` から離れたところでは級数は等比級数的に収束するので,
      カーネルは不要である(``kernel = 0``).
      スケール後の区間 :math:`(b - a, b + a)` の内側の実数の ``z(i)`` に対しては,
      遅延グリーン関数(:math:`z + i0`)の値が返される.
      複素数の ``z(i)`` に対しては, 虚部がどれほど小さくても, その符号に対応する分枝が選ばれる
      (区間のすぐ下 :math:`{\rm Im}\, z < 0` では先進グリーン関数の値).
      そこでは ``komega_kpm_dos`` と同様にカーネルが必要であり,
      モーメントが実数の場合 :math:`-{\rm Im}\, g / \pi` は ``komega_kpm_dos`` の結果に等しい.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status
   ..

      成功した場合は ``0``, 引数が不正な場合は ``1`` (``g`` は参照されない),
      スケール後の区間の端 :math:`b \pm a` にちょうど一致する点がある場合は ``2``
      (そこでは式が特異になる. その点には ``0`` が格納され, 他の点は計算される.
      この判定は計算された :math:`\zeta = z / a - b / a` について行う.
      すなわち実部が :math:`\pm 1` で, 虚部が0であるか失われた場合である.
      虚部は, 実部より :math:`2^{1074}` 倍以上小さいと失われる),
      ``mu``, ``z``, もしくは結果にNaNもしくはInfがある場合(オーバーフロー)は ``3``.

注意

-  **区間** ``emin``, ``emax`` **の正しさは呼び出し側の責任である.**
   ``komega_kpm_update`` の ``status(2) = 2`` は, 発散を捉えるための経験的な検査にすぎない.
   これは, その呼び出しに渡されたチェビシェフベクトルのノルムの2乗が
   :math:`{\boldsymbol r}` のそれを相対的に :math:`\sqrt{\varepsilon} \approx 1.5 \times 10^{-8}`
   (:math:`\varepsilon`: 計算機イプシロン)以上超えた場合に返される.
   すべての固有値が区間の内側にあれば, これは起こりえない.
   しかし, この検査を通過しても, すべての固有値が区間の内側にあることは保証されない.
   区間の外側の固有値は, その固有ベクトルの :math:`{\boldsymbol r}` における重みが小さくても,
   全体のノルムが :math:`{\boldsymbol r}` のノルムを超える前に,
   高次のモーメントをその重みよりはるかに大きく狂わせることがある.
   ``nmom`` が十分小さければ, そのまま ``status(2) = 0`` で終了する.
   たとえば, スケール後の行列が :math:`{\tilde H} = {\rm diag}(0, 2)`,
   :math:`{\boldsymbol r} = (\sqrt{0.99}, 0.1)` で ``idouble = 1``, ``nmom = 4`` の場合,
   検査される2本のベクトルのノルムの2乗は1と0.04であり, 失敗は報告されない.
   しかし :math:`\mu_3 = 0.01\, T_3(2) = 0.26` となる.
   区間の内側の固有値であれば, この重みでの寄与は0.01を超えない.
   (``nmom = 6`` では3本目のベクトルのノルムの2乗が1.48となり, ``status(2) = 2`` が返される.)
   この場合を誤検出なしに安価に検出する方法は知られていない.
   すべての固有値が区間の内側にあっても, チェビシェフベクトルのノルムはステップごとに増減するからである.
-  この検査のために呼び出しごとに内積を1回計算する(``idouble = 1`` では追加の内積はない).
-  再構成のルーチンの演算量は, エネルギー1点あたり ``nl*nmom`` である.
-  ``komega_kpm_dos`` と ``komega_kpm_green`` は, すべての演算を, 2進指数を別に持つ数で行う.
   個々のモーメント, カーネルの因子, 区間の半幅, :math:`\zeta`, :math:`s`, :math:`w` は
   それぞれ自身の指数を持ち, 積や和のたびに規格化され,
   ``COMPLEX(8)`` への変換は最終結果に対して一度だけ行われる.
   ``komega_kpm_green`` は, すべての ``z`` に対して同じ計算手順
   (:math:`w` についてのHorner法. 最後のモーメントから計算する)を用いる.
   したがって, 個々のモーメント, ``emin``, ``emax``, ``kparam``, ``z`` の大きさによらず,
   途中の値がオーバーフローもアンダーフローもしない.
   結果が ``REAL(8)`` の範囲にあればその値が返され,
   範囲を超える場合は ``status = 3`` となり,
   範囲を下回る場合は非正規化数もしくは0が ``status = 0`` で返される.
   精度は, 複素数の結果の絶対値に対する倍精度演算の精度である.
   和の誤差は, 最大の項の丸め誤差の ``nmom`` 倍程度であり,
   実部と虚部の一方が他方よりおよそ290桁以上小さい場合, 小さい方は桁を失うことがある.
   区間上では, ``- Im g / pi`` と ``komega_kpm_dos`` の結果は異なる方法
   (:math:`w` の冪と :math:`\cos n \theta`)で計算されるので,
   両者はこの精度で一致するが, 最後のビットまでは一致しない.
-  ``idouble = 1`` は :math:`{\hat H}` がエルミートであることを利用している.
   このときモーメントは丸め誤差を除いて実数である.
-  :ref:`tutorialkpm` にプログラムの全体がある.

.. _expm:

クリロフ部分空間法による時間発展 (libkomega_expm)
-------------------------------------------------

以下の2つのルーチンは, エルミート行列 :math:`{\hat H}` と複素数 :math:`c` に対して

.. math::

   {\boldsymbol \psi} \leftarrow \exp(c {\hat H}) {\boldsymbol \psi}

をクリロフ部分空間への射影により計算する( :ref:`expmalgorithm` 参照).
実時間発展では :math:`c = -i \Delta t`, 虚時間発展では :math:`c = -\tau` とする.
これらは別のライブラリ ``libkomega_expm`` に入っており,
``libkomega`` に加えてリンクする必要がある(``-lkomega_expm -lkomega``).
また, LAPACK (``dstev``)を必要とする.
Fortranのモジュール名は ``komega_expm`` であり, C/C++用のプロトタイプは ``komega.h`` にある.

ソルバーと同様に, ライブラリは行列を知らない.
行列ベクトル積 :math:`{\hat H} {\boldsymbol v}` は呼び出し側が計算する(リバースコミュニケーション).

.. code-block:: fortran

   CALL komega_expm_init(ndim, mmax, itermax, coef, tol, psi, v, basis, rwork, iwork, status, est)
   DO WHILE (status(1) > 0)
      ! ここで hv(1:ndim) に H と v(1:ndim) の積を入れる
      CALL komega_expm_update(hv, v, psi, basis, rwork, iwork, status, est)
   END DO
   IF(status(2) /= 0) STOP   ! psiは求める結果ではない. statusを参照

ソルバーと異なり, これらのルーチンは **内部状態を持たない**.
すべての状態は呼び出し側の配列 ``basis``, ``rwork``, ``iwork`` に入っている.
終了処理のルーチンはなく, 時間発展は途中でいつ打ち切ってもよい.
(それぞれ別の配列を使えば)複数の時間発展を交互に進めることも, 別々のスレッドで行うこともでき,
いずれかのソルバーが ``*_init`` と ``*_finalize`` の間にあるときにも使うことができる.
呼び出しの間に ``basis``, ``rwork``, ``iwork`` を変更してはならない.
また行列ベクトル積は, 返された ``v`` そのものから計算しなければならない
(ライブラリはこのベクトルの写しを自分で保持しており, ``v`` を再び読むことはない.
``v`` を変更すると, エラーコードなしに誤った結果になる).

komega_expm_init
~~~~~~~~~~~~~~~~

時間発展を開始する.

構文

   Fortran

   .. code-block:: fortran

       CALL komega_expm_init(ndim, mmax, itermax, coef, tol, psi, v, basis, rwork, iwork, status, est)
       CALL komega_expm_init(ndim, mmax, itermax, coef, tol, psi, v, basis, rwork, iwork, status, est, comm)

   C/C++

   .. code-block:: c

       komega_expm_init(&ndim, &mmax, &itermax, &coef, &tol, psi, v, basis, rwork, iwork, status, est, NULL);
       komega_expm_init(&ndim, &mmax, &itermax, &coef, &tol, psi, v, basis, rwork, iwork, status, est, &comm);

パラメーター

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: ndim
   ..

      ベクトルの次元(MPIプログラムではこのプロセスが持つ分). 0でもよい.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: mmax
   ..

      クリロフ部分空間の最大次元. 2以上.
      これによりメモリ量が決まる(``basis`` に ``mmax`` 本のベクトル).
      典型的な値は10 - 40である. 大きくするとサブステップを長くとれるので,
      1つのサブステップで全区間を進めてしまう場合を除き, 行列ベクトル積の総数は減る.
      行列ベクトル積以外の演算量はサブステップあたり ``ndim*mmax**2`` に比例して増える
      (完全な直交化を行うため).

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: itermax
   ..

      行列ベクトル積 :math:`{\hat H} {\boldsymbol v}` の最大回数. 1以上.

   .. code-block:: fortran

      COMPLEX(8),INTENT(IN) :: coef
   ..

      指数関数の肩の係数 :math:`c`. 任意の有限な複素数.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: tol
   ..

      全区間の誤差の見積もりに対する許容値(正の有限な数). 結果のノルムに対する相対値である.
      何を見積もり, 何を見積もっていないかは ``est`` と :ref:`expmalgorithm` を参照.

   .. code-block:: fortran

      COMPLEX(8),INTENT(IN) :: psi(ndim)
   ..

      初期ベクトル. 規格化されている必要はない.
      このルーチンはこれを変更しない.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: v(ndim)
   ..

      ``status(1) > 0`` のとき, :math:`{\hat H}` を掛けるべきベクトル.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: basis(ndim*mmax)
      REAL(8),INTENT(OUT) :: rwork(2*mmax+16)
      INTEGER,INTENT(OUT) :: iwork(16)
   ..

      作業配列. 時間発展の状態を保持する.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status(3)
      REAL(8),INTENT(OUT) :: est(2)
   ..

      ``komega_expm_update`` のものと同じ. このルーチンの後では

      - ``status(1) = 1``: 行列ベクトル積を計算して ``komega_expm_update`` を呼ぶ.
      - ``status(1) = 0``: 行うことがない. ``status(2)`` は,
        初期ベクトルが零ベクトルであるか ``coef`` が0のとき0 (``psi`` がそのまま結果である),
        引数が不正のとき2 (``ndim < 0``, ``mmax < 2``, ``mmax > (HUGE(1)-16)/2``, ``itermax < 1``,
        ``tol`` が正でないか有限でない, ``coef`` が有限でない.
        コミュニケーターを与えた場合は, ``mmax``, ``itermax``, ``tol``, ``coef`` が全プロセスで同じでないときも),
        ``psi`` にNaNもしくはInfが含まれるとき5となる.

   .. code-block:: fortran

      INTEGER,INTENT(IN),OPTIONAL :: comm
   ..

      ベクトルが分散されているMPIコミュニケーター(MPI版でのみ).
      ベクトル全体がこのプロセスにある場合は省略する(Cでは ``NULL``).
      コミュニケーターを与えた場合は, 全プロセスがこの2つのルーチンを,
      同じコミュニケーターと同じ ``mmax``, ``itermax``, ``coef``, ``tol`` で揃って呼ばなければならない
      (プロセスごとに異なってよいのは ``ndim`` のみ).
      このとき ``status`` と ``est`` は全プロセスで同じ値になる.
      不正な引数やNaNなどが一部のプロセスでのみ見つかった場合も,
      同じでなければならない引数がプロセス間で異なる場合も同様である(後者は全プロセスで ``status(2) = 2``).
      ライブラリが検査できないのはコミュニケーターそのものである.
      一部のプロセスでのみ与える, もしくは異なるものを与えるのは呼び出し側の誤りであり,
      プロセスが互いを待ち続けることがある.

komega_expm_update
~~~~~~~~~~~~~~~~~~

行列ベクトル積を1つ受け取り, 次に掛けるべきベクトルを返すか, 停止する.

構文

   Fortran

   .. code-block:: fortran

       CALL komega_expm_update(hv, v, psi, basis, rwork, iwork, status, est)

   C/C++

   .. code-block:: c

       komega_expm_update(hv, v, psi, basis, rwork, iwork, status, est);

パラメーター

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: hv(ndim)
   ..

      :math:`{\hat H}` と ``v`` の積. 上書きされる(作業配列として使われる).

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: v(ndim)
   ..

      ``status(1) > 0`` のとき, 次に :math:`{\hat H}` を掛けるべきベクトル.
      それ以外のときの内容には意味がない.
      入力としては参照されない. このルーチンは ``v`` の内容を保存せず,
      行列ベクトル積を計算した後は呼び出し側が自由に使ってよい.
      ただし, 受け取ってから積 ``hv`` を計算するまでの間に変更してはならない.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: psi(ndim)
   ..

      入力としては参照されない(時間発展の状態は ``basis`` と ``rwork`` に入っている).
      サブステップが完了したときと停止したときに書き込まれる.
      ``status(1) > 0`` の間の内容には意味がない.
      停止後については ``status(2)`` を参照.
      ``status(2) = 2`` の場合は変更されない.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: basis(ndim*mmax)
      REAL(8),INTENT(INOUT) :: rwork(2*mmax+16)
      INTEGER,INTENT(INOUT) :: iwork(16)
   ..

      ``komega_expm_init`` に与えた作業配列.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status(3)
   ..

      ``status(1)``: 正のときは, :math:`{\hat H}` と ``v`` の積を計算してこのルーチンを再び呼ぶ
      (値はそれまでに行った行列ベクトル積の回数に1を加えたもの).
      0もしくは負のときは時間発展が停止しており,
      ``-status(1)`` が行列ベクトル積の回数である.

      ``status(2)``: 停止の理由(実行中は0).

      - 0: 完了. ``psi`` は誤差の見積もり ``est(2)`` の範囲で :math:`\exp(c {\hat H}) {\boldsymbol \psi}_0` である.
      - 1: ``itermax`` 回の行列ベクトル積を使い切った. ``psi`` は
        :math:`s =` ``est(1)`` :math:`< 1` として :math:`\exp(s c {\hat H}) {\boldsymbol \psi}_0` である.
        続きを行うには, ``psi`` を初期ベクトル, ``(1 - est(1)) * coef`` を係数として新たに時間発展を開始する.
        2つの部分の見積もりは加算される.
        残りに対する許容値を ``tol - est(2)`` とすれば, その和は元の ``tol`` 以内に収まる
        (区間の割合 :math:`f` を進めるサブステップは見積もりが :math:`f` ``tol`` 以下のときに採用されるので,
        ここでは ``est(2)`` :math:`\le` ``est(1) * tol`` であり,
        残りに対する許容値は ``(1 - est(1)) * tol`` 以上になる).
        ``est(1)`` は0のこともある. これは ``itermax`` が最初のサブステップにも足りない場合で,
        ``psi`` は初期ベクトルのままであり, 同じ ``itermax`` で呼び直しても同じように停止する.
        ``itermax`` を増やすこと(1つのサブステップに必要な行列ベクトル積は ``mmax`` 回以下である).
      - 2: 引数が不正, もしくは作業配列が実行中の時間発展のものではない
        (初期化されていない, すでに停止している, 壊れている). 何も行わない.
        この検査の目的は, 誤って渡された別の配列や古い配列を見つけることである.
        ``rwork`` と ``iwork`` に保存されている値は, 使う前に,
        *実行中の時間発展ではありえない値* でないかどうか検査される
        (範囲外の大きさ・カウンター・フラグ, NaNやInfなど).
        ``basis`` の内容は検査されない.
        コミュニケーターを与えている場合, そのような値が1つのプロセスで見つかると全プロセスがこのコードで停止する.
        保存されている ``mmax``, ``itermax``, ``coef``, ``tol``, 現在の次元, 行列ベクトル積とサブステップの回数が
        プロセス間で異なる場合も同様である(これらは同じ集団演算の中で比較される).
        *ただし*, 共通の判定そのものに必要な要素
        (初期化済みであることの印, 実行中であることのフラグ, コミュニケーター)
        がすべてのプロセスで壊れていないことが条件である.
        これらが一部のプロセスで壊れている場合や, 全プロセスが同じ実行中の時間発展に対して
        このルーチンを揃って呼んでいない場合, そのプロセスだけがこのコードで戻り,
        他のプロセスはそれを待ち続ける.

        これは配列の任意の変更に対する保護ではない.
        すべての値がありうる範囲に留まるような変更
        (たとえば全プロセスで ``1 ... mmax`` の範囲の別の次元や別の正の ``tol`` に変える,
        あるいは1つのプロセスで ``rwork`` の他の要素を変える)は **検出されない**.
        その場合, 結果は警告なしに誤ったものになり,
        MPIでの実行ではプロセスが互いを待ち続けることがある.
        ``komega_expm_init`` から時間発展の終了まで, これらの配列を変更してはならない.
      - 3: ``mmax`` 次元では区間の一部すら許容値以内で進めることができない
        (許容値が丸め誤差で達成できる精度より小さい, もしくは必要なサブステップが表現できないほど短い).
      - 4: 行列がエルミートでない. クリロフ基底での行列要素が実対称三重対角行列から,
        その最大の要素の :math:`10^{-8}` 倍を超えてずれている.
        これ未満のずれは検出されず, そのような行列の反エルミート部分は無視される.
      - 5: ``psi`` (``komega_expm_init``)もしくは ``hv`` にNaNもしくはInfが現れた,
        もしくは結果のノルムが表現できる最大の実数を超える.
      - 6: LAPACKのルーチンが失敗した.

      3 - 6のとき, ``psi`` は最後に完了したサブステップでのベクトル, すなわち
      :math:`s =` ``est(1)`` として :math:`\exp(s c {\hat H}) {\boldsymbol \psi}_0` である
      (``est(1) = 0`` なら初期ベクトル).
      ただしそのノルムがオーバーフローする場合を除く(その場合はInfを含む).

      ``status(3)``: 完了したサブステップの数.

   .. code-block:: fortran

      REAL(8),INTENT(OUT) :: est(2)
   ..

      ``est(1)``: これまでに進めた区間の割合(0から1. 完了時は厳密に1).

      ``est(2)``: 完了したサブステップの誤差の見積もりの和.
      それぞれのサブステップでのベクトルのノルムに対する相対値である.
      ``status(2) = 0`` のとき ``tol`` 以下である.
      これはクリロフ部分空間への射影による誤差の見積もりであって, 厳密な上限ではない
      (丸め誤差のない演算での上限になるのは ``coef`` が純虚数の場合だけであり,
      その場合も見積もりの中の数値積分の誤差を除いてのことである.
      この誤差は十分細かく評価して見積もりに加えてあるが, 厳密な上限は与えていない. :ref:`expmalgorithm` を参照).
      また丸め誤差は含まれない
      (丸め誤差はサブステップの数とともに, おおよそ計算機イプシロンのサブステップ数倍で増える).

注意

-  ``coef`` が純虚数の場合(実時間発展), ``psi`` のノルムは *構成上* 丸め誤差の精度で保存する.
   各サブステップはクリロフ部分空間内のユニタリ変換であり,
   ノルムは規格化されたベクトルとは別に保持されるためである.
   したがって, ノルムが保存していることは精度について何も示さない.
   エネルギー :math:`\langle \psi | {\hat H} | \psi \rangle` も同様に保存する.
-  結果はベクトルのスケールに依存しない.
   また, :math:`{\hat H}` をある数倍し ``coef`` をその数で割っても何も変わらない
   (数値が表現できる範囲で). これらのルーチンには絶対的な閾値がない.
-  初期ベクトルが ``mmax`` 未満の次元の不変部分空間に入っている場合(固有ベクトルである場合など),
   クリロフ部分空間が閉じて結果は厳密になり, ``est(2) = 0`` で完了する.
-  ``coef`` の実部が正もしくは負の場合, 結果のノルムはオーバーフローする(``status(2) = 5``),
   もしくはアンダーフローして0になる(``status(2) = 0`` で ``psi`` が零ベクトル)ことがある.
   このような場合に意味があるのはベクトルの *向き* のみである. 区間を短く分けて規格化すること.
-  複素ベクトルのみ, エルミート行列のみに対応している
   (一般の行列に対するアーノルディ法の版はない).
-  :math:`{\hat H}` の時間依存性は扱わない.
   1回の時間発展のすべての行列ベクトル積で同じ行列でなければならない.

C用の簡易インターフェース: komega_expm_wrap.h
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``komega_expm_wrap.h`` (ヘッダーのみ. ``komega.h`` と共にインストールされる)は,
作業配列を確保してループを実行する.

.. code-block:: c

   #include "komega_expm_wrap.h"

   static void matvec(const double complex *v, double complex *out, void *ctx);  /* out = H v */

   komega_expm_problem p = {0};
   komega_expm_result res;
   p.ndim = ndim;  p.mmax = 30;  p.itermax = 10000;  p.tol = 1e-10;
   p.matvec = matvec;  p.ctx = &my_data;
   /* komega_expm_set_comm(&p, MPI_COMM_WORLD);   MPIプログラムの場合 (先にmpi.hをインクルードする) */

   code = komega_expm_apply(&p, -I * dt, psi, &res);      /* psi <- exp(-i dt H) psi */
   if (code != KOMEGA_EXPM_FINISHED) printf("%s\n", komega_expm_status_message(code));

戻り値は上記の ``status(2)``
(``KOMEGA_EXPM_FINISHED`` = 0, ``KOMEGA_EXPM_ITERMAX``, ``KOMEGA_EXPM_ERR_ARG``, ``KOMEGA_EXPM_NO_STEP``,
``KOMEGA_EXPM_NOT_HERMITIAN``, ``KOMEGA_EXPM_NONFINITE``, ``KOMEGA_EXPM_LAPACK``),
もしくは作業配列を確保できなかった場合(MPIプログラムではいずれかのプロセスで)の
``KOMEGA_EXPM_ERR_NOMEM`` (-2)である.
要素を持たないプロセス(``p.ndim = 0``)は ``psi = NULL`` を渡してよい.
``p.ndim > 0`` で ``psi`` がNULLの場合は, 1つのプロセスでの他の不正な引数と同様に,
全プロセスで ``KOMEGA_EXPM_ERR_ARG`` となる.
``p`` 自体はNULLであってはならず, ``has_comm`` / ``comm`` は全プロセスで同じでなければならない.
MPIプログラムでは, ``komega_expm_wrap.h`` より前に ``<mpi.h>`` をインクルードしなければならない
(``komega_expm_set_comm`` にも必要である).
ライブラリを呼ぶ前にこの補助層が行う検査
(``matvec``, ``psi``, ``ndim``, ``mmax``, ``itermax``, ``tol``, 作業配列の大きさとその確保)について
全プロセスが同じコードを受け取るのは, その場合だけである.
そうでない場合, いずれかの検査に失敗したプロセスだけが戻り,
他のプロセスは ``komega_expm_init`` の中でそのプロセスを待ち続ける.
``KOMEGA_EXPM_ITERMAX`` および ``KOMEGA_EXPM_NO_STEP``, ..., ``KOMEGA_EXPM_LAPACK`` のとき,
``psi`` は区間の割合 ``res.done`` まで進めたベクトルである
(後者のグループでは, そのノルムがオーバーフローする場合を除く. 上記の ``status(2)`` を参照).
``KOMEGA_EXPM_ITERMAX`` の後に続きを行うには, ``(1 - res.done) * coef`` でもう一度呼び出す.
``res.done`` は0のこともある(``p.itermax`` が1つのサブステップにも足りない場合). そのときは ``p.itermax`` を増やすこと.
``res.done`` と ``res.error`` は ``est(1)`` と ``est(2)``,
``res.nprod`` と ``res.nstep`` は行列ベクトル積の回数とサブステップの数である.
完全なプログラムは :ref:`tutorialexpm` を参照.

.. _block:

Shifted block BiCG法 (libkomega_block)
--------------------------------------

``komega_bbicg_*`` は, ``nrhs`` 本の右辺ベクトルからなるブロック :math:`B` に対する

.. math::

   (z_k {\hat I} - {\hat H}) X_k = B

を, 1つのブロックKrylov部分空間を使ってすべてのシフト :math:`z_k` について同時に解く( :ref:`blockalgorithm` 参照).
:math:`{\hat H}` は一般の複素行列, :math:`z_k` は複素数である.
各反復で必要なのは, ``nrhs`` 本のベクトルからなるブロックと :math:`{\hat H}` の積, および
:math:`{\hat H}^\dagger` の積がそれぞれ1回である.
反復回数については何も保証されない.
テストでは, 右辺ベクトル1本に対するShifted BiCG法と同程度かそれより少なかった.
どの程度少なくなるか, すなわち ``nrhs`` 回別々に実行する場合と比べた行列ベクトル積の削減は行列に依存し,
小さいこともある.
得られるのは射影された解 ``x(a,b,k)`` :math:`= {\boldsymbol u}_a^\dagger X_k(:,b)` である.
``nl = nrhs`` とし, シフトを ``komega_ss_points`` の点にとれば,
この配列がそのまま ``komega_ss_eig`` ( :ref:`ss` )の入力 ``g`` になり,
``nrhs`` 重までの縮退した固有値を分離できる( :ref:`tutorialblock` 参照).

これらは別のライブラリ ``libkomega_block`` に入っており,
``libkomega`` に加えてリンクする(``-lkomega_block -lkomega``). LAPACKが必要である.
Fortranのモジュールは ``komega_bbicg``, C/C++用のプロトタイプは ``komega.h`` にある.

手順は他のソルバーと同じ(リバースコミュニケーション)である.

.. code-block:: fortran

   v2(1:ndim,1:nrhs) = B          ! 右辺ベクトル
   v4(1:ndim,1:nrhs) = B          ! 影のブロック (任意; 通常は B)
   CALL komega_bbicg_init(ndim, nrhs, nl, nz, x, z, itermax, threshold, v2, v4, status)
   IF(status(2) /= 0) STOP
   DO
      r_l(1:nl,1:nrhs) = MATMUL(CONJG(TRANSPOSE(u(1:ndim,1:nl))), v2(1:ndim,1:nrhs))
      v12(1:ndim,1:nrhs) = MATMUL(H, v2)
      v14(1:ndim,1:nrhs) = MATMUL(CONJG(TRANSPOSE(H)), v4)
      CALL komega_bbicg_update(v12, v2, v14, v4, x, r_l, status)
      IF(status(1) < 0) EXIT
   END DO
   IF(status(2) < 2) CALL komega_bbicg_getresidual(res)   ! 0: 収束, 1: itermax
   CALL komega_bbicg_finalize()

``komega_bicg_*`` との違いは次の通りである.

-  右辺ベクトルは ``v2`` に入れて ``komega_bbicg_init`` に渡す.
   ``komega_bbicg_init`` は ``v2`` と ``v4`` を, それぞれが張る空間の正規直交基底で置き換える.
   それ以降 ``v2`` は残差ベクトルではない.
-  ``threshold`` は相対値である. 残差ブロック
   :math:`B - (z_k - {\hat H}) X_k` のフロベニウスノルムを :math:`B` のそれで割ったものが,
   すべてのシフトで ``threshold`` 以下になったときに反復を終了する.
-  シードシフトはない. リスタート用のルーチン
   (``*_restart``, ``*_getcoef``, ``*_getvec``)はない.
-  ``komega_bbicg_init`` の失敗は ``status`` で報告される.

komega_bbicg_init
~~~~~~~~~~~~~~~~~

構文

   Fortran

   .. code-block:: fortran

       CALL komega_bbicg_init(ndim, nrhs, nl, nz, x, z, itermax, threshold, v2, v4, status, comm)

   C/C++

   .. code-block:: c

       komega_bbicg_init(&ndim, &nrhs, &nl, &nz, x, z, &itermax, &threshold, v2, v4, status, &comm);

パラメーター

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: ndim
   ..

      ベクトルの次元(MPIプログラムでは, このプロセスが持つ部分の次元).
      0でもよい. その場合, このプロセスでは ``v2``, ``v4``, ``v12``, ``v14`` は参照されない.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nrhs
   ..

      右辺ベクトルの数(ブロックの大きさ). ``1`` のときはShifted BiCG法になる.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nl
   ..

      射影ベクトル :math:`{\boldsymbol u}_a` の数.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nz
   ..

      シフトの数.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: x(nl,nrhs,nz)
   ..

      射影された解. 0に初期化される.
      C/C++(添字は0から)では, 要素 ``x(a,b,k)`` は ``x[a + nl*(b + nrhs*k)]`` である.

   .. code-block:: fortran

      COMPLEX(8),INTENT(IN) :: z(nz)
   ..

      シフト.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: itermax
   ..

      最大反復回数. ``0`` は無制限を表す.
      残差が減少しなくなることがある(注意参照)ので, 上限を指定するべきである.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: threshold
   ..

      右辺ベクトルのノルムに対する残差ノルムの収束判定のしきい値(上記参照).

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v2(ndim,nrhs)
   ..

      入力: 右辺ベクトル :math:`B`.
      出力: それらが張る空間の正規直交基底 :math:`V_1`.
      C/C++では, ベクトル ``b`` の成分 ``i`` は ``v2[i + ndim*b]`` である.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v4(ndim,nrhs)
   ..

      入力: 影のブロック. フルランクの任意のブロックで, 通常は :math:`B` のコピーとする.
      出力: それが張る空間の正規直交基底 :math:`W_1`.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status(3)
   ..

      ``status(1)``: ``0``. ソルバーが初期化されなかった場合は ``-1``.

      ``status(2)``: 成功の場合は ``0``.
      ``5``: ``v2`` または ``v4`` にNaNまたはInfがある.
      ``6``: ``v2`` の列, または ``v4`` の列が線形従属であるか, 0である.
      ``7``: 引数が不正である
      (``ndim < 0``; ``nrhs``, ``nl``, ``nz`` のいずれかが ``1`` 未満; ``nl*nrhs*nz`` または ``nrhs*nrhs*nz`` が整数の範囲を超える;
      ``itermax < 0``; ``threshold`` が負または有限でない; 有限でないシフトがある),
      このライブラリの他の計算が実行中である, または作業領域を確保できなかった.
      MPIプログラムでは, これらが1つのプロセスで起きた場合にもすべてのプロセスで ``7`` が返される.
      ``nrhs``, ``nl``, ``nz``, ``itermax``, ``threshold``, ``z``
      がすべてのプロセスで同じでない場合も同様である(``ndim`` は異なっていてよい).
      ``status(2)`` が ``0`` でないときは何も確保されたままにならず,
      ``komega_bbicg_finalize`` を呼ぶ必要はない.
      ``7`` の場合は ``x``, ``v2``, ``v4`` のいずれにも触れない.

      ``status(3)``: ``0``.

   .. code-block:: fortran

      INTEGER,INTENT(IN),OPTIONAL :: comm
   ..

      オプショナル引数. MPIのコミュニケーター. MPI/Hybrid並列のときのみ指定する.
      C/C++では, コミュニケーターのFortranハンドル(``MPI_Comm_c2f`` の値)を入れた
      ``int`` へのポインターを渡す(``MPI_Comm`` へのポインターではない).
      この引数を省略するには ``NULL`` を渡す.

komega_bbicg_update
~~~~~~~~~~~~~~~~~~~

ループ内で行列とブロックの積と交互に呼び出す.

構文

   Fortran

   .. code-block:: fortran

       CALL komega_bbicg_update(v12, v2, v14, v4, x, r_l, status)

   C/C++

   .. code-block:: c

       komega_bbicg_update(v12, v2, v14, v4, x, r_l, status);

パラメーター

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v12(ndim,nrhs)
   ..

      入力: :math:`{\hat H}` と ``v2`` の積. 作業領域として使われる.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v2(ndim,nrhs)
   ..

      入力: ``komega_bbicg_init`` または前回の呼び出しが返したブロック :math:`V_k`
      (変更してはならない). 出力: 次のブロック :math:`V_{k+1}`.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v14(ndim,nrhs)
   ..

      入力: :math:`{\hat H}^\dagger` と ``v4`` の積. 作業領域として使われる.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v4(ndim,nrhs)
   ..

      入力: ブロック :math:`W_k`. 出力: :math:`W_{k+1}`.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: x(nl,nrhs,nz)
   ..

      射影された解. この呼び出しで更新される.

   .. code-block:: fortran

      COMPLEX(8),INTENT(IN) :: r_l(nl,nrhs)
   ..

      この呼び出しに渡す ``v2`` の射影:
      ``r_l(a,b)`` :math:`= {\boldsymbol u}_a^\dagger` ``v2(:,b)``.
      C/C++ではこの要素は ``r_l[a + nl*b]`` である.
      MPIプログラムでは, 各プロセスが自分の持つ部分からの寄与だけを与えてもよい.
      その場合は ``x`` の全プロセスにわたる和が射影された解である.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status(3)
   ..

      ``status(1)``: これまでの反復回数.
      反復を終了するべきときは負の値になる.

      ``status(2)``: その理由.

      -  ``0``: 収束した(``status(1)`` が負のとき), または反復が継続中である.
      -  ``1``: 収束せずに ``itermax`` に達した.
      -  ``2``: シフト ``status(3)`` について, 現在の部分空間内の解が存在しない
         (分解の対角ブロック :math:`u_k` が厳密に特異である).
      -  ``4``: :math:`W_k^\dagger V_k` が厳密に特異である(ブロックLanczos過程の破綻).
      -  ``5``: 引数または計算の途中にNaNまたはInfが現れた.
      -  ``6``: 新しいブロックが丸め誤差の水準で線形従属になり,
         かつ収束していないシフトがある. 反復を続けることはできない(注意参照).
      -  ``7``: ソルバーが初期化されていない.

      ``2``, ``4``, ``7`` の場合, および解の更新より前に見つかった ``5`` の場合
      (``r_l``, ``v12``, ``v14`` が原因のときは必ずそうなる)は,
      ``x``, ``v2``, ``v4`` は変更されない.
      ``2`` 以上のコードが返された後は, 以降の呼び出しはすべて同じコードを返す.
      ``3`` は使われない.
      MPIプログラムでは, この判定はすべてのプロセスで同じになる.

      ``status(3)``: ``status(2)`` が ``0``, ``1``, ``6`` のときは残差ノルムが最大のシフトの番号.
      ``status(2)`` が ``2`` のときは :math:`u_k` が特異であるシフト,
      あるシフトの :math:`u_k` が有限でないために ``5`` となったときはそのシフト.
      それ以外(``4``, ``7``, その他の ``5``, および失敗の後の呼び出し)では ``0``.
      番号はC/C++でも1から数える(シフト ``z[status[2] - 1]``).

komega_bbicg_getresidual
~~~~~~~~~~~~~~~~~~~~~~~~

構文

   Fortran

   .. code-block:: fortran

       CALL komega_bbicg_getresidual(res)

   C/C++

   .. code-block:: c

       komega_bbicg_getresidual(res);

パラメーター

   .. code-block:: fortran

      REAL(8),INTENT(OUT) :: res(nz)
   ..

      最後の反復の後の, 各シフトでの残差ブロックのフロベニウスノルムを :math:`B` のそれで割ったもの
      (``threshold`` と比較される量).
      ``komega_bbicg_init`` と ``komega_bbicg_finalize`` の間であればいつ呼び出してもよい.
      ソルバーが初期化されていないときは何もしない.
      ``status(2)`` が ``2`` 以上になった後は使うべきではない.

komega_bbicg_finalize
~~~~~~~~~~~~~~~~~~~~~

構文

   Fortran

   .. code-block:: fortran

       CALL komega_bbicg_finalize()

   C/C++

   .. code-block:: c

       komega_bbicg_finalize();

ソルバーのメモリを解放する. どの状態で呼び出してもよい.

注意

-  デフレーションは行わない. すべてのシフトが収束するまで,
   ブロックKrylov部分空間は反復ごとに ``nrhs`` 次元ずつ大きくならなければならない.
   右辺ベクトルのある線形結合が, 他より早く尽きてしまう :math:`{\hat H}` の不変部分空間に入っている場合
   (例えば固有ベクトルである場合)や, 一部だけが新しいブロックで全空間が尽きる場合
   (``ndim`` が ``nrhs`` と反復回数の積に比べて十分大きくない場合)にはそうならない.
   このときソルバーは ``status(2) = 6`` で終了する(その反復ですべてのシフトが収束していれば ``0``).
   新しいブロックの列は, それ以前の列に対して直交化した後のノルムが,
   ``v12`` (``v14``) の対応する列のノルムと直交化前の自身のノルムの大きい方の
   :math:`100\, n_{\rm rhs}\, \varepsilon` 倍以下のとき, 線形従属とみなされる
   (:math:`\varepsilon` は計算機イプシロン).
   その場合は, 右辺ベクトルごとに ``komega_bicg_*`` で解けばよい.
-  右辺ベクトルのある線形結合が, 厳密には従属にならないまま他よりずっと早く収束すると,
   漸化式の精度が落ち, 残差が ``threshold`` より上で減少しなくなることがある.
   このときソルバーは ``status(2) = 1`` で終了する.
   全空間を使い切ってしまう小さな行列でも同じことが起こる.
-  ``status(2) = 0`` は, 漸化式で計算された残差ノルムから判定される.
   このライブラリの他のソルバーと同様に, 丸め誤差のために真の残差のノルムはこれより大きいことがある.
   この誤差は, 解および反復途中の解の :math:`B` に対する大きさとともに大きくなる.
   テストでこの差が問題になったのは, 解が :math:`B` より何桁も大きくなる強く非正規な行列の場合と,
   しきい値が計算機精度に近い場合だけであった.
-  破綻 ``2`` と ``4`` が報告されるのは, 行列が厳密に特異な場合だけである.
   破綻に近い状態は検出されず, 収束が遅くなる, あるいは停滞するという形で現れる.
-  :math:`B` をスケールしても, :math:`{\hat H}` とシフトを同時にスケールしても, 結果がスケールされるだけである.
   ノルムは, 2乗がオーバーフローもアンダーフローもしないように計算している
   (テストでは :math:`10^{\pm 250}` 倍しても反復回数は変わらず, 解は丸め誤差の範囲で一致した).
   量そのものが表現できない場合は ``status(2) = 5`` が返される.
-  Shiftedソルバーで同時に実行できる計算は1つだけである.
   ``komega_cg_r``, ``komega_cg_c``, ``komega_cocg``, ``komega_bicg`` または自身の
   ``*_init`` と ``*_finalize`` の間では
   ``komega_bbicg_init`` は ``status(2) = 7`` を返し,
   ブロック計算の実行中にこれら4つのソルバーの ``*_init`` を呼ぶとプログラムは停止する.
   スレッドセーフ版ではこれはスレッドごとに成り立つ.
   ``komega_kpm_*``, ``komega_expm_*``, ``komega_ss_*`` はこれとは独立であり,
   ブロック計算の実行中にも使うことができる.
-  ブロックCG, ブロックCOCGのルーチンは別には用意していない. どの行列にもこのルーチンを使い,
   ``v12`` と ``v14`` の両方を毎回与える必要がある.
   共通にできるのはそれらを計算するルーチンだけである.
   :math:`{\hat H}` がエルミート(:math:`{\hat H}^\dagger = {\hat H}`)であれば, シフトが実数でも複素数でも,
   ``v14`` は :math:`{\hat H}` そのものと ``v4`` の積である.
   :math:`{\hat H}` が複素対称(:math:`{\hat H}^T = {\hat H}`)の場合, :math:`{\hat H}^\dagger` は :math:`{\hat H}` の複素共役であって
   :math:`{\hat H}` そのものではない.
   ``v14`` は, ``v4`` の複素共役と :math:`{\hat H}` の積の複素共役である.
