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
反復回数は, 右辺ベクトル1本に対するShifted BiCG法と同程度かそれより少ない.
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
   CALL komega_bbicg_getresidual(res)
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

      ベクトルの次元(MPIプログラムでは, このプロセスが持つ部分の次元. 0でもよい).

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
      ``status(2)`` が ``0`` でないときは何も確保されたままにならず,
      ``komega_bbicg_finalize`` を呼ぶ必要はない.
      ``7`` の場合は ``x``, ``v2``, ``v4`` のいずれにも触れない.

      ``status(3)``: ``0``.

   .. code-block:: fortran

      INTEGER,INTENT(IN),OPTIONAL :: comm
   ..

      オプショナル引数. MPIのコミュニケーター. MPI/Hybrid並列のときのみ指定する.
      Cコンパイラの場合, この引数を省略するには ``NULL`` を渡す.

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

      ``status(3)``: 残差ノルムが最大のシフト.
      失敗が特定のシフトに関するものであるとき(``status(2)`` が ``2`` のとき)はそのシフト(該当がなければ ``0``).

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
   別の影のブロック ``v4`` (例えば乱数ベクトル)を使うと改善することがある.
-  結果は :math:`B` のスケールに依存せず, :math:`{\hat H}` とシフトを同時にスケールしても結果がスケールされるだけである.
   ただしベクトルのノルムの2乗がオーバーフローもアンダーフローもしない範囲に限る
   (そうでない場合は ``status(2) = 5`` または ``6``).
-  このライブラリで同時に実行できる計算は1つだけである.
   いずれかのソルバー(自身を含む)の ``*_init`` と ``*_finalize`` の間では
   ``komega_bbicg_init`` は ``status(2) = 7`` を返し,
   ブロック計算の実行中に他のソルバーの ``*_init`` を呼ぶとプログラムは停止する.
   スレッドセーフ版ではこれはスレッドごとに成り立つ.
-  :math:`{\hat H}` がエルミートでシフトが実数の場合にも同じルーチンを使える
   (``v4`` :math:`=` ``v2`` とすれば, 2つの積はどちらも :math:`{\hat H}` の積である).
   ブロックCG, ブロックCOCGのルーチンは別には用意していない.
