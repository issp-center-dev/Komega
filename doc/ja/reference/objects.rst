.. _solverobjects:

Shifted BiCG法のソルバーオブジェクト(試験的)
=============================================

.. warning::

   このページのルーチンは **試験的** なものである. バージョン3.0.0より後に追加されたもので,
   名前・引数・コードは次のリリースまでに変わる可能性がある.
   :ref:`usage` のルーチン(``komega_bicg_init`` など)は変更されておらず, それらを使うプログラムを書き換える必要はない.

:ref:`usage` のルーチンは計算の状態をライブラリの中に持つため,
1つのプロセスで同時に進められる計算は1つだけである(:ref:`solverstate` を参照).
このページのルーチンは, 呼び出し側のプログラムが持つ **オブジェクト** に対して同じ反復を行う.

- 1つのプロセスで複数の計算を, 任意の順序で進めることができる.
  ``komega_bicg_init`` による計算と同時に進めてもよい.
- どの呼び出しもプログラムを終了させない. 不正な引数, 許されない呼び出し, メモリ確保の失敗はコードで報告される.
- 失敗した後は, オブジェクトを破棄して新しく作ればよい. ほかに後始末するものはない.
- 別々のオブジェクトは, ライブラリのビルド方法によらず, 別々のスレッドから使うことができる
  (``--enable-threadsafe`` は必要ない).
- ``komega_bicg_green`` は, 行列ベクトル積を関数として受け取って計算全体を実行する.
  関数はエラーを報告することができ, MPIでは1つのプロセスでのエラーがすべてのプロセスを止める.

このバージョンでオブジェクトを持つのはShifted BiCG法だけである.
結果は ``komega_bicg_update`` と同じ数値になる(2つのインターフェースは同じコードを実行する).

サンプルプログラムは ``example/c/green_pair.c`` と ``example/fortran/green_pair.F90`` である
(:ref:`tutorialobjects`).

.. _solverobjects_life:

オブジェクトの状態
------------------

.. list-table::
   :header-rows: 1
   :widths: 18 40 42

   * - 状態
     - この状態になる場合
     - 許される呼び出し
   * - ``KOMEGA_SOLVER_NONE`` (0)
     - ``NULL`` のハンドル(C), 一度も作成されていない, または破棄された変数(Fortran)
     - ``create``, ``restart``, ``destroy`` (何もしない), ``getstate``, ``agree`` (``|code|`` を返す), ``getdiag`` (Fortranのみ)
   * - ``KOMEGA_SOLVER_READY`` (1)
     - ``create``. ``status(1) >= 0`` を返した ``restart``
     - ``step``, 問い合わせ, ``destroy``
   * - ``KOMEGA_SOLVER_RUNNING`` (2)
     - ``status(1) > 0`` を返した ``step``
     - ``step``, 問い合わせ, ``destroy``
   * - ``KOMEGA_SOLVER_STOPPED`` (3)
     - ``status(1) < 0`` とコード0(収束)または1(``itermax``)を返した ``step`` または ``restart``
     - 問い合わせ, ``destroy``. ``step`` は同じ ``status`` をもう一度返す
   * - ``KOMEGA_SOLVER_FAILED`` (4)
     - コード2から5(ブレークダウン, NaNまたはInf)を返した ``step`` または ``restart``
     - 問い合わせ, ``destroy``. ``step`` は同じ ``status`` をもう一度返す

- ``create`` と ``restart`` には, 状態が ``KOMEGA_SOLVER_NONE`` のオブジェクトを渡す.
  それ以外の状態のオブジェクトに対しては-1を返し, オブジェクトはそのまま残る.
- ``create`` は, 成功するか, コードを返して何も確保しないままにするかのどちらかである. 後者では ``x`` に触れない.
- シフト ``z`` と ``threshold`` は有限の数でなければならない(そうでなければ-1).
- ``destroy`` はどの状態でも, 何度でも呼ぶことができる.
- ``status`` の意味は :ref:`update` と同じである.
  ``x`` の扱いも同じで, ある反復の更新より前に見つかった失敗では, 最後に完了した反復の値のまま残る.

ルーチンの戻り値(Fortranでは ``info``):

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - コード
     - 意味
   * - 0
     - 成功
   * - ``KOMEGA_SOLVER_ERR_ARG`` (-1)
     - 引数が不正, またはオブジェクトの状態ではその呼び出しが許されない. 何も変更されていない(``restart`` は ``status`` を -1, コード, 0 にする).
   * - ``KOMEGA_SOLVER_ERR_MEMORY`` (-2)
     - メモリの確保に失敗した. 確保されたまま残っているものはない.

.. _solverobjects_c:

Cのインターフェース
-------------------

プロトタイプは ``komega.h`` にある. :ref:`usage` のルーチンと異なり, 整数と実数の入力スカラーは値で渡す
(``restart`` の ``z_seed`` は, 他の複素数のデータと同じくアドレスで渡す).
オブジェクトは不透明なハンドル ``komega_bicg_solver *`` で, ``create`` の前には ``NULL`` でなければならない.

.. code-block:: c

   #include "komega.h"

   komega_bicg_solver *s = NULL;
   int info, status[3] = {0, 0, 0};

   info = komega_bicg_solver_create(&s, ndim, nl, nz, x, z, itermax, threshold, comm);
   if (info != 0) { /* -1 or -2; s is still NULL */ }

   /* v2 = right-hand side, v4 = shadow vector (for example the same vector) */
   while (status[0] >= 0) {
     /* r_l = projection of v2,  v12 = H v2,  v14 = H^dagger v4 */
     komega_bicg_solver_step(s, v12, v2, v14, v4, x, r_l, status);
   }
   komega_bicg_solver_destroy(&s);   /* s is NULL again */

.. code-block:: c

   int komega_bicg_solver_create(komega_bicg_solver **s, int64_t ndim, int nl, int nz,
                                 double _Complex *x, const double _Complex *z,
                                 int itermax, double threshold, const int *comm);
   int komega_bicg_solver_restart(komega_bicg_solver **s, int64_t ndim, int nl, int nz,
                                  double _Complex *x, const double _Complex *z,
                                  int itermax, double threshold, int *status, int iter_old,
                                  double _Complex *v2, double _Complex *v12,
                                  double _Complex *v4, double _Complex *v14,
                                  const double _Complex *alpha_save,
                                  const double _Complex *beta_save,
                                  const double _Complex *z_seed,
                                  const double _Complex *r_l_save, const int *comm);
   void komega_bicg_solver_step(komega_bicg_solver *s, double _Complex *v12,
                                double _Complex *v2, double _Complex *v14,
                                double _Complex *v4, double _Complex *x,
                                const double _Complex *r_l, int *status);
   int komega_bicg_solver_getcoef(komega_bicg_solver *s, double _Complex *alpha_save,
                                  double _Complex *beta_save, double _Complex *z_seed,
                                  double _Complex *r_l_save);
   int komega_bicg_solver_getvec(komega_bicg_solver *s, double _Complex *r_old,
                                 double _Complex *r_tilde_old);
   int komega_bicg_solver_getresidual(komega_bicg_solver *s, double *res);
   int komega_bicg_solver_getdiag(komega_bicg_solver *s, int *stage, int *iter, int *seed,
                                  double _Complex *values);
   int komega_bicg_solver_getstate(komega_bicg_solver *s, int *iter, int *status);
   int komega_bicg_solver_agree(komega_bicg_solver *s, int code);
   void komega_bicg_solver_destroy(komega_bicg_solver **s);

-  配列, ``itermax``, ``threshold``, ``status`` は, Shifted BiCG法の :ref:`init`, :ref:`restart`, :ref:`update`,
   :ref:`getcoef`, :ref:`getvec`, :ref:`getresidual`, :ref:`getdiag` と同じである.
-  ``ndim`` は(プロセスごとの)次元で, 64ビット整数である. 現在は ``INT_MAX`` を超えてはならない(超えると-1).
-  ``komega_bicg_solver_restart``: ``iter_old`` は1以上でなければならない(そうでなければ-1.
   再生する反復のない計算は ``create`` で始める). 戻り値が0であれば, リスタート用データの再生が途中で止まった場合
   (``status[0] < 0``)でもオブジェクトは存在するので, 破棄しなければならない.
   それ以外の戻り値では ``*s`` は変更されず(``NULL`` であれば ``NULL`` のまま), ``status`` は ``{-1, 戻り値, 0}`` になる.
-  ``s == NULL`` での ``komega_bicg_solver_step`` は ``status = {-1, -1, 0}`` を返す.
-  ``komega_bicg_solver_getcoef`` は, ``itermax = 0`` で作成したオブジェクトに対して-1を返す(リスタート用データを保存していない).
   保存されている反復の数は ``komega_bicg_solver_getstate`` の ``iter`` である.
-  ``komega_bicg_solver_getstate`` は状態(``NULL`` に対しては ``KOMEGA_SOLVER_NONE``)を返し,
   行った反復の数と, 最後の ``restart`` または ``step`` の ``status`` を書き込む.
   ``iter`` と ``status`` は ``NULL`` であってはならない.
-  ``komega_bicg_solver_getdiag`` は **そのオブジェクトの** 最後の反復の診断情報を返す(``NULL`` に対しては-1).
   ``komega_bicg_getdiag`` (:ref:`getdiag`)が報告するのは ``komega_bicg_init`` の計算だけである.
-  ``komega_bicg_solver_agree`` は, オブジェクトのコミュニケーターのすべてのプロセスで ``code`` が0であれば0を,
   そうでなければその中で最大の ``|code|`` を返す(MPIを使わない場合と ``NULL`` に対しては ``|code|``).
   絶対値を持たない ``INT_MIN`` は ``INT_MAX`` として扱う.
   集団呼び出しである. ループを自分で書くプログラムでは, たとえば行列ベクトル積が1つのプロセスで失敗したときに,
   すべてのプロセスがそろってループを抜けるために使う.
-  ``komega_bicg_solver_destroy`` は ``*s`` を ``NULL`` にする. MPIのルーチンは呼ばない.
-  ハンドルは ``NULL`` かどうかしか検査されない. ``destroy`` の後でハンドルのコピーを使うこと,
   そのようなコピーを破棄することは呼び出し側の誤りであり, ライブラリは検出できない.

.. _solverobjects_fortran:

Fortranのインターフェース
-------------------------

モジュールは ``komega_bicg`` である. オブジェクトは ``TYPE(komega_bicg_solver)`` の変数で, 成分は非公開である.
``create`` に一度も渡していない変数の状態は ``KOMEGA_SOLVER_NONE`` である.
各ルーチンは :ref:`solverobjects_c` の規則に従う. 以下には違いだけを挙げる.

.. code-block:: fortran

   USE ISO_C_BINDING, ONLY : C_INT64_T
   USE komega_bicg, ONLY : komega_bicg_solver, komega_bicg_solver_create, &
   &                       komega_bicg_solver_step, komega_bicg_solver_destroy

   TYPE(komega_bicg_solver) :: s
   INTEGER :: info, status(3)

   CALL komega_bicg_solver_create(s, INT(ndim, C_INT64_T), nl, nz, x, z, itermax, threshold, info)
   IF(info /= 0) STOP "create failed"   ! -1 or -2
   status(1:3) = 0
   DO WHILE(status(1) >= 0)
      ! r_l = projection of v2,  v12 = H v2,  v14 = H^dagger v4
      CALL komega_bicg_solver_step(s, v12, v2, v14, v4, x, r_l, status)
   END DO
   CALL komega_bicg_solver_destroy(s)

.. code-block:: fortran

   CALL komega_bicg_solver_create(s, ndim, nl, nz, x, z, itermax, threshold, info, comm)
   CALL komega_bicg_solver_restart(s, ndim, nl, nz, x, z, itermax, threshold, status, &
   &                               iter_old, v2, v12, v4, v14, alpha_save, beta_save, &
   &                               z_seed, r_l_save, info, comm)
   CALL komega_bicg_solver_step(s, v12, v2, v14, v4, x, r_l, status)
   CALL komega_bicg_solver_getcoef(s, alpha_save, beta_save, z_seed, r_l_save, info)
   CALL komega_bicg_solver_getvec(s, r_old, r_tilde_old, info)
   CALL komega_bicg_solver_getresidual(s, res, info)
   CALL komega_bicg_solver_getdiag(s, stage, iter, seed, values)
   CALL komega_bicg_solver_getstate(s, state, iter, status)
   code_all = komega_bicg_solver_agree(s, code)
   CALL komega_bicg_solver_destroy(s)

-  ``ndim`` は ``INTEGER(C_INT64_T)``, それ以外の整数は既定の整数型である. ``comm`` は省略できる
   (キーワードは ``komega_bicg_green`` でも ``comm`` である).
-  ``komega_bicg_solver_getdiag`` には ``info`` がない. 最後の反復の診断情報は, ``destroy`` の後も,
   その変数をもう一度作成するまで残る.
-  ``info`` と状態は :ref:`solverobjects_life` のとおりである. 定数 ``KOMEGA_SOLVER_NONE``, ...,
   ``KOMEGA_SOLVER_ERR_ARG``, ``KOMEGA_SOLVER_ERR_MEMORY``, ``KOMEGA_SOLVER_CALLBACK_FAILED`` はモジュールから公開されている.
-  オブジェクトは割り付け配列を持つ. 局所変数がスコープを外れるとFortranがそれらを解放するので,
   局所的なオブジェクトの ``destroy`` を忘れてもメモリは漏れない. ``SAVE`` 属性を持つ, またはモジュールにあるオブジェクトは ``destroy`` まで残る.
-  オブジェクトを代入(``s2 = s1``)でコピーしてはならない. これはサポートされていない.

.. _solverobjects_green:

行列ベクトル積を関数で渡して計算全体を実行する
----------------------------------------------

``komega_bicg_green`` は, すべてのシフトについて
:math:`(z_k {\hat I} - {\hat H}) {\boldsymbol x}_k = {\boldsymbol b}` の射影された解 ``x`` を計算する.
自分用のオブジェクトを作り, ループを実行し, オブジェクトを破棄するので,
ほかの計算が進行中でも, また行列ベクトル積の中からでも呼び出すことができる.

.. code-block:: c

   typedef int (*komega_matvec_cb)(void *ctx, int64_t ndim, const double _Complex *v,
                                   double _Complex *hv);
   typedef int (*komega_project_cb)(void *ctx, int64_t ndim, int nl,
                                    const double _Complex *v, double _Complex *r_l);

   int komega_bicg_green(int64_t ndim, int nl, int nz, const double _Complex *z,
                         const double _Complex *rhs, double _Complex *x, int itermax,
                         double threshold, komega_matvec_cb matvec,
                         komega_matvec_cb matvec_adj, komega_project_cb project,
                         void *ctx, double *res, int *status, int *cb_code,
                         const int *comm);

.. code-block:: fortran

   CALL komega_bicg_green(ndim, nl, nz, z, rhs, x, itermax, threshold, matvec, matvec_adj, &
   &                      status, project, ctx, res, cb_code, comm)

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - 引数
     - 意味
   * - ``ndim``, ``nl``, ``nz``, ``z``, ``threshold``
     - :ref:`init` と同じ. ``ndim`` は64ビット整数(Fortranでは ``INTEGER(C_INT64_T)``).
   * - ``rhs``
     - 右辺ベクトル :math:`{\boldsymbol b}` (``ndim`` 要素). 影のベクトルには同じベクトルを使う.
   * - ``x``
     - 出力, ``nl * nz`` 要素. :ref:`update` と同じ, 射影された解.
   * - ``itermax``
     - 反復回数の上限. 1以上.
   * - ``matvec``, ``matvec_adj``
     - ``hv`` :math:`= {\hat H}{\boldsymbol v}` と ``hv`` :math:`= {\hat H}^\dagger{\boldsymbol v}`.
       ``hv`` は上書きすること(加算してはならない). 成功なら0, エラーならそれ以外の値を返す.
   * - ``project``
     - ``r_l[i]`` :math:`= \langle l_i | {\boldsymbol v} \rangle`. MPIではプロセスについて集計した値.
       ``NULL`` (Fortranでは省略)の場合は ``v`` の最初の ``nl`` 成分で, コミュニケーターを渡さない場合に限り許され
       (``MPI_COMM_SELF`` を渡す場合も不可), ``nl <= ndim`` でなければならない.
   * - ``ctx``
     - 3つの関数にそのまま渡されるポインター(Fortranでは ``TYPE(C_PTR)``. たとえば ``TARGET`` 属性を持つ変数の ``C_LOC``).
       ``NULL`` / 省略可(関数は ``NULL`` / ``C_NULL_PTR`` を受け取る).
   * - ``res``
     - 出力, ``NULL`` / 省略可. 各シフトの残差ノルム(:ref:`getresidual`).
   * - ``status``
     - 出力(Cでは ``NULL`` 可, Fortranでは必須). :ref:`update` と同じ.
   * - ``cb_code``
     - 出力, ``NULL`` / 省略可. コードが8のとき, 3つの関数がいずれかのプロセスで返した値の絶対値の最大. それ以外では0.
       (``INT_MIN`` は ``INT_MAX`` として扱う.)
   * - ``comm``
     - コミュニケーター(:ref:`solverobjects_mpi`). MPIを使わない場合は ``NULL`` / 省略.

Cの関数の戻り値, および両方の言語での ``status(2)`` は次のとおりである.

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - コード
     - 意味
   * - 0から5
     - :ref:`update` と同じ(0: 収束, 1: ``itermax`` に到達, 2から4: ブレークダウン, 5: NaNまたはInf)
   * - ``KOMEGA_SOLVER_CALLBACK_FAILED`` (8)
     - 3つの関数のいずれかが0でない値を返した. ``x`` には最後に完了した反復の結果が入っている.
       ``status(1)`` は完了した反復の数の符号を変えたもので, 1つも完了していなければ-1である(停止時に0にはならない).
   * - -1, -2
     - 引数が不正, メモリ不足. ``status`` は ``(-1, コード, 0)`` で, 反復は行われていない.

Fortranでは, 3つの関数はモジュールのインターフェース ``komega_matvec_cb``, ``komega_project_cb`` を持つ
``BIND(C)`` の関数である(``example/fortran/green_pair.F90`` を参照):

.. code-block:: fortran

   FUNCTION matvec(ctx, ndim, v, hv) RESULT(ierr) BIND(C)      ! komega_matvec_cb
     TYPE(C_PTR),VALUE :: ctx
     INTEGER(C_INT64_T),VALUE :: ndim
     COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: v(*)
     COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: hv(*)
     INTEGER(C_INT) :: ierr

   FUNCTION project(ctx, ndim, nl, v, r_l) RESULT(ierr) BIND(C)   ! komega_project_cb
     TYPE(C_PTR),VALUE :: ctx
     INTEGER(C_INT64_T),VALUE :: ndim
     INTEGER(C_INT),VALUE :: nl
     COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: v(*)
     COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: r_l(*)
     INTEGER(C_INT) :: ierr

3つの関数は, **すべてのプロセスで, すべての反復で**, ``project``, ``matvec``, ``matvec_adj`` の順に呼ばれる.
その反復でいずれかがすでにエラーを返していても呼ばれる.
ほかのプロセスが同じ関数の中でこのプロセスを待っているかもしれないためである(袖領域の交換, 集計).
関数の戻り値は反復ごとに1回コミュニケーター上で集計され, すべてのプロセスがそろって終了する.
したがって関数は, 自分自身またはほかの2つがエラーを返した後でも呼び出せるように書かなければならない.

どのように戻った場合でも, その計算のものはライブラリの中に残らないので, 呼び出しを繰り返すことができる.
``komega_bicg_green`` は呼び出し側のためのリスタート用データを保存しない. リスタートにはオブジェクトを使う.

.. _solverobjects_mpi:

MPIとスレッド
-------------

- コミュニケーターは :ref:`init` と同じ方法で渡す(Cでは ``MPI_Comm_c2f`` で得たFortranのハンドルのアドレス).
  コミュニケーターは **借りるだけ** である. ライブラリは複製も解放もしないので, ``destroy`` まで有効でなければならない.
  ライブラリは ``MPI_Init`` も ``MPI_Finalize`` も呼ばない.
- MPI **なし** でビルドしたライブラリは, コミュニケーターを受け付けない(-1).
- MPI **あり** でビルドしたライブラリは, MPIが初期化されていればコミュニケーターを要求する(なければ-1).
  プロセスに閉じた計算には ``MPI_COMM_SELF`` を渡す.
  ``MPI_Init`` の前(または ``MPI_Init`` を呼ばないプログラム)ではコミュニケーターは不要である.
  これは ``komega_bicg_init`` より厳しい. ``komega_bicg_init`` はコミュニケーターがなくても受け付けて何も集計しないので,
  分散したベクトルに対しては何の通知もなく誤った結果になる.
- コミュニケーターのすべてのプロセスが, ``create``, ``restart``, ``step``, ``agree``, ``komega_bicg_green`` をそろって呼ぶ.
  これらは, 引数の不正(大きさ, 関数がない, ハンドルがすでに使われている)やメモリ確保の失敗が
  1つのプロセスだけで起きた場合も含めて, すべてのプロセスで同じコードと同じ ``status`` を返す.
  誤りを見つけたプロセスも, 他のプロセスがコードを一致させる集計に加わるためである.
  プロセスごとの次元は異なってよい.
- ``nl``, ``nz``, ``itermax``, ``threshold``, シフト ``z``, および ``restart`` での ``iter_old``, ``alpha_save``, ``beta_save``,
  ``z_seed`` は, すべてのプロセスで同じでなければならない. これらはオブジェクトの作成時に要素ごとに比較され,
  違いがあればすべてのプロセスで-1になる. ``nl * nz`` と ``nl * itermax`` (``restart`` では ``nl * MAX(itermax, iter_old)``) は ``INT_MAX`` を超えてはならない(-1).
  ``komega_bicg_restart`` は何も比較しない. そのスカラーに1つのプロセスでNaNやInfがあれば, すべてのプロセスでコード5として報告される.
- 一致させることができず, すべてのプロセスで同じでなければならないものが2つある:
  コミュニケーターを渡すかどうか(とどれを渡すか), ``step`` または ``agree`` に渡すハンドルが ``NULL`` かどうか(Fortranでは状態が ``KOMEGA_SOLVER_NONE`` のオブジェクトかどうか)である.
- 1つのスレッドから使うのであれば, 2つのオブジェクトが同じコミュニケーターを使ってよい.
- 1つのオブジェクトを2つのスレッドから同時に使ってはならない.
  別々のオブジェクトは, BLASライブラリがスレッドセーフであれば, ライブラリのビルド方法によらず別々のスレッドから使うことができる.
  MPIではプログラムに ``MPI_THREAD_MULTIPLE`` が必要で, スレッドごとに別のコミュニケーターを使う.
  ``--enable-threadsafe`` では, これまでどおり ``komega_bicg_init`` の計算がスレッドごとに1つになる.

.. _solverobjects_compat:

バージョン3.0.0のルーチンとの関係
---------------------------------

- ``komega_bicg_init``, ``_restart``, ``_update``, ``_getcoef``, ``_getvec``, ``_getresidual``, ``_getdiag``, ``_finalize``
  の名前・引数・``status``・結果はこれまでと同じである. ライブラリの内部では, モジュールが持つ1つのオブジェクト
  (``--enable-threadsafe`` ではスレッドごとに1つ)に対して動作するようになった.
  実行時エラーになる2つの場合もそのままである. ``*_finalize`` の前の2回目の ``*_init`` と, ``*_init`` なしの ``*_finalize`` はプログラムを終了させる.
- ``komega_wrap.h`` (:ref:`cwrapper`)は変更されておらず, 引き続きこれらのルーチンを使う. 同時に実行できる ``komega_bicg_solve`` は1つである.
- リスタート用データは共通に使える. ``komega_bicg_solver_getcoef`` / ``_getvec`` が返したものを
  ``komega_bicg_restart`` に渡すことができ, その逆もできる.
- ほかの3つのシフト型ソルバー(``komega_cg_r``, ``komega_cg_c``, ``komega_cocg``)とブロックソルバーには, まだオブジェクトがない.
  それらのうちの1つ, または ``komega_bicg_init`` による計算と, 任意の数のオブジェクトを同時に進めることができる.
