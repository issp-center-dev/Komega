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
