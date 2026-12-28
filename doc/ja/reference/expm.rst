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

