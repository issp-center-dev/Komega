.. _cwrapper:

C/C++向けの補助ヘッダ (komega_wrap.h)
-------------------------------------

``komega_wrap.h`` は, C/C++のプログラムからShifted BiCGライブラリを使うための
ヘッダのみの補助層である.
Shifted BiCG法のルーチン(:ref:`usage`)を呼び出す ``static inline`` 関数だけからなるので, 追加でリンクするライブラリはない.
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
   (各シフト点での残差ベクトルの2-ノルム. 新しい計算が最初の反復で, 残差ベクトルを計算する前に失敗した場合は,
   すべてのシフト点について ``<float.h>`` の ``DBL_MAX``. :ref:`getresidual` を参照)である.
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
        - 破綻: 収束していないシフトの :math:`\pi` が0になった(シフトがRitz値の上にある).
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
   また, コールバックの中から, この状態を使う本ライブラリのルーチン
   (``komega_bicg_solve``, ``komega_*_init`` など)を呼んではならない.
   :ref:`solverobjects` のソルバーオブジェクト(試験的)にはこの制限がない.
   ソルバーオブジェクトと ``komega_bicg_green`` は, ``komega_bicg_solve`` の実行中でも, コールバックの中からでも使うことができる.

