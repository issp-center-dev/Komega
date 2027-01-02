.. _solverstate:

ソルバーの計算状態: 状態の分離, MPI, メモリ, 互換性の設計
==========================================================

.. admonition:: このページの位置づけ
   :class: important

   これは設計の提案 (`Issue #37 <https://github.com/issp-center-dev/Komega/issues/37>`_) であり,
   バージョン3.0.0を基準に書かれている.
   その最初の段階は, **Shifted BiCG法について** 試験的なインターフェースとして **実装された**.
   何があるか, 下の素案とどこが違うか, 未決定の点のうちどれを暫定的に決めたかは :ref:`solverstate_status` にまとめてある.
   これらのルーチンのリファレンスは :ref:`solverobjects` である.
   :ref:`solverstate_proposal` 以降の節のそれ以外の内容は引き続き **提案** であって, ライブラリには含まれていない.
   そこでの名前は仮のもので, レビューで決める (:ref:`solverstate_decisions`).
   :ref:`solverstate_current` と :ref:`solverstate_problems` の節はバージョン3.0.0の説明である.
   Shifted BiCG法については, 状態はもうそこに挙げたモジュール変数にはない.

目標は, アプリケーションが複数の計算を同時に保持できるようにすることである
(2つの演算子, 2つの右辺, 行列ベクトル積の中での内側の求解, スレッドごとの求解, Pythonのセッション内の複数のオブジェクト).
そのうち1つが失敗しても他の計算は壊れず,
同じ設計がブロックソルバー, Python, デバイス(GPU)のメモリにも使え,
しかもバージョン3.0.0向けに書かれたプログラムはすべてそのまま動くことを目指す.

時間のない読者は, 次の4つを読めばよい.
:ref:`solverstate_problems` (現在の問題とその根拠),
:ref:`solverstate_proposal` (推奨する設計とその理由),
:ref:`solverstate_status` (実装されたもの),
:ref:`solverstate_decisions` (レビューで決めること).
他の節は, これらの裏付けとなる資料である.

.. contents::
   :local:
   :depth: 1

.. _solverstate_current:

現在の構成 (バージョン3.0.0)
----------------------------

この節の内容は, 各表に挙げたソースファイルを読んで確認したものである. 「ソース」と書いたものは, 読んだだけのものである.
「実行」と書いたものは, :ref:`solverstate_experiments` の実験でも確かめた.

ライブラリと入口
~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 18 34 48

   * - ライブラリ
     - ルーチン (``BIND(C)``)
     - 計算状態の置き場所
   * - ``libkomega``
     - ``komega_{cg_r,cg_c,cocg}_{init,restart,update,getcoef,getvec,getresidual,finalize}``,
       ``bicg`` は同じものに加えて ``komega_bicg_getdiag`` (計29ルーチン)
     - ``komega_parameter``, ``komega_vals_{r,c}``, ``komega_vecs_{r,c}`` (``komega_vals.F90``)
       と各ソルバーのモジュールのモジュール変数
   * - ``libkomega``
     - ``komega_kpm_{init,update,finalize,dos,green}``
     - ``komega_kpm`` のモジュール変数 (``init``/``update``/``finalize``).
       ``dos`` と ``green`` は状態を持たない
   * - ``libkomega_block``
     - ``komega_bbicg_{init,update,getresidual,finalize}``
     - ``komega_bbicg_vals`` のモジュール変数と, ``komega_parameter`` の ``comm``, ``lmpi``, ``lz_conv``
   * - ``libkomega_expm``
     - ``komega_expm_{init,update}``
     - 呼び出し側の配列 (``basis``, ``rwork``, ``iwork``). モジュール変数はない
   * - ``libkomega_ss``
     - ``komega_ss_{points,eig}``
     - なし (後処理のみ)

4つのライブラリが公開しているCのシンボルは合わせて42個である.
``komega_wrap.h`` と ``komega_expm_wrap.h`` は ``static inline`` 関数と型だけからなり,
静的変数を持たない. データはすべて呼び出し側の構造体と配列にある.

.. _solverstate_inventory:

状態の一覧
~~~~~~~~~~

``src/*.F90`` のモジュール変数はすべて次の表に含まれる.
どれも ``SAVE`` 属性を持つ(明示的に, もしくは初期値によって).
``--enable-threadsafe`` を付けると, すべてが ``!$OMP THREADPRIVATE`` になる
(3.0.0では ``komega_parameter`` の ``lmpi`` が指示行から漏れており, スレッド間で共有されたままだった.
3.0.0のあとで追加された).
「寿命」は値が意味を持つ区間である.
最後の列は, 以下で提案する設計での移行先である.

.. list-table::
   :header-rows: 1
   :widths: 21 23 16 20 20

   * - 変数 (モジュール)
     - 役割
     - 寿命
     - 共有するもの
     - 移行先
   * - ``comm``, ``lmpi`` (``komega_parameter``)
     - コミュニケーターのFortranハンドルと, それを使うかどうか.
       ``komega_math`` の縮約
       (``ddotMPI``, ``zdotcMPI``, ``zdotuMPI``, ``zgramMPI``, ``dabsmax``, ``komega_finite_all``) が参照する
     - ``*_init`` で設定され, 以後リセットされない
     - 4つのシフトソルバーとブロックソルバー
     - 各状態のメンバー. 縮約は引数として受け取る
   * - ``ndim``, ``nl``, ``nz``, ``itermax``, ``iter``, ``iz_seed``, ``threshold``, ``resnorm`` (``komega_parameter``)
     - 大きさ, 反復回数, シードの番号, 収束判定のしきい値, シード方程式の残差ノルム
     - ``*_init`` から ``*_finalize`` まで
     - 4つのシフトソルバー
     - シフトソルバーの状態のメンバー
   * - ``lz_conv(nz)`` (``komega_parameter``)
     - すでに収束したシフト.
       割り付けられているかどうかが「求解が進行中」の印も兼ねる
     - ``*_init`` で割り付け, ``*_finalize`` で解放
     - 4つのシフトソルバー. ブロックソルバーは印としてだけ割り付ける
     - 状態のメンバー. 印は不要になる
   * - ``z_seed``, ``rho``, ``alpha``, ``alpha_old``, ``beta``, ``z``, ``pi``, ``pi_old``, ``pi_save``,
       ``alpha_save``, ``beta_save`` (``komega_vals_r``)
     - 漸化式のスカラー, シフト, リスタート用に保存する履歴 (実数)
     - ``*_init`` から ``*_finalize`` まで. 履歴は ``itermax > 0`` のときだけ
     - ``komega_cg_r`` と ``komega_cg_c``
     - 状態のメンバー (実数版)
   * - 同じ名前 (``komega_vals_c``)
     - 同じ, 複素数
     - 同じ
     - ``komega_cocg`` と ``komega_bicg``
     - 状態のメンバー (複素数版)
   * - ``v3``, ``p``, ``r_l_save`` (``komega_vecs_r``)
     - 1つ前の残差 (``ndim``), 射影した探索方向 (``nl * nz``),
       射影した残差の履歴 (``nl * itermax``)
     - ``*_init`` から ``*_finalize`` まで
     - ``komega_cg_r``
     - 状態のメンバー. ``v3`` は大きなベクトル (:ref:`solverstate_vectors` 参照)
   * - ``v3``, ``v5``, ``p``, ``r_l_save`` (``komega_vecs_c``)
     - 同じ, 複素数. ``v5`` はBiCGの1つ前の影の残差
     - ``*_init`` から ``*_finalize`` まで
     - ``komega_cg_c``, ``komega_cocg``, ``komega_bicg``
     - 状態のメンバー. ``v3``, ``v5`` は大きなベクトル
   * - ``res_conv(nz)`` (4つのソルバーモジュールそれぞれ)
     - 収束したシフトの, 凍結した反復での残差ノルム
     - ``*_init`` から ``*_finalize`` まで
     - 共有しない
     - 状態のメンバー
   * - ``bicg_diag_stage``, ``bicg_diag_iter``, ``bicg_diag_seed``, ``bicg_diag_values(14)`` (``komega_bicg``)
     - 最後の更新の診断情報. ``komega_bicg_getdiag`` が返す
     - ``komega_bicg_init`` 以降. ``finalize`` の後も残る
     - 共有しない
     - 状態のメンバー
   * - ``komega_bbicg_vals`` の30個の変数
       (``nd``, ``ns``, ``nlb``, ``nzb``, ``itermaxb``, ``iterb``, ``ifail``, ``linit``, ``thresholdb``, ``bnorm``,
       1つ前のブロック ``v3``, ``v5``, 小さな行列, 作業配列)
     - Shifted Block BiCG法の状態. ``linit`` は求解が進行中の印, ``ifail`` は一度立つと消えない失敗コード
     - ``komega_bbicg_init`` から ``komega_bbicg_finalize`` まで
     - 共有しない (ただし ``comm``, ``lmpi``, ``lz_conv`` を参照)
     - ブロックソルバーの状態のメンバー
   * - ``komega_kpm`` の17個の変数
       (``kpm_comm``, ``kpm_lmpi``, 大きさ, カウンター, ``kpm_linit``, ``kpm_ldone``, スケーリング,
       ``kpm_mu0``, ``kpm_mu1``, 1つ前のベクトル ``kpm_vold``)
     - チェビシェフ漸化式の状態. コミュニケーターを自前で持つ
     - ``komega_kpm_init`` から ``komega_kpm_finalize`` まで
     - 共有しない
     - KPMの状態のメンバー
   * - なし (``komega_expm``, ``komega_ss``, ``komega_math``)
     - ---
     - ---
     - ---
     - ``komega_expm`` はすでに提案の性質を持つ. 状態は呼び出し側のオブジェクトである

比較のために述べると, サンプルアプリケーションは自身の状態をモジュール ``shiftk_vals`` に持っている
(ハミルトニアン, 右辺, namelistの値, ``libshiftk`` のエラーコード).
これはアプリケーションの状態であり, この設計の対象外である.
``libshiftk`` は, 状態オブジェクトが対応すべき呼び出し側の1つである.

同時に進行できる計算の組み合わせ
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - 組み合わせ
     - 3.0.0での結果
   * - 同じシフトソルバーの2つの求解
     - 2つ目の ``*_init`` でプログラムが終了する. ``ALLOCATE`` の実行時エラー (実行)
   * - ``komega_bicg`` と ``komega_cocg``. ``komega_cg_r`` と ``komega_cg_c``
     - 同じ. ``komega_vals_c`` / ``komega_vals_r`` を共有するため (前者の組を実行)
   * - 実数と複素数のシフトソルバー (例: ``komega_cg_r`` と ``komega_bicg``)
     - 同じ. どちらも ``komega_parameter`` の ``lz_conv`` を割り付けるため (実行)
   * - シフトソルバーが進行中に ``komega_bbicg_init``
     - ステータスコード7で正常に拒否され, 何も変更されない (実行)
   * - ブロックソルバーが進行中に, シフトソルバーの ``*_init``
     - プログラムが終了する. ``lz_conv`` が割り付け済みのため (実行)
   * - 2つのブロック求解
     - 2つ目の ``komega_bbicg_init`` がステータスコード7を返す (ソース)
   * - 2つのKPMの計算
     - 2つ目の ``komega_kpm_init`` が, 全プロセスでステータスコード4を返す (ソース)
   * - シフトソルバーの求解の途中での, KPMまたは時間発展
     - 動作する. シフトソルバーの結果は最後のビットまで変わらない (実行)
   * - 複数の時間発展
     - 動作する. それぞれが ``basis``, ``rwork``, ``iwork`` を持つ (ソース. ``komega.h`` に記載がある)

まとめると, ``komega_parameter`` を使う5つのソルバーの求解は, 1つのプロセス内に高々1つしか存在できない
(``--enable-threadsafe`` ではスレッドごとに1つ).
この5つのうち, 衝突をステータスで報告するのはブロックソルバーだけで, 4つのシフトソルバーはプログラムを終了させる.
これらと独立なKPMも, 2つ目のKPMの計算をステータスで報告する.

メモリ: 誰が何を所有するか
~~~~~~~~~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 35 35

   * - データ
     - 所有者
     - 備考
   * - 残差ベクトル ``v2`` (および ``v4``), 積 ``v12`` (および ``v14``). 長さ ``ndim``
     - 呼び出し側
     - ``*_update`` のたびに渡される. ライブラリは呼び出しをまたいでこれらへのポインターを保持しない.
       ``*_update`` は ``v12`` (``v14``) を作業領域として上書きする
   * - 射影した解 ``x(nl, nz)`` と射影した残差 ``r_l(nl)``
     - 呼び出し側
     - ``x`` はライブラリが呼び出し側の配列に足し込む. ``r_l`` は呼び出し側が設定する
   * - 1つ前の残差 ``v3`` (``v5``), ``p``, ``pi``, リスタート用の履歴
     - ライブラリ
     - ``*_init`` の中で ``STAT`` なしで割り付ける. 割り付けに失敗するとプログラムが終了する.
       ブロックソルバーは ``STAT`` 付きで割り付け, ステータスコード7を返す
   * - 呼び出し側のリスタートデータ (``alpha_save``, ``beta_save``, ``r_l_save``, ``z_seed``, ``v12``, ``v14``)
     - 呼び出し側
     - ``*_getcoef`` / ``*_getvec`` で呼び出し側の配列に写し, ``*_restart`` で再び写し入れる
   * - 時間発展の ``basis``, ``rwork``, ``iwork``
     - 呼び出し側
     - これが状態のすべてである. 配置は ``komega_expm.F90`` に書かれている
   * - ``komega_bicg_solve`` (``komega_wrap.h``) のベクトルとリスタートデータ
     - ラッパー (``malloc`` / ``free``). 構造体 ``komega_bicg_state`` は呼び出し側のもので,
       ``komega_bicg_state_free`` で解放する
     - 構造体は, 全プロセスが新しいものを確保できたときにだけ置き換えられる

MPI
~~~

- ライブラリは ``MPI_Init``, ``MPI_Finalize``, ``MPI_Comm_dup``, ``MPI_Comm_free``, ``MPI_Abort`` を呼ばない.
  呼ぶのは ``MPI_Allreduce`` だけである (``komega_math.F90``, ``USE mpi``).
- コミュニケーターは ``*_init`` / ``*_restart`` の省略可能な引数で, Fortranのハンドルである
  (``INTEGER``. Cからは ``MPI_Comm_c2f(comm)`` を入れた ``int`` へのポインター, もしくは ``NULL``).
  シフトソルバーとブロックソルバーは ``komega_parameter`` に, KPMは ``kpm_comm`` に,
  時間発展は ``iwork(9)`` に保存する.
  ライブラリはこれを借りるだけである. 呼び出し側は ``*_finalize`` まで有効に保たなければならない.
- ``--with-mpi`` なしでビルドしたライブラリは, コミュニケーターの引数を受け取って無視する.
  ライブラリには, どうビルドされたかやバージョンを返すルーチンがない.
- ベクトルの分散は呼び出し側が行い, ライブラリはスカラーだけを縮約する.
  1つのプロセスのデータによってルーチンが止まる場合, 次の箇所では, どのプロセスもルーチンを抜ける前にその判断が縮約される.
  シフトソルバーとブロックソルバーの ``*_update`` での非有限値 (``komega_finite_all``).
  ``komega_bbicg_init`` の引数と割り付け. ``komega_kpm_init`` と時間発展のルーチンの引数.
  ``komega_wrap.h`` での大きさと割り付け (``komega_agree_``).
  ``STAT`` のない割り付け (``*_restart`` から呼ばれる場合を含むシフトソルバーの ``*_init``, および ``komega_kpm_init`` の ``kpm_vold``) は対象外である.
  そこで失敗すると, 1つのプロセスだけが終了し, 他は先に進む.

スレッド
~~~~~~~~

- 既定のビルド: モジュール変数は全スレッドで共有される.
  ``komega_parameter`` を使う5つのソルバーを2つのスレッドから呼ぶとデータ競合になる (ソース).
- ``--enable-threadsafe`` (実験的. 3.0.0の時点ではCIでビルドしていない): モジュール変数が ``THREADPRIVATE`` になる.
  ただし3.0.0では ``komega_parameter`` の ``lmpi`` が例外で (:ref:`上の一覧 <solverstate_inventory>`), 共有されたままだった (ソース).
  コミュニケーターを渡すかどうかが全スレッドで同じであれば, スレッドごとに1つの求解が可能だった.
  どの ``*_init`` も ``lmpi`` に書き込むので, コミュニケーターを渡す求解と渡さない求解を2つのスレッドで行うと互いの縮約を乱し
  (3.0.0のあとで実測: 2つの ``*_init`` の順序によって, 誤った解になるか, 無効なコミュニケーターで ``MPI_Allreduce`` が呼ばれる),
  2つの ``*_init`` が同時に実行されると, 形式上は ``lmpi`` についてのデータ競合だった.
  3.0.0のあとで ``lmpi`` を指示行に追加し, CIでこのオプションをビルドして, スレッドごとに1つの求解を実行している
  (``test/test_threadsafe.F90``. 4つのシフトソルバーと, コミュニケーターを渡す求解と渡さない求解の組).
  状態はスレッドに結び付く. 1つの求解の ``init``, ``update``, ``finalize`` は同じスレッドで実行しなければならない.
  1つのスレッドで2つの求解を持つことは, やはりできない.

リスタートデータ
~~~~~~~~~~~~~~~~

ライブラリはファイル形式を定めていない. シフトソルバーのリスタートデータは呼び出し側の配列である.
すなわち, 実行済みの反復回数, ``alpha_save`` と ``beta_save`` (反復ごとに1つ),
``r_l_save(nl, iter)``, ``z_seed``, ベクトル ``v2``, ``v12`` (BiCGではさらに ``v4``, ``v14``) である.
``*_restart`` はスカラーを再生する. これにより, 行列ベクトル積なしで新しいシフトでの解も得られる.
ディスク上の形式は呼び出し側のものである. ``komega_wrap.h`` の構造体 ``komega_bicg_state``,
ShiftKの ``TriDiagComp.dat`` と ``ResVec.dat``, :math:`{\mathcal H}\Phi` のファイルがそれに当たる.
ブロックソルバー, KPM, 時間発展にはリスタートがない.

リリース済みのインターフェースが固定しているもの
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- 42個のCのシンボルと, その引数(すべて参照渡し, 大きさは ``int``, 省略可能なコミュニケーター), ``status`` の意味.
- インストールされる8つのFortranモジュール
  (``komega_cg_r``, ``komega_cg_c``, ``komega_cocg``, ``komega_bicg``, ``komega_kpm``, ``komega_ss``, ``komega_expm``, ``komega_bbicg``)
  と, その公開ルーチン.
- ``komega_wrap.h`` と ``komega_expm_wrap.h`` の型と関数.
- 固定して **いない** もの: モジュール ``komega_parameter``, ``komega_vals_*``, ``komega_vecs_*``, ``komega_math``, ``komega_bbicg_vals``.
  これらの ``.mod`` ファイルはインストールされないので, Fortranのプログラムからは使えない.
  ただし, その変数は ``libkomega.so`` の公開シンボルになっており (gfortranでは ``__komega_*_MOD_*`` の形の40個),
  ``libkomega_block.so`` はそのうち3つ (``comm``, ``lmpi``, ``lz_conv``) と ``komega_math`` のルーチンを参照している.
  1つのインストール先の4つのライブラリは, 同じリリースのものでなければならない.
- 共有ライブラリのバージョン: ``libkomega`` は 1:0:1 (``libkomega.so.0``), 他の3つは 0:0:0.
- 大きさは ``int`` (32ビット) である. ベクトルの局所次元は :math:`2^{31}-1` までに限られる.

.. _solverstate_experiments:

実験
~~~~

``doc/design/state_exp.c`` は, 上に挙げた呼び出し方を1プロセスに1ケースずつ行う.
``doc/design/run_experiments.sh`` が, インストール済みのライブラリに対してこれをビルドし実行する.
バージョン3.0.0での結果 (逐次ビルド, gfortran 13.3.0, OpenBLAS):

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - ケース
     - 観察結果
   * - ``twice``
     - 2回目の ``komega_bicg_init``: "Attempting to allocate already allocated variable 'z'", 終了ステータス2
   * - ``bicg_cocg``
     - BiCGの求解中の ``komega_cocg_init``: ``komega_cocg.F90`` で同じエラー
   * - ``cgr_bicg``
     - ``komega_cg_r`` の求解中の ``komega_bicg_init``: ``lz_conv`` について同じエラー
   * - ``bicg_block``
     - BiCGの求解中の ``komega_bbicg_init`` は ``status`` (-1, 7, 0) を返し, ``komega_bicg_finalize`` の後は成功する.
       ブロック求解中の ``komega_bicg_init`` はプログラムを終了させる
   * - ``finalize_only``
     - ``init`` なしの ``komega_bicg_finalize``: "Attempt to DEALLOCATE unallocated 'z'", 終了ステータス2
   * - ``nested``
     - ある ``komega_bicg_solve`` の行列ベクトル積の中から別の ``komega_bicg_solve`` を呼ぶ:
       内側の ``init`` がプログラムを終了させる
   * - ``fail_lowlevel``
     - コード5 (NaN) で止まった更新の後, ``finalize`` なしで ``init`` を呼ぶとプログラムが終了する.
       失敗した求解は状態を割り付けたまま残す
   * - ``fail_then_solve``
     - 必ず ``finalize`` を呼ぶ ``komega_bicg_solve`` の場合: コード5で止まった求解に続けて別の行列を解くと,
       直接解と :math:`1.7\times10^{-16}` 以内で一致する
   * - ``with_kpm_expm``
     - BiCGの求解の途中でKPMの計算と時間発展を行う: どちらも正常に終了し, BiCGの結果は
       同じ求解を単独で行った結果と一致し (差は0), 直接解とも :math:`4.9\times10^{-16}` 以内で一致する
   * - ``handle_roundtrip``
     - :ref:`solverstate_handle` を参照

.. code-block:: bash

   $ sh doc/design/run_experiments.sh install_dir "-llapack -lblas"

``install_dir`` は逐次ビルドのインストール先である (相対パスは, 呼び出したディレクトリから解釈される).
このスクリプトは ``handle_roundtrip`` (表の最後の行) もビルドして実行する.

.. _solverstate_problems:

現在の設計の制約
----------------

1. **1プロセスに求解は1つ.** アプリケーションは, 2つの演算子(または2つの右辺)のグリーン関数を同時に進めることができない.
   別の求解の行列ベクトル積の中でシフトソルバーを使うこともできない (ケース ``nested``).
   この制限はインターフェースからは見えず, プログラムはコンパイラーの実行時ライブラリの中で終了する.
2. **失敗の後には必ず** ``finalize`` **が要る.** 破綻や非有限値の後も状態は割り付けられたまま残る.
   呼び出し側が自身のエラー経路(PythonやC++の例外, 途中の ``return``)で ``*_finalize`` を呼ばずにループを抜けると,
   次の ``*_init`` でプログラムが終了する (ケース ``fail_lowlevel``).
   ``*_init`` なしの ``*_finalize`` でも終了する (ケース ``finalize_only``) ので, 無条件に後始末を呼ぶこともできない.
3. **シフトソルバーとKPMは割り付けの失敗を報告しない** (``STAT`` なしの ``ALLOCATE``).
   シフトソルバーの ``*_init`` には, それを報告するための ``status`` 引数がない.
4. **コミュニケーターが計算ではなくプロセスの属性になっている.** シフトソルバーとブロックソルバーの縮約がどのコミュニケーターを使うかは,
   最後に呼ばれた ``*_init`` で決まる.
5. **スレッド.** 既定のビルドは2つのスレッドから呼べない. スレッドセーフのビルドは求解をスレッドに結び付け, 3.0.0ではテストもされていなかった
   (3.0.0のあとで, 4つのシフトソルバーを複数のスレッドで実行するテストをCIに加えた).
6. **コールバックがエラーを報告できない.** ``komega_matvec_fn`` と ``komega_project_fn`` の戻り値は ``void`` である.
   積の計算に失敗したアプリケーションは, わざとNaNを作るか, プログラムを終了させるしかない.
7. **ハンドルだけを足しても解決しない.** モジュール変数を指すだけのオブジェクトを追加しても,
   2つのオブジェクトは同じ変数を共有する. 状態そのものを移さなければならない.
8. **ベクトルの置き場所が暗黙である.** すべてのベクトルはホストの配列で, ライブラリはそれにBLASを適用する.
   ベクトルがどこにあるかをインターフェースが述べていない. デバイス用のバックエンドにはこれが必要になる (:ref:`solverstate_vectors`).
9. **大きさ.** 次元が ``int`` である. また, ライブラリのバージョンやMPI対応の有無を問い合わせるルーチンがない.

.. _solverstate_options:

設計案
------

A. **モジュール変数を維持する.** 制限を文書化し, ``init`` がプログラムを終了させる代わりにエラーを返すようにする.
B. **Fortranの派生型が状態を保持する.** ソルバーごとに1つの型を設け, 割り付け可能な成分を持たせる.
   すべてのルーチンは第1引数にそのオブジェクトを取る. モジュール変数は残らない.
C. **Bの派生型の上に, C向けの不透明ハンドルを設ける.** Cは, ライブラリだけが解釈できるポインターを受け取る.
   Fortranのプログラムは型を直接使う.
D. **状態を呼び出し側の作業配列に置く.** 現在の ``komega_expm`` と同じ方式である (``rwork``, ``iwork``, ``basis``).

.. list-table::
   :header-rows: 1
   :widths: 22 18 20 20 20

   * - 項目
     - A (モジュール変数)
     - B (派生型)
     - C (Bの上のハンドル)
     - D (呼び出し側の配列)
   * - 独立した計算, 1つのスレッドでの交互実行
     - 不可
     - 可
     - 可
     - 可
   * - スレッドごとに1つの計算
     - ``THREADPRIVATE`` のときだけ. スレッドに結び付く
     - 可. オブジェクトは独立
     - 可
     - 可
   * - CとFortranの相互運用
     - 現在と同じ
     - Fortranのみ. 割り付け可能な成分を持つ型は相互運用可能でない
     - Cはハンドル, Fortranは型を通して使う
     - 現在と同じ (ふつうの配列)
   * - 誰が確保し解放するか
     - ライブラリ. ``init`` / ``finalize`` で
     - ライブラリ. ルーチンで解放する. 局所オブジェクトはスコープを抜けると自動的に解放される
     - ライブラリ. ``create`` / ``destroy``
     - 呼び出し側. 大きさは呼び出し側が計算する
   * - 割り付け失敗の報告
     - 新しい引数が必要
     - 生成ルーチンのステータス
     - ``create`` のステータス
     - ライブラリ内では不要
   * - コミュニケーター
     - プロセスに1つ
     - オブジェクトごと
     - オブジェクトごと
     - オブジェクトごと (``iwork`` の中)
   * - ブロックソルバー, 列数の変化 (`#41 <https://github.com/issp-center-dev/Komega/issues/41>`_)
     - 可能
     - 自然 (成分の大きさが変わる)
     - 自然
     - 扱いにくい. 実行中に大きさが変わる
   * - デバイスメモリ (`#46 <https://github.com/issp-center-dev/Komega/issues/46>`_)
     - デバイス上の状態もプロセスに1つ
     - 成分が置き場所を表す. バッファは別個のポインターとして持つ
     - 同じ. Cからは見えない
     - ライブラリ内部の配置に合わせたデバイスバッファを, 呼び出し側が確保することになる
   * - Python (`#40 <https://github.com/issp-center-dev/Komega/issues/40>`_)
     - プロセスで進行中のオブジェクトは1つ (現在の ``python/komega.py`` が強制している)
     - ``ctypes`` から呼べない
     - オブジェクトごとに ``void *``. ``__del__`` / コンテキストマネージャーで解放
     - 可能. NumPy配列を作業領域にする
   * - 3.0.0との互換性
     - 完全
     - 旧ルーチンを層として残す (後述)
     - 同じ
     - 旧ルーチンを層として残す
   * - 呼び出し側を壊さずに内部の配置を後から変えられるか
     - 可
     - 可. 成分が ``PRIVATE`` であれば
     - 可
     - 不可. 大きさと配置がインターフェースの一部になる
   * - ソルバーの変更量
     - 小さい
     - モジュール変数の参照がすべて成分の参照になる
     - Bに薄い層を加える
     - Bと同程度

.. _solverstate_proposal:

推奨する構成
------------

**BとCの組み合わせ** を推奨する. 各ソルバーの状態はFortranの派生型とする.
Fortranの呼び出し側は型を, Cの呼び出し側はそれから作った不透明ハンドルを使う.
3.0.0のルーチンは, ライブラリがそのために1つだけ保持するオブジェクトの上の薄い層として残す.

理由:

- B+Cでは状態がモジュール変数の外に移り (制約7), 他の項目はすべてこれを必要とする.
  Aではそうならない. Dでも状態は移るが, これについては次に述べる.
- Dは単純で魅力があり, すでに使われている箇所 (``komega_expm``) ではそのまま維持する.
  しかし, シフトソルバーは ``itermax`` とともに大きくなる履歴を持ち, ブロックソルバーは幅が変わるようになる
  (`#41 <https://github.com/issp-center-dev/Komega/issues/41>`_). 配置を公開すると, それを固定してしまう.
- Bなしのハンドルや, モジュール変数を指す整数ハンドルの登録表では, グローバルな状態が残る.
- 不透明ハンドルは, 現在使っているコンパイラーで動作する (:ref:`solverstate_handle`).

層
~~

.. list-table::
   :header-rows: 1
   :widths: 6 30 64

   * - 層
     - 名前
     - 内容
   * - 0
     - 核
     - 漸化式. 引数として渡された状態オブジェクトに対して書く. モジュール変数はない.
       縮約はオブジェクトのコミュニケーターを受け取る
       (``komega_math`` にはすでにそのようなルーチンがある. KPMと時間発展が使っている ``komega_zdotc_comm`` など)
   * - 1
     - 状態を明示するreverse communication (新規)
     - オブジェクトに対する ``create`` / ``restart`` / ``step`` / 問い合わせ / ``destroy``.
       現在のルーチンに引数を1つ加え, すべてにステータスを返させたもの
   * - 2
     - 3.0.0のルーチン (維持)
     - ``komega_bicg_init`` など. 名前, 引数, ステータスは変えない.
       各ソルバーのモジュールが, これらのためのオブジェクト(「既定の状態」)を1つ保持し, それに対して層1を呼ぶ
   * - 3
     - コールバック駆動のインターフェース (`#39 <https://github.com/issp-center-dev/Komega/issues/39>`_)
     - 演算子の記述(積, 射影, コンテキスト, コミュニケーター)を1つ用意し, 複数の手法で使う.
       ``komega_wrap.h`` は残し, 層1の上に書き直す

移行後に状態を保持するモジュール変数は, 層2の既定の状態だけである.
これは旧ルーチンを通して始めた計算の状態であり, 旧ルーチンはその引数の形から1つしか持てない.
層1と層3のオブジェクトがこれを参照することはない. ``--enable-threadsafe`` では現在と同様に ``THREADPRIVATE`` とする.

Fortranでの素描 (提案であり, 既存のインターフェースではない)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: fortran

   ! PROPOSAL - these names do not exist in Komega 3.0.0
   USE komega_bicg_solver_mod, ONLY : komega_bicg_solver, komega_bicg_create, &
   &                                  komega_bicg_step, komega_bicg_destroy
   TYPE(komega_bicg_solver) :: s1, s2      ! components are PRIVATE
   INTEGER :: st1(3), st2(3), info
   !
   ! comm is OPTIONAL as in the routines of 3.0.0: it is omitted in both calls in a serial program
   CALL komega_bicg_create(s1, ndim1, nl, nz, x1, z, itermax, threshold, info, comm)
   IF(info /= 0) STOP 1                    ! e.g. no memory; nothing is left allocated
   CALL komega_bicg_create(s2, ndim2, nl, nz, x2, z, itermax, threshold, info, comm)
   IF(info /= 0) STOP 1                    ! (a routine which returns instead destroys s1 first)
   !
   st1 = 0; st2 = 0
   DO WHILE (st1(1) >= 0 .OR. st2(1) >= 0)
      IF(st1(1) >= 0) THEN                 ! one iteration of the first problem
         ! (the caller fills r_l1, v12a = H1 v2a and v14a = H1^dagger v4a here)
         CALL komega_bicg_step(s1, v12a, v2a, v14a, v4a, x1, r_l1, st1)
      END IF
      IF(st2(1) >= 0) THEN                 ! one iteration of the second problem
         ! (the same with H2 for r_l2, v12b and v14b)
         CALL komega_bicg_step(s2, v12b, v2b, v14b, v4b, x2, r_l2, st2)
      END IF
   END DO
   CALL komega_bicg_destroy(s1)            ! allowed in every state, also twice
   CALL komega_bicg_destroy(s2)

この型はポインター成分を持たず, 正しさのためにファイナライザーを必要としない.
局所オブジェクトの割り付け可能な成分は, オブジェクトがスコープを抜けるときに言語の規則で解放される.

Cでの素描 (提案であり, 既存のインターフェースではない)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: c

   /* PROPOSAL - these names do not exist in Komega 3.0.0 */
   typedef struct komega_bicg_solver komega_bicg_solver;   /* opaque */

   komega_bicg_solver *s1 = NULL, *s2 = NULL;
   int st1[3] = {0}, st2[3] = {0};

   /* returns 0, or a negative code (argument, memory); *s stays NULL on failure.
      comm_or_NULL: pointer to the Fortran handle of the communicator; NULL in a serial program */
   if (komega_bicg_create(&s1, ndim1, nl, nz, x1, z, itermax, threshold, comm_or_NULL) != 0) return 1;
   if (komega_bicg_create(&s2, ndim2, nl, nz, x2, z, itermax, threshold, comm_or_NULL) != 0) {
     komega_bicg_destroy(&s1);   /* the only clean-up needed on an error path */
     return 1; }

   while (st1[0] >= 0 || st2[0] >= 0) {
     if (st1[0] >= 0) { /* r_l, H v, H^dagger v of problem 1 */
       komega_bicg_step(s1, v12a, v2a, v14a, v4a, x1, r_l1, st1); }
     if (st2[0] >= 0) { /* the same for problem 2 */
       komega_bicg_step(s2, v12b, v2b, v14b, v4b, x2, r_l2, st2); }
   }
   komega_bicg_destroy(&s1);   /* sets s1 = NULL; a NULL handle is ignored */
   komega_bicg_destroy(&s2);

1種類のハンドル型 ``komega_solver`` に対する ``komega_create`` / ``komega_solve`` / ``komega_destroy`` という総称的な形は,
層3に属する. そこではハンドルが演算子の記述と手法を保持し, 層1のソルバーごとのオブジェクトを使って実装される.
Cで層1を公開するか, 層3だけにするかは, レビューで決める点である (:ref:`solverstate_decisions` の項目2).

なお, ``komega_wrap.h`` にはすでに ``komega_bicg_state`` という名前の構造体(呼び出し側のリスタートデータ)がある.
そのため新しいオブジェクトには別の語が必要で, ここでは "solver" を使っている.

.. _solverstate_handle:

ハンドルの作り方
~~~~~~~~~~~~~~~~

``create`` は派生型へのポインターを割り付け (``STAT`` 付きの ``ALLOCATE``), その ``C_LOC`` を返す.
他のルーチンは ``TYPE(C_PTR)`` を値で受け取り, ``C_F_POINTER`` でオブジェクトを得る.
``destroy`` はそのポインターの ``DEALLOCATE`` で解放する.
ライブラリの中にハンドルの表は持たない. 表は, ロックを必要とする新たなグローバル状態になるためである.

``doc/design/handle_roundtrip.F90`` と ``handle_roundtrip.c`` は, 割り付け可能な成分を持つ型でこれを行う.
gfortran 13.3.0 で ``-fcheck=all`` を付けて実行した結果, 2つのオブジェクトは独立しており,
1つ目を破棄しても2つ目は壊れず, 生成と破棄を100000回繰り返しても, エラーもvalgrindが報告するリークもなかった
(valgrindがインストールされていれば, ``run_experiments.sh`` がこのプログラムをvalgrindの下で実行する).
gfortranのマニュアルは, この用途での ``C_LOC`` と ``C_F_POINTER`` の使い方を説明している [gfortran-cptr]_.
一方, gfortranのメーリングリストには, ``C_F_POINTER`` で得たポインターを通した解放がすべてのコンパイラーで動くわけではなかった,
という報告がある [gfortran-roundtrip]_.
この方式は, 対応する各コンパイラー(gfortran, Intel, 対象とする計算機のコンパイラー)でのテストに含める必要がある.
ここで実行したのはgfortranだけである.

.. _solverstate_states:

オブジェクトの状態 (提案)
-------------------------

.. list-table::
   :header-rows: 1
   :widths: 16 44 40

   * - 状態
     - 入る契機
     - 次に許されるもの
   * - (なし)
     - 宣言 (Fortran), ``NULL`` のハンドル (C). ``destroy``. 失敗した ``create`` または ``restart``
     - ``create``, ``restart``. ``destroy`` (何もしない)
   * - READY
     - ``create``. もしくは, 再生した状態が未収束だった ``restart``
     - ``step``, 問い合わせ, ``destroy``
   * - RUNNING
     - ``status(1) > 0`` を返した ``step``
     - ``step``, 問い合わせ, ``destroy``
   * - STOPPED
     - ``status(1) < 0`` でコード0 (収束) または1 (``itermax``) を返した ``step`` または ``restart``
     - 問い合わせ (``getcoef``, ``getvec``, ``getresidual``), ``destroy``. ``step`` は同じ ``status`` を再び返す
   * - FAILED
     - コード :math:`\geq 2` (破綻, 非有限値, 将来はブロックの線形従属) を返した ``step`` または ``restart``.
       もしくはコールバックが報告したエラー (層3)
     - 失敗の前に保存された分の問い合わせ, ``destroy``. ``step`` は同じ ``status`` を再び返す

規則:

- ``create`` と ``restart`` は(なし)の状態から始める. どちらも, 完全に成功するか,
  (不正な引数, メモリ不足の場合) ステータスを返し, 何も割り付けずにオブジェクトを(なし)の状態に残すかのどちらかである.
- ``destroy`` はどの状態でも有効で, 呼び出し側のエラー経路で必要な後始末はこれだけである.
  その後オブジェクトは(なし)の状態になり, 同じ変数を再び ``create`` に渡せる.
- 現在の状態で許されない呼び出しは, ステータス (引数エラー) を返し, 何も変更しない.
  特に, (なし)の状態にないオブジェクトに対する ``create`` や ``restart`` は, そのオブジェクトをそのまま残す.
  プログラムを終了させる呼び出しはない.
- ``x`` は呼び出し側の配列であり, 3.0.0と同じに扱う. ある反復の更新の前に検出された失敗では,
  最後に完了した反復での値のまま残る.
- 層2のルーチンは, 2つの実行時エラー(2回目の ``init``, ``init`` なしの ``finalize``)を含めて, 現在の挙動を保つ.
  ただし, レビューでこれらを無害な操作に変えると決めた場合はその限りでない
  (2回目の ``init`` は前の状態を解放し, 単独の ``finalize`` は何もしない. :ref:`solverstate_decisions` の項目4).

.. _solverstate_errors:

エラー
~~~~~~

- ``status(1:3)`` とコード0から7の意味は, 層1と層2で保つ (層3については :ref:`solverstate_decisions` の項目14).
  新しい状況には新しいコードを割り当てる.
  これまでライブラリが報告できなかったものには, ``komega_wrap.h`` のコード (-1 引数, -2 メモリ) を使う.
- 層3のコールバックは ``int`` を返す (成功は0). どれかのプロセスが返した非ゼロの値は,
  どのプロセスも求解を抜ける前にコミュニケーター上で縮約される. オブジェクトはFAILEDになり,
  その値は「コールバックが失敗した」というコードとともに呼び出し側に返る.
  ``komega_wrap.h`` の ``void`` のコールバックはそのまま残す.
- 層1ではループは呼び出し側のものである. 1つのプロセスだけで起きた失敗のために, 小さな集団ルーチン
  (現在の ``komega_wrap.h`` の ``komega_agree_`` を公開したもの) を用意し,
  全プロセスがループを抜ける前に同じ判断をできるようにする.
- ライブラリのバージョンと, MPI付きでビルドされたかどうかを問い合わせるルーチンを追加する.
  呼び出し側は, 最初の求解の前に不一致を検出できる.

MPI (提案)
----------

- ライブラリはMPIを初期化も終了もせず, コミュニケーターを複製しない. これは変えない.
- コミュニケーターはオブジェクトの属性とする. 借用であり, 呼び出し側が ``destroy`` まで有効に保つ.
  ``destroy`` はMPIの呼び出しをしないので, オブジェクトは ``MPI_Finalize`` の後でも破棄できる.
- オブジェクトごとに異なるコミュニケーターを使ってよい. たとえば ``MPI_COMM_WORLD`` を2つに分け, それぞれで別の問題を解ける.
- あるオブジェクトのコミュニケーターに属する全プロセスは, そのオブジェクトの同じルーチンを同じ順序で呼ぶ (現在と同じ).
  *異なる* オブジェクトの呼び出しは, 1つのスレッド上で交互に行ってよい.
  2つのオブジェクトが同じコミュニケーターを使う場合は, その全プロセスが同じ順序で交互に呼ぶ.
  1つのコミュニケーター上の縮約は, 呼び出しの順序で対応付けられるためである (:ref:`solverstate_decisions` の項目6).
  コミュニケーターに共通のプロセスがないオブジェクトの間には, この制約はない.
  異なる2つのコミュニケーターがプロセスを共有する場合は, それらのプロセスも2つのオブジェクトを同じ順序で呼ぶ.
  ブロッキングの縮約は, そのコミュニケーターの他のプロセスが参加するまで完了しないことがあるので, 逆の順序で呼ぶと永久に待つことがある.
- 逐次ビルドのライブラリにコミュニケーターを渡した場合, 層2ではこれまでどおり受け取る (互換性).
  層1と層3では引数エラーとする. 縮約が黙って局所的になってしまうためである.
  同じ理由で, MPIビルドのライブラリは, 層1と層3では, MPIが初期化されているのにコミュニケーターのないオブジェクトを拒否する.
  ただし, 計算がプロセス内に閉じていると呼び出し側が明示した場合を除く. このために必要なMPIのルーチンは ``MPI_Initialized`` だけである.
- Cのインターフェースは, Fortranのハンドル (``MPI_Comm_c2f`` による ``int``) のままとする.
  ``komega.h`` が ``mpi.h`` を必要としないようにするためである.
  ``MPI_Comm`` を受け取るインライン関数は, ラッパーのヘッダーに置いたままにする.

スレッド (提案)
---------------

次の場合を区別する.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - 場合
     - 規則
   * - 複数のオブジェクトを1つのスレッドが順に使う
     - 常に可. 実装の最初の段階の受け入れ試験である
   * - 異なるオブジェクトを異なるスレッドが同時に使う
     - どのビルドでも可 (``--enable-threadsafe`` は不要). コールバックとBLASがスレッドセーフであることが条件.
       MPIでは, MPIライブラリを ``MPI_THREAD_MULTIPLE`` で初期化し, オブジェクトごとに異なるコミュニケーターを使う.
       1つのコミュニケーター上の集団操作を同時に実行してはならないためである
   * - 1つのオブジェクトを2つのスレッドが同時に使う
     - 不可. 呼び出し側が直列化する. ライブラリがルーチンの内部でOpenMPを使うのは現在と同じ
   * - 3.0.0のルーチン (層2)
     - プロセスの中で, ソルバーのモジュールごとに求解は1つ. ``--enable-threadsafe`` ではスレッドごと
       (現在は, ``komega_parameter`` を使う5つのソルバーを合わせて1つ. :ref:`solverstate_compat` を参照)

.. _solverstate_vectors:

ベクトル, ブロック, デバイスメモリ
----------------------------------

大きさと列
~~~~~~~~~~

- 新しいルーチンは, 局所次元を64ビット整数で受け取る. 最初の実装では :math:`2^{31}-1` を超える値を拒否してよい
  (使用するBLASの大きさが32ビットのため) が, 引数の形を後から変えずに済む.
- ベクトルのブロックは, 局所次元, 整合寸法(leading dimension), *現在の* 列数で記述する.
  現在の列数は初期値より小さくなりうる (`#41 <https://github.com/issp-center-dev/Komega/issues/41>`_).
  オブジェクトが, 現在の列から元の右辺への対応を保持する.
- 複数列への一括の積と, 列ごとの代替経路 (`#44 <https://github.com/issp-center-dev/Komega/issues/44>`_) は層3のコールバックであり,
  オブジェクトにはそれ以上のものを要求しない.
- 射影: 現在と同じく, 呼び出し側が ``r_l`` を与える (層1) か, 射影のコールバックを与える (層3).
  射影された量 (``x``, ``r_l``, ``p``, 漸化式のスカラー, リスタートの履歴) は小さく, 常にホストのメモリに置く.

大きなベクトルとその置き場所
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

大きなベクトルは, 呼び出し側の ``v2``, ``v12`` (``v4``, ``v14``) と, オブジェクトの ``v3`` (``v5``) である.
ソルバーがこれらに対して行う操作は, コピー, スケーリング, ``axpy`` 型の更新, 内積 (プロセス間の縮約を含む),
ノルムと非有限値の検査, およびブロックソルバーでのグラム行列と小さな行列との積だけである.
これらの操作を1つの内部インターフェース(「ベクトルバックエンド」)の背後にまとめ, オブジェクトごとに選ぶことを提案する.

- **ホストバックエンド** (既定. CPUのビルドではこれだけ): ホストの配列に対するBLAS. 現在のコードそのものである.
- **デバイスバックエンド** (`#46 <https://github.com/issp-center-dev/Komega/issues/46>`_): 同じ操作を, デバイスメモリ上のバッファに対して行う.
  ``libkomega_ss``, ``libkomega_expm``, ``libkomega_block`` と同様に別のライブラリとしてビルドする.
  これにより, ``libkomega`` の依存はBLASだけのままになり, CPUのみのインストールにGPUへの依存が入らない.

置き場所と同期の規則:

1. 大きなベクトルはそれぞれ, オブジェクトの寿命を通して1つの宣言された置き場所(ホスト, もしくは1つのデバイス)を持つ.
   ``create`` で決まり, 問い合わせることができる.
2. ライブラリは, ホストとデバイスの間で大きなベクトルを暗黙に転送しない.
   ホストバックエンドでデバイス上の積を使う場合 (`#45 <https://github.com/issp-center-dev/Komega/issues/45>`_ の例) の転送は,
   呼び出し側の積の中のものであり, 呼び出し側が責任を持つ.
3. デバイスバックエンドでは, ``step`` に渡すベクトルはデバイス上のバッファであり, 積は結果をデバイス上に書く.
   ライブラリがホストに返すのは小さな量 (内積, ``status``, ``x``) だけである.
   ``getvec`` とリスタートは, 要求されたときにベクトルをホストへ写す. ベクトル全体の転送はこれだけである.
4. デバイス上の確保の失敗は, ホストでの確保の失敗と同じく ``create`` が報告する.
   ``destroy`` はどの状態でもデバイス上のバッファを解放する.
5. デバイスバックエンドのオブジェクトは, 演算が実際にデバイス上で実行されることを ``create`` で検証し
   (OpenMPでは, ``target`` 領域の中で評価した ``omp_is_initial_device()``), そうでなければエラーを返す.
   黙ってホストで実行されたものを, デバイスでの実行として報告することはない.

デバイスに関する部分が依拠している, 文書から得た事実:

- OpenMPには, デバイス上にメモリを確保し, ホストの領域と対応付けるルーチンがある
  (``omp_target_alloc``, ``omp_target_associate_ptr``, ``omp_target_is_present``, ``omp_target_memcpy``) [libgomp-devmem]_.
  したがって, オブジェクトのバッファを明示的なポインターとして保持できる.
- 割り付け可能な成分を持つ派生型のFortranオブジェクトのマッピングは, GOMPプロジェクトの実装状況 [gomp-status]_ によれば,
  GCCではバージョン15より前には対応していなかった.
  このため, この設計では状態オブジェクトをマップ **しない**. オブジェクトはホストに置き, デバイス上のバッファを別個のメンバーとして持つ.

デバイスに関する部分は一切実行していない. `#46 <https://github.com/issp-center-dev/Komega/issues/46>`_ で検証する方針である.

.. _solverstate_compat:

バージョン3.0.0との互換性
-------------------------

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - 項目
     - 約束すること
   * - Cのシンボルと引数
     - 42個のシンボルを, 同じ引数のまま残す. 3.x系列では何も削除しない
   * - ``status``
     - 同じ状況で同じ値を返す. 新しいコードは, これまで報告できなかった状況にだけ使う
   * - Fortranのソース
     - インストールされる8つのモジュールを使うプログラムは, 変更なしでコンパイルできる. モジュール名と公開ルーチンは残す
   * - ``komega_wrap.h``, ``komega_expm_wrap.h``
     - 型, 関数, コードを残す. ``komega_wrap.h`` は層1の上に書き直す (段階2). ``komega_bicg_solve`` の呼び出しごとに
       オブジェクトを持たせるためである. 時間発展は, すでに状態を呼び出し側の配列に置いている.
       その場合にラッパーの後で ``komega_bicg_getdiag`` が何を返すかは, これから決める (:ref:`solverstate_decisions` の項目2)
   * - 数値結果
     - 核は同じ演算を同じ順序で行う. 層2の結果は, 同じビルドオプションであれば3.0.0と最後のビットまで一致する見込みである.
       これは仮定せず, テストする (後述)
   * - リスタートデータ
     - ``*_getcoef`` / ``*_getvec`` / ``*_restart`` の配列は, 層1と層2で内容と意味を保つ.
       3.0.0のプログラム (ShiftK, :math:`{\mathcal H}\Phi`, ``komega_bicg_state``) が保存したデータを新しいルーチンで使え, その逆も可能である.
       ブロックソルバー用の版番号付きのリスタートファイルは `#43 <https://github.com/issp-center-dev/Komega/issues/43>`_ で扱う
   * - 共有ライブラリのバージョン
     - ルーチンの追加により, ``src/Makefile.am`` の規則で ``libkomega`` は 2:0:2 になる. sonameは ``libkomega.so.0`` のままで,
       2.0.0や3.0.0とリンクしたプログラムはそのまま動く. 他のライブラリも同様である (1:0:1)
   * - 内部のシンボル
     - ``__komega_parameter_MOD_*`` などのモジュール変数のシンボルは, なくなるか変わる.
       これらはFortranからは元々使えない (``.mod`` をインストールしていない) が, 3.0.0の ``libkomega_block.so`` はそのうち3つを参照している.
       3.0.0の ``libkomega_block`` は, より新しい ``libkomega`` とは動作しない.
       4つのライブラリは同じリリースからインストールしなければならず, これをマニュアルに明記する
   * - 副次的に層2で可能になること
     - 各ソルバーのモジュールが自分の既定の状態を持つので, たとえば旧ルーチンによるBiCGとCOCGの求解が衝突しなくなる.
       また, シフトソルバーが進行中であることを理由に ``komega_bbicg_init`` がコード7を返すこともなくなる.
       ``komega.h`` はこのコード7を説明している. この拒否を残すかどうかは, レビューで決める点である (:ref:`solverstate_decisions` の項目5)

既存のプログラムに影響がないことの試験方法
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

タグ ``v3.0.0`` のテスト, 例題, Pythonスクリプトを変更せずに取り出し, 新しいライブラリに対して実行する.

.. code-block:: bash

   # 1. Sources of 3.0.0 against the new library (source compatibility, results)
   $ git worktree add ../compat <new-branch>
   $ cd ../compat
   $ git checkout v3.0.0 -- test example python app
   $ ./configure ... && make && KOMEGA_REQUIRE_PYTHON=1 make check

   # 2. Programs linked with 3.0.0 run with the new shared libraries (binary compatibility)
   $ OLD=/absolute/path/of/prefix300     # v3.0.0 built and installed here
   $ NEW=/absolute/path/of/prefix_new    # the new version built and installed here
   $ cp -r $OLD/share/komega/example/c work && cd work
   $ make KOMEGA=$OLD BLAS_LIBS=... green_chain eigen_ss dos_kpm evolve_chain eigen_block
   $ for p in green_chain eigen_ss dos_kpm evolve_chain eigen_block; do
   >   LD_LIBRARY_PATH=$NEW/lib ./$p || echo "FAILED: $p"; done

   # 3. No exported routine was lost
   $ nm -D --defined-only $OLD/lib/libkomega*.so | awk '$2 == "T" && $3 !~ /_MOD_/ {print $3}' | sort > old
   $ nm -D --defined-only $NEW/lib/libkomega*.so | awk '$2 == "T" && $3 !~ /_MOD_/ {print $3}' | sort > new
   $ comm -23 old new        # must print nothing

この3つの手順は, 3.0.0のソースを何も変えずに通る見込みである.
``doc/design/state_exp.c`` の実験はこの手順には含まれず, その結果は変わる.
異なる2つのソルバーの間の衝突 (``bicg_cocg``, ``cgr_bicg``, ``bicg_block``) は, 上の表の最後の行のとおりなくなる.
一方, 1つのソルバーの中の3つのケース (``twice``, ``finalize_only``, ``fail_lowlevel``) は, 層2では引き続きプログラムが終了する.
ただし, レビューでこれらを無害にすると決めた場合を除く (:ref:`solverstate_decisions` の項目4).
``nested`` は, ``komega_bicg_solve`` の積の中で別の ``komega_bicg_solve`` を呼ぶ. 項目4ではこれを動くようにはできない.
内側の求解が外側の求解の状態を奪うためである. ``komega_wrap.h`` を層1の上に置いた時点で動くようになる (段階2. テストT3).

.. _solverstate_plan:

段階的な移行
------------

各段階は1つのプルリクエストとし, ``make check`` と上の互換性の試験が通る状態を保つ.

.. list-table::
   :header-rows: 1
   :widths: 6 44 22 28

   * - 段階
     - 変更
     - Issue
     - 利用者から見えるもの
   * - 0
     - この設計
     - `#37 <https://github.com/issp-center-dev/Komega/issues/37>`_
     - なし
   * - 1
     - ``komega_math``: シフトソルバーとブロックソルバーが使う縮約が, コミュニケーターを引数で受け取るようにする
       (``_comm`` の付いたルーチンはすでにある). バージョンとビルドの問い合わせ
     - `#39 <https://github.com/issp-center-dev/Komega/issues/39>`_
     - 問い合わせのルーチン2つ
   * - 2
     - BiCG: 派生型, FortranとCでの層1, 既定の状態の上の層2, 層1の上の ``komega_wrap.h``. 受け入れ試験「2つの問題を交互に」
     - `#39 <https://github.com/issp-center-dev/Komega/issues/39>`_
     - 新しいルーチン. 旧ルーチンは変わらない
   * - 3
     - 同じことを ``komega_cg_r``, ``komega_cg_c``, ``komega_cocg`` (型だけが違う同じテキスト), ブロックソルバー
       (状態はすでに1つのモジュールに閉じている), KPMについて行う. ``komega_parameter``, ``komega_vals_*``, ``komega_vecs_*`` を削除する
     - `#39 <https://github.com/issp-center-dev/Komega/issues/39>`_
     - 新しいルーチン
   * - 4
     - 層3: 演算子の記述, コードを返すコールバック, 同じ演算子でBiCG, KPM, 時間発展, ブロックソルバーを使う.
       集団での合意のルーチンを公開する
     - `#39 <https://github.com/issp-center-dev/Komega/issues/39>`_
     - 新しいヘッダー / モジュール
   * - 5
     - ハンドルの上のPythonインターフェース: 1つのプロセスに複数のソルバーオブジェクト. ガーベジコレクターまたはコンテキストマネージャーで解放
     - `#40 <https://github.com/issp-center-dev/Komega/issues/40>`_
     - Pythonパッケージ
   * - 6
     - ブロックソルバー: オブジェクト内での列数の変化, 従属する右辺の圧縮. 版番号付きの入れ物によるリスタートと再計算.
       複数列用のコールバック
     - `#41 <https://github.com/issp-center-dev/Komega/issues/41>`_,
       `#43 <https://github.com/issp-center-dev/Komega/issues/43>`_,
       `#44 <https://github.com/issp-center-dev/Komega/issues/44>`_
     - 新しいステータスコードとルーチン
   * - 7
     - ベクトルバックエンド. 別ライブラリとしてのデバイスバックエンド. まず1つのソルバーと1つのデバイスで
     - `#46 <https://github.com/issp-center-dev/Komega/issues/46>`_
     - 新しいライブラリ

段階5から7は互いに依存しない. `#45 <https://github.com/issp-center-dev/Komega/issues/45>`_ の例は3.0.0のルーチンを使うので,
どの段階も必要としない.

.. _solverstate_tests:

予定する回帰テスト
------------------

.. list-table::
   :header-rows: 1
   :widths: 8 62 30

   * - 番号
     - テスト
     - 開始する段階
   * - T1
     - **受け入れ条件.** 異なる2つの問題(行列, 次元, シフトが異なる)を1反復ずつ交互に解く. CとFortranで行う.
       どちらの結果も, 既存のテストの許容誤差の範囲で直接解と一致し,
       同じ求解を順に1つずつ行った結果とは最後のビットまで一致する
     - 2
   * - T2
     - **受け入れ条件.** T1と同じだが, 途中で一方の問題にNaNを注入する. そのオブジェクトはコード5で終わり,
       他方は失敗がない場合と同じビットに収束する. 失敗したオブジェクトは破棄して作り直せる
     - 2
   * - T3
     - 別の求解の行列ベクトル積の中で始めた求解 (ケース ``nested``) で, 両方の結果が正しい
     - 2
   * - T4
     - ライフサイクル: すべての状態での ``destroy``, 2回の ``destroy``, 一度も生成していないオブジェクトの ``destroy``.
       停止後の ``step``. 不正な引数での ``create``.
       割り付け失敗の模擬 (``python/test_shiftk.py`` の ``malloc`` の差し替えと同様): ステータスが返り, リークがない (valgrindまたはサニタイザーで実行)
     - 2
   * - T5
     - 互換性: :ref:`solverstate_compat` の3つの手順をCIで行う. 3.0.0のテストを変更せずに含める
     - 1
   * - T6
     - 層をまたぐリスタート: 3.0.0のルーチンで保存したデータを層1で継続し, その逆も行う. 新しいシフトでの再計算
     - 2
   * - T7
     - MPI (2および4プロセス, ``timeout`` の下で): 同じコミュニケーター上の2つのオブジェクトを交互に.
       ``MPI_COMM_WORLD`` を2分した2つのコミュニケーター上の2つのオブジェクト.
       1つのプロセスだけでの失敗 (非有限値, 割り付け, 段階4ではコールバックのエラー) が,
       全プロセスで同じコードで, ハングせずに終わる
     - 2 (コールバックのエラーは4)
   * - T8
     - スレッド: 既定のビルドで, 2つのオブジェクトを2つのOpenMPスレッドで動かし, 結果が逐次の場合と等しい
       (使える環境ではスレッドサニタイザーで実行)
     - 2
   * - T9
     - ハンドルの往復 (``doc/design/handle_roundtrip``) を, CIのすべてのコンパイラーで
     - 2
   * - T10
     - ブロックソルバー, KPM: 2つのブロック求解および2つのKPMの計算についてのT1とT2. 非有限値のコードは各系統のものを使う
       (ブロックソルバーは5, KPMは3). ブロック求解とシフトソルバーの求解の交互実行
     - 3
   * - T11
     - Python: 複数のソルバーオブジェクトが生きている状態, コールバックで送出された例外, 任意の順序での解放
     - 5
   * - T12
     - デバイスバックエンド: ホストバックエンドおよび#45の例 (積はデバイス上, ベクトルはホスト上) と同じ物理量, 同じ許容誤差.
       ベクトル全体の転送の回数 (反復あたり0回). ホストにフォールバックした実行はエラーとして報告される
     - 7

組み込み試験で得られた知見
--------------------------

この文書と並行して行われた2つの作業が, 公開されているインターフェースを外から使い, 難しかった点を報告している.
`Issue #36 <https://github.com/issp-center-dev/Komega/issues/36>`_ では, 外部の小さなCおよびFortranのプロジェクト (逐次およびMPI) に
ライブラリを組み込むSkillとテンプレートを, バージョン3.0.0と2.0.0に対して作成した.
`Issue #45 <https://github.com/issp-center-dev/Komega/issues/45>`_ では, 行列ベクトル積をOpenMPの ``target`` でGPU上で実行する例を作成した.
さらに, ライブラリについての知識を持たない4つのエージェントが, このSkillを4つの小さなプロジェクト
(Cのスピン鎖, Fortranのリング, 非エルミートな鎖, 2.0.0に対するCのスピン鎖) に適用した.
4つの組み込みはすべて成功し, NumPyで計算した独立な参照値との差は :math:`3\times10^{-15}` から :math:`3\times10^{-13}` であった.
「根拠」の列では3つの語を使う.
「実測」はそこでの実行で観察されたこと, 「ソース」はコードを読んで得たこと, 「試行」はこれらのエージェントのいずれかが報告したことを表す.
4つの組み込みはすべて成功したので, 「試行」と記した知見は摩擦のある点であり, 障害ではない.
`#49 <https://github.com/issp-center-dev/Komega/pull/49>`_ は, `#38 <https://github.com/issp-center-dev/Komega/issues/38>`_ (CMakeパッケージとpkg-configのファイル) のプルリクエストである.
最後の列は, この設計がどう答えるかを示す.

.. list-table::
   :header-rows: 1
   :widths: 32 16 52

   * - 知見
     - 根拠
     - この設計での答え
   * - インストールされるファイルにバージョンの情報がない. ``komega.h`` にマクロがなく, ルーチンもない.
       sonameは2.0.0と3.0.0で同じ (``libkomega.so.0``) なので, 3.0.0のヘッダーでビルドしたプログラムが,
       実行時に2.0.0のライブラリを見つけることがありうる. その ``status`` は意味が異なる
     - 実測 (両方のリリースをビルド)
     - ヘッダーのバージョンマクロとライブラリのバージョンルーチン (段階1). 新しい層は ``create`` で両者を比較し,
       ヘッダーとライブラリのバージョンが異なればエラーとする.
       sonameの規則そのものは変えない (追加では変わらない). それで十分かどうかは, レビューで決める点13である
   * - ライブラリがMPI付きでビルドされたかどうかを問い合わせられない.
       逐次ビルドのライブラリはコミュニケーターを渡されても無視し, MPIビルドのライブラリはコミュニケーターなしで呼ばれると局所的に和をとる. どちらも何も表示しない
     - コードの経路はソース. 正しく使えば1から4プロセスで同じ結果になることは実測
     - 問い合わせルーチン (段階1). 層1と層3では, 逐次ビルドのライブラリに渡されたコミュニケーターは引数エラーとする.
       MPIビルドのライブラリで, MPIが初期化されているのにコミュニケーターがなく, 計算がプロセス内に閉じていると呼び出し側が明示していない場合も, 引数エラーとする
       (レビューで決める点7). 層2は変えない
   * - 便利なラッパーはBiCGにしかなく, ``komega_bicg_solve`` はループが知っている情報を隠す.
       ``status[2]`` (シード, もしくは停止の原因となったシフト) を返さず, 診断情報も返さない. 診断情報は, ラッパーから戻った後に ``komega_bicg_getdiag`` を別に呼んで読むしかない
       (``finalize`` の後も, 次の ``komega_bicg_init`` まで保持される)
     - ソース
     - 寿命が明示されたオブジェクト (層1) は, ``destroy`` まで ``status`` と診断情報を保持する.
       層3はすべての解法を対象とし, コード, 該当するシフト, シードを別々に返す問い合わせを持つ
   * - ラッパーの影のベクトルは右辺に固定されている. コード4の破綻に対する通常の対処には, 低レベルのループが必要になる
     - ソース
     - 層3の演算子の記述は, 任意で影のベクトルを受け取る
   * - ``status`` の意味が系統 (シフトソルバー, ブロックソルバー, KPM, 時間発展, Sakurai-Sugiura) ごとに異なる.
       コード2は, あるものでは「alphaの発散」, 別のものでは「特異なブロック」である. ``status[2]`` はコードによって, シードであったり原因となったシフトであったりする
     - ソース
     - 既存のルーチンのコードは変えない (互換性). 新しい層で全系統に共通の列挙を使い, シードと原因のシフトを別の値として返すかどうかは,
       レビューで決める点14である. 提案は, 層3でそうすることである
   * - ``finalize`` の前の2回目の ``init`` はプログラムを終了させる. 状態は4つのシフトソルバーとブロックソルバーで共有されているので,
       内部で :math:`K\omega` を使うライブラリを, 同じく :math:`K\omega` を使うアプリケーションと組み合わせられない
     - そこではソース. ここで実測 (:ref:`solverstate_experiments`)
     - この文書の主題である. 別々のオブジェクト (層1と層3). 旧ルーチンは, ソルバーのモジュールごとに1つの計算に限られる (現在は, 5つのソルバーを合わせて1つ)
   * - ライブラリ内部でのメモリ不足が報告されない
     - ソース
     - ``create`` は ``STAT`` 付きで確保し, 全プロセスで一致させたコードを返す
   * - BiCGには :math:`H^\dagger v` が必要だが, 何も検査しない. 非エルミートな :math:`H` の積を2回渡したところ,
       ラッパーは6サイトの鎖で200回の反復の後に「未収束」を返し, 値は :math:`4.7\times10^{-2}` ずれていた.
       複素エルミート行列にCOCGを使うと, 誤った内積が何の兆候もなく使われる
     - 実測
     - 層3は, 求解の前に演算子を検査する機能を任意で提供する (:math:`\langle u|Hv\rangle` と :math:`\langle H^\dagger u|v\rangle` の比較,
       および選んだ解法が仮定する対称性). それぞれ積2回である. 随伴を必要としない解法は, この設計の範囲外である (点15)
   * - 局所次元が ``int`` である. ラッパーは ``long`` を受け取り, ``INT_MAX`` を超える値を拒否する
     - ソース
     - 新しい引数では64ビットの局所次元 (:ref:`solverstate_vectors`, 点8)
   * - コールバックは出力を上書きしなければならないが, ホスト側のルーチンの多くは出力に加算する (``out += H v``).
       その場合, アダプターでベクトルをゼロにするための走査がもう1回必要になる
     - 実測 (その種類のCの試験用プログラム)
     - 層3の演算子の記述で, それぞれの積の規約 (「上書きする」か「加算する」か) を指定する.
       「加算する」の場合は, ライブラリが呼び出しの前に出力をゼロにする (点16)
   * - 射影 ``r_l`` は, 毎回の反復で, 更新の前に呼び出し側が計算する. 共役を忘れると, 正常なステータスのまま誤った値になる
     - ソース
     - 層3は, 射影をコールバックもしくはベクトルそのものとして受け取り, 右辺に対して1回検証できる.
       層1は現在の規則のままである
   * - しきい値は, シフトソルバーでは絶対値, ブロックソルバーでは相対値である
     - ソース
     - 既存のルーチンでは変えない. 層3では, 計算の記述の中で規約を明示する (点14)
   * - 局所的な停止の判断は, 呼び出し側がループを抜ける前に縮約しなければならない
     - 実測 (MPIのテンプレート)
     - 公開する合意ルーチン (:ref:`solverstate_errors`)
   * - スカラーのアドレス渡し, 1から始まる ``status`` の添字, 列優先の ``x``
     - ソース
     - 新しいCのルーチンはスカラーを値で受け取り, 配列の並びを文書に書く. 層3の問い合わせが返す添字は, Cでは0から始まると明記する (点14)
   * - ``.mod`` ファイルはコンパイラーとそのバージョンに依存し, CのプログラムはFortranコンパイラーでリンクしなければならない.
       モジュールファイルの刻印は形式の番号であってコンパイラーのバージョンではないので, 互換性は何かをコンパイルしてみないと分からない
     - 実測. 試行
     - 状態の問題ではない. #49はFortranコンパイラーとリンクの行を記録するが, 利用側のコンパイラーとモジュールファイルの照合はしない (点17).
       層1と層3のハンドルは ``BIND(C)`` なので, どのFortranコンパイラーからも, ``.mod`` ファイルなしで ``ISO_C_BINDING`` を通して使える
   * - ライブラリがどのBLASを必要とするかが, インストールされたものから分からない. BLASは ``libkomega.so`` の依存として記録されておらず, 利用側はリンクの行を推測するしかない
     - 実測. 試行
     - #49で解決済み (CMakeパッケージと ``.pc`` ファイルにBLASとLAPACKのリンクの行). この設計の対象ではない
   * - リンク時にOpenMPのフラグが必要かどうかが, インストールされたものから分からない.
       ``configure`` は既定でフラグを付けるが, gfortranでビルドした ``libkomega`` はOpenMPのランタイムを参照していない
     - 実測. 試行
     - #49のファイルの問題である. 段階1のビルド問い合わせは, コンパイル結果を変えるオプション
       (MPI, ``--enable-threadsafe``, ``zdot``) を報告する. #49が記録するのはその一部 (MPI) である (点17)
   * - インストールされたもののどこにもリリース番号がない. 2.0.0のプレフィックスを渡されたエージェントは「3.0.0より前」としか判定できなかった.
       共有ライブラリのファイル名の番号は, libtoolのインターフェースのバージョンである
     - 実測. 試行
     - バージョンマクロとバージョンルーチン (段階1. この表の最初の行). #49はCMakeとpkg-configに番号を与える
   * - Fortranの利用者はインターフェースを読めない. ``.mod`` ファイルはバイナリーであり, ``komega.h`` にはどの引数が ``OPTIONAL`` かが書かれていない
     - 試行
     - 層1と層3のインターフェースは, モジュールに加えてテキスト (``BIND(C)`` のインターフェースブロックのソースファイル) としてもインストールする (提案, 点17).
       既存のルーチンについては, マニュアルの問題である
   * - コールバックが出力を上書きしなければならないことが, ``komega_wrap.h`` にもマニュアルにも明記されていない. ホスト側の積が加算型であったエージェントは, 推測するしかなかった
     - 試行
     - この規約は, 層3の演算子の記述の一部である (点16). 現在のヘッダーへの一文の追加は, この設計とは独立に行える
   * - ``komega_*_finalize()`` が ``(void)`` なしで宣言されている (``-Wstrict-prototypes`` で警告). 2.0.0のヘッダーには ``extern "C"`` がない
     - 試行. ソース
     - 新しいプロトタイプは ``(void)`` 付きで ``extern "C"`` の中に書き, テストではヘッダーを厳しい警告のもとでCおよびC++としてコンパイルする (段階2のテスト).
       現在の宣言を直しても, バイナリーインターフェースは変わらない
   * - 相関関数 :math:`\langle\psi|A^\dagger (z-H)^{-1} B|\psi\rangle` の例がない. どの例も, 右辺と射影に単位ベクトルを使っている
     - 試行
     - 層3は射影のベクトルそのものを受け取り (``r_l`` の行を参照), そのチュートリアルでは一般の射影ベクトルを使う.
       現在のインターフェースに対する例は, この設計の外の文書の作業である
   * - 低レベルのリスタートのCの例がなく, COCGとCGにはラッパーがない. 2.0.0には, コンテキストのポインターや非有限値の検査を持つテンプレートがない
     - 試行
     - 層3は, 同じハンドル上の ``restart`` を含めて, すべての解法を対象とする (上の行). 2.0.0は変更しない
   * - 現在のコールバックはホストのポインターしか渡さない (``const double _Complex *v``, ``double _Complex *out``).
       積をGPUで行うと, 呼び出しのたびに入力と出力が転送される (次元 :math:`N` に対しておよそ :math:`32N` バイト. 配列の大きさからの見積もり).
       デバイスに常駐するベクトルには, インターフェースの拡張が必要である
     - ソース (インターフェース, および#45の例での転送)
     - ベクトルの置き場所はオブジェクトの宣言された性質であり, デバイスバックエンドは積にデバイス上のバッファを渡す
       (:ref:`solverstate_vectors`). #45の例がT12の基準になる
   * - ``target`` 領域は, 何の表示もなくホストで実行されることがある. 領域の中で ``omp_is_initial_device()`` を調べれば検出できる
     - #45の例で実測
     - :ref:`solverstate_vectors` の規則5. デバイスバックエンドは ``create`` でこれを検査し, フォールバックをエラーとして報告する

2つの知見は, インターフェースではなくライブラリ自身のビルドに関するもの (手で編集するautotoolsの生成ファイル, テストのための ``EXTRA_DIST``) であり,
ここでは扱わない.

.. _solverstate_status:

これまでに実装されたもの: Shifted BiCG法
----------------------------------------

最初の実装段階 (`#39 <https://github.com/issp-center-dev/Komega/issues/39>`_) が, **試験的な** インターフェースとしてライブラリに入っている.
リファレンスは :ref:`solverobjects`, チュートリアルは :ref:`tutorialobjects` である.
名前・引数・コードは, 次のリリースまでに変わる可能性がある. 現在あるものは次のとおりである.

.. list-table::
   :header-rows: 1
   :widths: 12 50 38

   * - 層
     - ライブラリにあるもの
     - まだないもの
   * - 0
     - ``komega_bicg.F90`` の漸化式は ``TYPE(komega_bicg_solver)`` のオブジェクトを受け取り,
       そのオブジェクトのコミュニケーター上で集計する (``komega_math`` の ``komega_*_comm``).
       BiCGソルバーのルーチンは, ``komega_vals_c`` と ``komega_vecs_c`` をもう参照しない
     - ``komega_cg_r``, ``komega_cg_c``, ``komega_cocg``, ブロックソルバー, KPM (段階3).
       そのため ``komega_parameter``, ``komega_vals_*``, ``komega_vecs_*`` は残っている
   * - 1
     - Fortran (モジュール ``komega_bicg``) とC (不透明なハンドル, ``komega.h``) の
       ``komega_bicg_solver_create``, ``_restart``, ``_step``, ``_getcoef``, ``_getvec``, ``_getresidual``, ``_getdiag``,
       ``_getstate``, ``_agree``, ``_destroy``. 状態と規則は :ref:`solverstate_states` のとおり
     - 段階1のバージョンとビルドの問い合わせ
   * - 2
     - 3.0.0の ``komega_bicg_init`` などは, モジュールが持つ1つのオブジェクト (``--enable-threadsafe`` では ``THREADPRIVATE``) の上で動く.
       シンボル, 引数, ``status``, 結果は同じ
     - ``komega_wrap.h`` は引き続きこれらのルーチンを呼ぶ (段階2で層1へ移す予定だった)
   * - 3
     - ``komega_bicg_green``: ``matvec``, ``matvec_adj``, ``project`` をコードを返す関数として受け取り, 計算全体を実行する.
       関数の戻り値は反復ごとに1回コミュニケーター上で集計される (コード8, 「コールバックの失敗」)
     - 手法に共通の演算子の記述. KPM, 時間発展, ブロックソルバー (段階4)

このページの素案と異なる点と, その理由:

- 型は新しいモジュール ``komega_bicg_solver_mod`` ではなく, 既存のモジュール ``komega_bicg`` に置いた.
  新しいモジュールファイルをインストールする必要がなく, Fortranの互換層とオブジェクトが非公開のルーチンを共有できる.
- ルーチンの名前は ``komega_bicg_create`` などではなく ``komega_bicg_solver_*`` とした.
  ``komega_bicg_restart``, ``komega_bicg_getcoef``, ``komega_bicg_getvec``, ``komega_bicg_getresidual``, ``komega_bicg_getdiag``
  は引数の異なる3.0.0のルーチンであり, 短い名前を使えるのは10個のうち5つのルーチンだけだった.
- 合意のためのルーチンはオブジェクトに結び付けた (``komega_bicg_solver_agree``). オブジェクトがコミュニケーターを持っている.
- ``komega_bicg_init`` による計算が進行中であることは, これまでどおり ``komega_parameter`` に記録される (``lz_conv`` が割り付けられる).
  3.0.0では, 4つのシフト型ソルバーとブロックソルバーがこれによって互いを認識しているためである
  (2回目の ``*_init``: 実行時エラー. ``komega_bbicg_init``: コード7). オブジェクトはこの記録を行わない.

:ref:`solverstate_decisions` の各点は, レビューでまだ **決定されていない**.
この段階で決定が必要だった点では, このページの提案, または3.0.0との互換性について最も保守的な選択を採った.

.. list-table::
   :header-rows: 1
   :widths: 5 25 35 35

   * - 番号
     - 点
     - この段階で採ったもの
     - レビューで別の決定になった場合に変わるもの
   * - 1
     - 名前
     - ``komega_bicg_solver`` (型とCのハンドル), ``komega_bicg_solver_*``, ``komega_bicg_green``,
       ``komega_matvec_cb`` / ``komega_project_cb``, ``KOMEGA_SOLVER_*``. 新しいモジュールは作らない
     - ``komega.h``, モジュール, マニュアル, テスト, サンプルでの名前の変更.
       **リリース前なら安価だが, リリース後はソースとバイナリの互換性を壊す**
   * - 2
     - Cで層1を公開するか
     - 公開する (10個の関数). ``komega_wrap.h`` は移していないので, ラッパーの後の ``komega_bicg_getdiag`` は3.0.0と同じである
     - 公開しない場合: 10個のCのシンボルを削除し, C向けには ``komega_bicg_green`` だけが残る
   * - 3
     - ソルバーごとに1つの型
     - そのとおりにした: ``komega_bicg_solver``. 状態とコード (``KOMEGA_SOLVER_*``) の名前にはソルバー名を入れず, 今後のすべての型で使う
     - 汎用の型1つにする場合: CのハンドルとFortranの型の名前が変わり, 「種類」を持つことになる
   * - 4
     - 2回目の ``init``, ``init`` なしの ``finalize``
     - 3.0.0と同じく実行時エラーのまま
     - 互換ルーチンに分岐が2つ増える. インターフェースは変わらない
   * - 5
     - シフト型の計算中のブロックソルバー
     - ``komega_*_init`` による計算に対してはコード7のまま. オブジェクトはこれと無関係で, ブロックソルバーの計算とオブジェクトは同時に進められる
     - オブジェクトについては何も変わらない
   * - 6
     - コミュニケーター
     - 借用. ``MPI_Comm_dup`` / ``MPI_Comm_free`` は行わず, ``destroy`` はMPIのルーチンを呼ばない (``create`` と ``restart`` は全プロセスでそろって呼ぶ)
     - ``create`` で ``MPI_Comm_dup``, ``destroy`` で ``MPI_Comm_free`` を行う場合: ``destroy`` は ``MPI_Finalize`` より前でなければならず, ``create`` がMPIの中で失敗しうる.
       **リリース後に所有の規則を変えると, プログラムが通知なしに壊れる**
   * - 7
     - 逐次版ライブラリにコミュニケーターを渡した場合, MPI版ライブラリに渡さなかった場合
     - 新しいルーチンでは引数エラー (-1). MPI版ライブラリがコミュニケーターなしを受け付けるのは, MPIが初期化されていない間だけである.
       プロセスに閉じた計算であることは ``MPI_COMM_SELF`` で示す. 3.0.0のルーチンはこれまでどおり両方を受け付ける
     - 黙って受け付ける場合: 検査が2つ減る. インターフェースは変わらない
   * - 8
     - 64ビットの局所次元
     - ``create``, ``restart``, ``komega_bicg_green`` とコールバックで ``int64_t`` / ``INTEGER(C_INT64_T)``. ``INT_MAX`` を超える値は拒否する
     - 32ビットにする場合: 3つのルーチンの引数1つと, 2つのコールバックの型が変わる. **ABI**
   * - 9
     - ``--enable-threadsafe``
     - 3.0.0のルーチンのためだけに残した (それらのオブジェクトが ``THREADPRIVATE`` になる). オブジェクトにはオプションは不要である
     - この段階では何も変わらない
   * - 10
     - 異なるリリースのライブラリの混在
     - まだ問題にならない: 3.0.0のシンボルは, モジュール変数のものも含めて削除されていない (``komega_vals.F90`` は変更なし)
     - 段階3で問題になる
   * - 11, 12
     - デバイス用バックエンド, 時間発展
     - 手を付けていない
     - --
   * - 13
     - バージョンとsoname
     - ``libkomega`` の ``-version-info`` を1:0:1から2:0:2へ (ルーチンの追加のみで削除なし. sonameは ``libkomega.so.0`` のまま).
       バージョンのマクロ, バージョンを返すルーチン, ``create`` での検査はない
     - **ABI**: sonameの規則を変えると, プログラムが読み込むファイル名が変わる
   * - 14
     - 層3での1組のステータスコード, 0始まりの添字
     - 導入していない: ``komega_bicg_green`` は3.0.0の ``status`` (シードの添字は1始まり) とコード0から5,
       コールバックのエラーを表す8 (0から7はシフト型ソルバーとブロックソルバーが使っている), -1, -2を返す
     - ``komega_bicg_green`` の戻り値と ``status`` が変わる
   * - 15
     - 演算子の検査
     - なし
     - 省略可能な引数, または別のルーチン
   * - 16
     - 出力に加算する積
     - 呼び出し側に任せる. 出力を上書きしなければならないことを, マニュアルと ``komega.h`` に明記した
     - ``komega_bicg_green`` にフラグを設け, ライブラリが出力をクリアする
   * - 17
     - インストールされたものが自分について示す情報
     - 追加していない
     - --

このページの一覧にはないが, 同じように未決定である選択:

- ハンドルは ``NULL`` かどうかしか検査しない (オブジェクトに識別用の値を持たせていない). ``destroy`` の後にコピーを通して使われたハンドルは検出されない.
- ``restart`` は, データの再生が止まった, または失敗した場合にもオブジェクトを残す (状態はSTOPPED / FAILED). 問い合わせができるようにするためである.
  状態 (なし) のままになるのは, 引数が不正な場合とメモリの確保に失敗した場合だけである.
- ``komega_bicg_green`` では, 呼び出し側の関数は, そのプロセスでいずれかが失敗した後も含めて, すべてのプロセスですべての反復で呼ばれる.
  戻り値の集計は反復ごとに1回である (関数ごとではない).
- ``komega_bicg_green`` は右辺ベクトルを影のベクトルとして使い, リスタートの機能を持たない.

:math:`{\mathcal H}\Phi` に同梱された複製への影響: ``komega_bicg.F90`` は, モジュール変数を保持するその複製と同じ文面ではなくなった.
核 (シフト方程式, シード切り替え, 検査, 更新) の文は, 状態の各変数に接頭辞 ``s%`` が付いただけの同じ文である.
漸化式の修正は, この接頭辞を付けるか外すかして移す.
3.0.0のルーチン, オブジェクトのルーチン, ``komega_bicg_green`` は薄い層であり, そちらに対応するものはない.
:math:`{\mathcal H}\Phi` は, この段階では変更しない.

:ref:`solverstate_tests` のうち, この段階について存在するテスト
(``test/test_solver_object.c``, ``test/test_solver_object_f.F90``, ``test/test_solver_object_mpi.c``. いずれも ``make check`` で実行される):
T1, T2, T3, T4とT7 (メモリ確保の失敗の模擬を除く), T6 (新しいシフトでの再計算を除く), T8 (スレッドサニタイザーは使っていない).
T5はタグ ``v3.0.0`` のビルドに対して手作業で実行したもので, CIには入っていない. T9は, CIのすべてのジョブでCのテストによって確認される.
T4のメモリ確保の失敗は手作業で模擬した (*k* 番目以降の要求をすべて拒否する ``malloc`` を ``LD_PRELOAD`` で差し替え, *k* = 0 ... 39):
``create``, ``restart``, ``komega_bicg_green`` は-2を返し, 確保されたままのメモリは残らなかった. これは ``make check`` には入っていない.

Cの逐次のテストは2つの解き方をビット単位で比較する. Fortranのテストは :math:`10^{-9}` の範囲で比較し,
ビット単位で一致した比較の数を最後の行に出力する: ソルバーはどちらの解き方でも同じ演算を同じ順序で行うが,
結果が最後のビットまで一致するのは, 呼び出し側の積とBLASが, 別のアドレスにある配列に対して同じ丸め方をする場合に限られる.
(このテストの最初の版は積を ``MATMUL`` で計算していた. x86_64ではそのとき2つの求解の結果が最後のビットで異なり,
順序を固定したループにしてからは異ならなくなった.)
MPIのテストも :math:`10^{-9}` の範囲で比較する:
MPIは ``MPI_Allreduce`` が各プロセスの寄与を毎回同じ順序で足すことを保証しておらず
(MPICH 5.0.3の4プロセスでは, コミュニケーターでの最初の数回の呼び出しの後に順序が変わる),
そこでは3.0.0の *同じ* ルーチンを1つのプログラムで2回実行しただけでも最後のビットが異なるためである.

.. _solverstate_decisions:

レビューで決める点
------------------

1. **名前.** オブジェクトを "solver" と呼ぶこと (``komega_bicg_solver``), 層1の ``create`` / ``step`` / ``destroy``, モジュール名.
   ``komega_bicg_state`` はすでに ``komega_wrap.h`` で使われている.
2. **Cで層1を公開するか,** 層3 (コールバック) だけにするか. reverse communicationは :math:`{\mathcal H}\Phi` やFortranの呼び出し側が使っている方式である.
   層1を公開すると, reverse communicationのシンボルの数がおよそ2倍になる.
   ``komega_wrap.h`` は層1の上に置く予定である (段階2). ``static inline`` なので, Cのプログラムから届く層1のシンボルを必要とする.
   Cで層1を公開しない場合は, 内部のシンボルを使うか, 層3 (段階4) を待つことになる.
   これに関連して, 現在の ``komega_bicg_getdiag`` は, ラッパーから戻った後に, 最後の ``komega_bicg_solve`` の診断情報を返す.
   ラッパーが自分のオブジェクトを持つ場合は, ラッパーがそのオブジェクトを破棄する前に診断情報を既定の状態へ写すか
   (3.0.0の挙動を保つ), 互換性の例外としてこの変更を明記するかのどちらかになる.
3. **ソルバーごとに1つの型か, 総称的な1つの型か.** 提案は, 層1ではソルバーごとの型 (実数と複素数で引数が異なる), 層3では総称的なハンドルである.
4. **旧ルーチンでの2回目の** ``init`` **と,** ``init`` **なしの** ``finalize``: 実行時エラーを残す (3.0.0の挙動そのまま) か,
   2回目の ``init`` が前の状態を解放し, 単独の ``finalize`` は何もしないようにするか.
5. **シフトソルバーの求解中のブロックソルバー:** コード7を返し続けるか, 状態が分かれた時点で許可するか.
6. **コミュニケーター:** 借用 (提案) か, ライブラリが ``create`` で複製するか
   (呼び出し側によるコミュニケーターの使用からの隔離が得られる. 代わりに ``create`` / ``destroy`` にMPIの呼び出しが入り, ``MPI_Finalize`` との順序の制約が生じる).
7. **逐次ビルドのライブラリにコミュニケーターが渡された場合, および, MPIが初期化されているのにMPIビルドのライブラリにコミュニケーターが渡されなかった場合:**
   新しい層では引数エラーとする (提案) か, 層2と同じく黙って受け入れるか.
8. 新しい引数での **64ビットの局所次元**. 当初は32ビットの上限を課す.
9. ``--enable-threadsafe``: 層2専用として残し, そう明記するか, 層1ができた時点で廃止するか.
10. **異なるリリースのライブラリの混在** (3.0.0の ``libkomega_block`` と新しい ``libkomega``) を非対応と宣言する.
    もしくは, 3つのシンボルをもう1リリースの間残す.
11. **デバイスバックエンドを別ライブラリにすること,** および, ライブラリが大きなベクトルを暗黙に転送しないという規則.
12. **時間発展の扱い:** 状態は呼び出し側の配列に置いたままとし (すでに目標を満たしている),
    統一のために層3に任意のオブジェクトを用意する.
13. **バージョンとsoname.** バージョンマクロ, バージョンルーチン, ``create`` での検査を提案している.
    2.0.0と3.0.0が ``libkomega.so.0`` を共有し, ``status[2]`` の意味が異なることを踏まえて, sonameについて現在の規則以上のものが必要か.
14. **層3で全系統に共通のステータスコードを使うこと** (シードと原因のシフトを別々に返す. Cでは添字は0から. しきい値の規約を明示する).
    既存のルーチンのコードは変えない.
15. **演算子の検査.** 層3での, 随伴および仮定する対称性の任意の検査.
    :math:`H^\dagger v` を必要としない解法は別の主題であり, 別のIssueが必要になる.
16. **出力に加算する積:** 規約を宣言させ, ゼロにする操作はライブラリが行う (提案) か, 現在と同じく呼び出し側のアダプターに任せるか.
17. **インストールされたものが自分自身について示す情報.** 段階1のビルド問い合わせは, コンパイル結果を変えるすべてのオプション
    (MPI, ``--enable-threadsafe``, ``zdot``) を報告する. #49はリンクの行, MPIの有無, Fortranコンパイラーを記録するが, 他のオプションは記録せず,
    利用側のコンパイラーとモジュールファイルの照合もしない.
    #49のファイルにも同じ一覧を持たせるか. また, 新しい層のインターフェースをテキストとしてインストールするか.

参考文献
--------

.. [gfortran-cptr] The GNU Fortran Compiler, "Working with C Pointers",
   https://gcc.gnu.org/onlinedocs/gfortran/Working-with-C-Pointers.html
.. [gfortran-roundtrip] "c_loc -> c_ptr -> c_f_pointer round trip", gfortran mailing list, April 2017,
   https://gcc.gnu.org/pipermail/fortran/2017-April/048455.html
.. [libgomp-devmem] GNU libgomp, "Device Memory Routines",
   https://gcc.gnu.org/onlinedocs/libgomp/Device-Memory-Routines.html
.. [gomp-status] The GOMP project, implementation status of OpenMP in GCC,
   https://gcc.gnu.org/projects/gomp/
