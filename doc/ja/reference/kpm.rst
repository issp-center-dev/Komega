.. _kpm:

カーネル多項式法 (libkomega)
----------------------------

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

