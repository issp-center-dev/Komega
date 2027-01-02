.. _ss:

櫻井・杉浦法 (libkomega_ss)
---------------------------

以下の2つのルーチンは, 複素平面上の円の内部にある :math:`{\hat H}` の固有値とその重みを,
シフト線形方程式ソルバーの射影された解から計算する( :ref:`ssalgorithm` 参照).
3つ目のルーチン ``komega_ss_diagnose`` (:ref:`ssdiagnose`)は, 各固有値の複製の重みの和をとり,
その和のランクを返す.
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
#. 必要に応じて, その結果を ``komega_ss_diagnose`` に渡す.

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
      ``komega_ss_diagnose`` (:ref:`ssdiagnose`)はこの和とそのランクを計算する.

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

.. _ssdiagnose:

komega_ss_diagnose
~~~~~~~~~~~~~~~~~~

このルーチンは ``komega_ss_eig`` の出力を後処理する.
近くにある極をクラスターにまとめ, クラスターごとに留数の和をとり,
その和の特異値と数値的なランクを返す.
あわせて, クラスターがはっきり定まっているかどうかを示す2つの数値を返す.
``komega_ss_eig`` とその ``status`` の意味は変わらない.
次の問いに答えるための道具である: *この固有値の状態のうち, 用いたベクトルからいくつ見えているか.*
これらの数値が何を意味し, 何を証明しないかは, 以下の注意と :ref:`ssalgorithm` で説明する.
具体例は :ref:`tutorialssrank` にある.

構文

   Fortran

   .. code-block:: fortran

       CALL komega_ss_diagnose(nl, neig, eig, weight, dist, tol, ncl, ceig, cweight, &
       &                       member, sv, rank, spread, gap, status)

   C/C++

   .. code-block:: c

       komega_ss_diagnose(&nl, &neig, eig, weight, &dist, &tol, &ncl, ceig, cweight,
                          member, sv, rank, spread, gap, status);

パラメーター

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nl, neig
      COMPLEX(8),INTENT(IN) :: eig(neig), weight(nl,nl,neig)
   ..

      ``komega_ss_eig`` の出力(``nl`` はそれに与えた値). ``neig = 0`` でもよく, その場合 ``ncl = 0`` となる.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: dist
   ..

      クラスターの許容距離. 単位は :math:`{\hat H}` と同じである(``dist`` :math:`\ge 0`).
      2つの極は, 距離 :math:`|` ``eig(i) - eig(j)`` :math:`|` が ``dist`` 以下である場合,
      もしくはそのような組の連鎖でつながる場合に, 同じクラスターに属する.
      ``dist = 0`` では一致する極だけがまとめられる.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: tol
   ..

      ランクの閾値(:math:`0 \le` ``tol`` :math:`< 1`).
      クラスターのランクは, 留数の和の特異値のうち, 最大の特異値の
      :math:`\max(` ``tol`` :math:`, n_l \varepsilon)` 倍より大きいものの数である
      (:math:`\varepsilon` は計算機イプシロン). したがって ``tol = 0`` は特異値の丸め誤差の水準を意味するが,
      これは実際の留数の精度より小さい.
      ``tol`` は ``g`` の相対精度より大きくとること(注意を参照).
      ``dist`` と ``tol`` は別々の閾値である. 前者はどの極の和をとるかを決め,
      後者はその和のランクを決める.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: ncl
   ..

      クラスターの数(:math:`\le` ``neig``).
      以下の配列は ``neig`` 個のクラスターが入る大きさでなければならない.
      最初の ``ncl`` 個に結果が入り, ``neig`` 番目までの残りは0になる.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: ceig(neig)
   ..

      クラスターの位置. クラスターに属する極のうち, 留数が最大のものの位置である
      (``weight(:,:,i)`` のFrobeniusノルムで比べる. 等しいものがある場合は最初の極.
      したがって, クラスターの留数がすべて0の場合は最初の極になる).
      ``eig`` のその要素をそのまま写したものであり, 平均はとらない.
      クラスターの他の極とそこからの距離は, ``spread`` 以下である.
      クラスターの番号は, 最初に現れる極の順につけられる.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: cweight(nl,nl,neig)
   ..

      ``cweight(a,b,c)``: クラスター ``c`` に属する極 ``i`` についての ``weight(a,b,i)`` の和
      (C/C++では ``cweight[a + nl*(b + nl*c)]``).
      :math:`{\hat H}` がエルミートの場合には
      :math:`{\boldsymbol u}_a^\dagger {\hat P}_c {\boldsymbol v}_b`
      となる. ここで :math:`{\hat P}_c` はクラスター内の固有値の固有空間への射影である.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: member(neig)
   ..

      ``member(i)``: 極 ``i`` が属するクラスターの番号. 1から ``ncl`` までの値をとる
      (C/C++でも同じ. Pythonの関数 ``komega.ss_diagnose`` では0から数える).

   .. code-block:: fortran

      REAL(8),INTENT(OUT) :: sv(nl,neig)
   ..

      ``sv(1:nl,c)``: ``cweight(:,:,c)`` の特異値. 大きい順に並ぶ
      (C/C++では ``sv[k + nl*c]``).
      与えられた留数そのものの特異値であり,
      :math:`{\boldsymbol u}_a` と :math:`{\boldsymbol v}_b` の長さに依存する.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: rank(neig)
   ..

      ``rank(c)``: 閾値 ``tol`` での ``cweight(:,:,c)`` の数値的なランク. 和が0の場合は0.

   .. code-block:: fortran

      REAL(8),INTENT(OUT) :: spread(neig), gap(neig)
   ..

      ``spread(c)``: クラスター ``c`` に属する2つの極の距離の最大値
      (極が1つのクラスターでは0).
      ``gap(c)``: クラスター ``c`` の極と他のクラスターの極との距離の最小値.
      他のクラスターがない場合は, その型の最大の数(``HUGE(1d0)``, Cでは ``DBL_MAX``, Pythonでは ``inf``)となる.
      ``dist`` がクラスターをはっきり分けているのは, すべてのクラスターについて
      ``spread(c)`` :math:`\ll` ``dist`` :math:`\ll` ``gap(c)`` である場合に限られる.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status(2)
   ..

      ``status(1)``: 成功した場合は ``0``, 引数が不正な場合は ``1``,
      LAPACKが失敗した場合や結果がオーバーフローした場合は ``2``, 入力にNaNもしくはInfが含まれる場合は ``3``
      (``komega_ss_eig`` と同じ意味).
      0でない場合, ``ncl`` は0であり, 出力配列は0である
      (``nl < 1`` もしくは ``neig < 0`` の場合, 配列には書き込まれない).

      ``status(2)``: ``spread`` が ``dist`` より大きいクラスターの数.
      そのようなクラスターは極の連鎖でできたものであり, ``dist`` はその大きさを表していない.

注意

-  **ランクが表すもの.** :math:`{\hat H}` がエルミートの場合, 固有値 :math:`E` の留数の和は
   :math:`U^\dagger {\hat P}_E V` である. ここで :math:`U = ({\boldsymbol u}_1, \ldots, {\boldsymbol u}_{n_l})`,
   :math:`V = ({\boldsymbol v}_1, \ldots, {\boldsymbol v}_{n_l})` とした.
   そのランクは, 固有空間の状態のうち, 両側のベクトルからともに見えるものの数である.
   これは縮退度以下であり, :math:`n_l` 以下でもある.
   すなわち **縮退度の下界であって, 縮退度そのものではない**.
   ベクトルと直交する状態(例えば対称性による)は数えられない.
   どの状態も見えない固有値はそもそも現れない.
-  **3つの異なる数.**
   Hankel行列のランク(``komega_ss_eig`` の ``status(2)``)は,
   円の内側の極 *および* 円の外側の無視できない極を, それぞれ分離できた数だけ数える.
   これは円全体と ``nq``, ``nmom``, ``tol`` で決まる量である.
   留数の和のランクは1つのクラスターについての量である.
   縮退度は :math:`{\hat H}` の性質であり, この方法の出力ではない.
-  **ベクトルとランク.** 右辺ベクトルが独立であっても, ランクが最大になるとは限らない.
   ベクトル自体は独立でも, 固有空間への射影が従属であればランクは下がる.
   この2つの場合を区別するには, 入力のGram行列
   :math:`V^\dagger V` のランクと比べる(:math:`U \ne V` の場合は :math:`U^\dagger U` のランクとも比べる.
   :ref:`tutorialssrank`: 独立な2つのベクトルで, 極でのランクは1).
-  **クラスターは縮退の証明ではない.** ``dist`` より近い2つの異なる固有値は和をとられ,
   その和のランクは両者をあわせたものになる. ベクトルからそれぞれの固有値の独立な線形結合が見える場合
   (かつ ``nl`` :math:`\ge 2` の場合)には, 二重縮退の場合と同じく2になる. 2つの留数が比例する場合や ``nl = 1`` の場合には1になる.
   手がかりは ``spread`` だけである. 厳密に縮退した固有値では丸め誤差の程度
   (例では :math:`3 \times 10^{-14}`)であり, 分裂した対では分裂幅であった.
   逆に, ``dist`` が1つの固有値の複製のばらつきより小さいと, それらは別々のままになる.
   このとき各複製の留数のランクは, 留数が正確である限り1である
   (残りの特異値は留数の誤差の程度であり, ``tol`` と比べることになる).
   ``spread`` と ``gap`` を確認し, 別の ``dist`` でも試すこと.
-  **ランクの閾値と入力の雑音.**
   留数の精度は ``g`` の精度で決まる. :ref:`tutorialssrank` の例では,
   ソルバーの収束判定の閾値を :math:`10^{-4}` とすると, 厳密には0である2番目の特異値が
   1番目の :math:`2.5 \times 10^{-8}` 倍になった.
   ``tol`` :math:`= 10^{-6}` ではランク1, ``tol`` :math:`= 10^{-9}` では誤ったランク2となり, どちらもstatusは0であった.
   特異値そのものを見ること. 残す特異値と捨てる特異値の間にはっきりした隔たりが必要である.
-  **このルーチンは** ``komega_ss_eig`` **の誤差をすべて引き継ぐ.**
   求積点やモーメントが少なすぎると, statusが0のまま誤った極と誤った留数が得られる
   (``komega_ss_eig`` の ``status(2) = nl*nmom`` となる例が :ref:`tutorialssrank` にある: ランク2のクラスター1つの代わりに, ランク1のクラスターが2つ現れる).
   ``nq``, ``nmom``, ``tol`` を変えて計算を繰り返し, 位置, 留数の和, ランクを比べること.
   上で述べた, 円内の固有値の数による精度の低下もそのままあてはまる.
-  **総和則.** ``cweight`` のトレースをクラスターについて足したものは, 円の内側の重みだけである.
   :math:`U = V` の場合, 全体の重みは :math:`{\rm tr}\, V^\dagger V` である. その差は
   円の外側の固有値の重みと, 円の内側で見逃された固有値の重みである.
   このような数値を示す場合には, 円もあわせて示すこと.
-  :math:`{\hat H}` が非エルミートの場合, クラスターの固有値が半単純であれば, 留数の和は
   スペクトル射影 :math:`{\hat P}_c` を用いて :math:`U^\dagger {\hat P}_c V` となる.
   不完全な固有値(Jordanブロック)は高次の極を与えるが, ``komega_ss_eig`` はそれを表現しない.
-  このルーチンは内部状態を持たず, 通信も行わない. 計算量は
   ``neig**2`` 程度の距離の計算と, 大きさ ``nl`` の特異値分解 ``ncl`` 回である.
