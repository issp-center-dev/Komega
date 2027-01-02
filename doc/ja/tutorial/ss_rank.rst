.. _tutorialssrank:

用いたベクトルから状態はいくつ見えるか (CとPython, 櫻井・杉浦法)
------------------------------------------------------------------

複数の右辺ベクトルを使うと, 櫻井・杉浦法は縮退した固有値を複数回返す.
これらの複製の重みは, 和だけが意味を持つ(:ref:`tutorialss`, :ref:`tutorialblock`).
``komega_ss_diagnose`` (リファレンス: :ref:`ssdiagnose`, 背景: :ref:`ssalgorithm`)は
この和をとり, その特異値とランクを返す.
ランクは, その固有値の状態のうち, 選んだベクトルから見えるものの数である.
``example/c/residue_rank.c`` (``install_dir/share/komega/example/c/`` にインストールされる)と,
同じ計算をPythonで行う ``example/python/residue_rank.py`` は, 答えが分かっている場合にこのルーチンを使い,
すべての数値を密行列の対角化と比べる.

模型は8サイトの反強磁性Heisenberg環である
(:math:`S = 1/2`, :math:`J = 1`, 周期境界, 全 :math:`S^z = 0`: 70状態).
:math:`E - E_0 = 1.1923549` の励起は二重に縮退している.
選んだサイト :math:`i_1, i_2, \ldots` (0から数える)に対して, ベクトルを

.. math::

   {\boldsymbol v}_a = {\hat S}^z_{i_a} | {\rm gs} \rangle

とし, 両側で同じものを使う(:math:`{\boldsymbol u}_a = {\boldsymbol v}_a`). このとき二重項の留数は
:math:`R = V^\dagger {\hat P}_E V` である. 円は :math:`E - E_0` で中心1.19, 半径0.1とする.
この円の内側には二重項だけがある.

ビルドと実行
~~~~~~~~~~~~

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/c work
   $ cd work
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas LAPACK_LIBS= run_rank

(``LAPACK_LIBS`` については :ref:`tutorialss` を参照).
ライブラリのビルドディレクトリで ``make check`` を行うと, この例もビルドして実行される.
出力は次のようになる.

.. code-block:: none

   dimension 70, E0 = -3.6510934089, 2 eigenvalues inside the circle at E - E0 = 1.1923549

   # sites  poles clusters rank  singular values of the summed residue  |R - R_ref|  rank of the input  weight in the circle / total
   {0}          1        1    1  1.847577e-02                   3.8e-16          1               0.073903
   {0,1}        2        1    2  3.154012e-02 5.411429e-03      8.8e-16          2               0.073903
   {0,4}        1        1    1  3.695155e-02 8.064391e-19      5.9e-16          2               0.073903

   # sites {0,1}:  nq nmom    tol  Hankel rank  poles  rank   |E - E_ref|   |tr R - tr R_ref|
                   8    2  1e-12            4      2   (2 clusters)
                   8    4  1e-12            8      2     2       3.9e-12             2.7e-08
                  16    4  1e-12            7      2     2       2.6e-14             2.8e-15
                  32    8  1e-12            4      2     2       2.7e-14             1.1e-15
                  64   16  1e-12            2      2     2       2.6e-14             8.6e-16
                  32    8  1e-06            2      2     2       2.7e-14             1.1e-15
                  32    8  1e-02            2      2     2       2.7e-14             1.1e-15
   OK

(aarch64上のgfortran / gcc 13とOpenBLASでの実測値. x86-64でも, 表示した桁まで一致した.
ただし丸め誤差の水準の数値, すなわち差の列と{0,4}の2番目の特異値は除く.)
各選択について, 参照値のエネルギーに期待通りのランクのクラスターが1つだけあり,
留数の和が参照値と :math:`10^{-8}` 以内で一致する場合に限り,
プログラムは ``OK`` を出力して終了ステータス0で終わる.

参照値
~~~~~~

ハミルトニアンを密行列として作り, そのすべての固有値と固有ベクトルを
この例の中でJacobi回転によって計算する(ライブラリのルーチンを使わないので,
参照値は検査対象のライブラリから独立である. Python版では ``numpy.linalg.eigh`` を使う).
これにより :math:`E_0`, 基底状態, 円の内側の2つの状態, および参照値
:math:`R_{\rm ref} = V^\dagger {\hat P}_E V` が得られる.

.. literalinclude:: ../../../example/c/residue_rank.c
   :language: c
   :start-after: [model]
   :end-before: [model-end]

応答行列と診断
~~~~~~~~~~~~~~

``g`` は :ref:`tutorialss` と同じように計算する. 右辺ベクトルごとにShifted BiCG法を1回実行し,
すべての求積点を同時に解く.

.. literalinclude:: ../../../example/c/residue_rank.c
   :language: c
   :start-after: [response]
   :end-before: [response-end]

``komega_ss_eig`` が極を, ``komega_ss_diagnose`` がクラスターを与える.
診断の2つの閾値は別々の数値であり, 結果とともに記録する.
``dist`` (ここでは :math:`10^{-6}`, エネルギーの単位)はどの極の和をとるかを決め,
``rank_tol`` (ここでは :math:`10^{-6}`, 最大の特異値に対する比)はその和のランクを決める.

.. literalinclude:: ../../../example/c/residue_rank.c
   :language: c
   :start-after: [diagnose]
   :end-before: [diagnose-end]

最初の表の読み方
~~~~~~~~~~~~~~~~

.. csv-table::
   :header: "サイト", "極の数", "留数のランク", ":math:`R` の特異値", "入力 :math:`V^\\dagger V` のランク"

   {0}, 1, 1, 0.018476, 1
   "{0, 1}", 2, 2, "0.031540, 0.0054114", 2
   "{0, 4}", 1, 1, "0.036952, (0)", 2

-  **{0}**: 1つのベクトルからは, 2つの状態の1つの線形結合しか見えない. 縮退度は2であるが, ランクは1である.
-  **{0, 1}**: 両方の状態が見える. ``komega_ss_eig`` は同じエネルギーに2つの極を返す.
   それぞれの留数はランク1であり, 丸め誤差に依存する.
   参照値の2つの特異値を持つのは, それらの和だけである.
-  **{0, 4}**: 2つのベクトルは独立である(Gram行列 :math:`V^\dagger V` の特異値は
   0.2997と0.2003). しかし二重項への射影は比例しており, この極でのランクは1である.
   ランクの低下はこの極で起きており, 入力の従属性によるものではない.
   出力の最後から2番目の列で, この2つの場合を区別できる.
-  ランクは縮退度の下界である(縮退度2に対して1, 2, 1).
   ベクトルの選び方によっては0にもなりうる. :math:`E - E_0 = 0.9514653` の準位がその例である.
   この準位はここで使った円の外側にあるが, この準位を囲む円をとっても見つからず,
   円の外側からモーメントに寄与することもない. (参照値の対角化において)
   :math:`{\hat S}^z_i | {\rm gs} \rangle` がその成分を持たないためである.
-  **総和則.** 最後の列は :math:`{\rm tr}\, R / {\rm tr}\, V^\dagger V = 0.0739` である.
   二重項は全体の重み
   :math:`\sum_a \langle {\rm gs} | ({\hat S}^z_{i_a})^2 | {\rm gs} \rangle = n_l / 4` の7.4 %を担う. この数値は円 :math:`|E - E_0 - 1.19| < 0.1` についてのものであり,
   残りの92.6 %は円の外側の固有値に属する.

パラメーターへの依存性
~~~~~~~~~~~~~~~~~~~~~~

2番目の表は, {0, 1}の計算を, 求積点の数 ``nq``, モーメントの数 ``nmom``,
``komega_ss_eig`` の打ち切り ``tol`` を変えて繰り返したものである.

.. literalinclude:: ../../../example/c/residue_rank.c
   :language: c
   :start-after: [sensitivity]
   :end-before: [sensitivity-end]

-  ``nq = 8, nmom = 2``: **statusが0のまま誤った答えになる.** ランク2のクラスター1つの代わりに, ランク1のクラスターが2つ現れる
   (位置は1.1922952と1.1923553. 縮退した準位が :math:`6 \times 10^{-5}` だけ分裂した対のように見える.
   2つの留数の和は, このときも参照値と :math:`10^{-6}` 以内で一致する).
   円の外側の見える準位(1.5059450と0.5226743. 中心から半径の3.2倍と6.7倍の位置)が
   8点では十分に減衰せず, 大きさ4のHankel行列にはそれらを収める余地がない.
   Hankel行列のランクがその大きさに等しいことが, 唯一の警告である.
-  ``nq = 8, nmom = 4``: ランク2のクラスターが1つ得られるが, かろうじて得られているにすぎない.
   位置(留数が最大の極)は参照値と :math:`4 \times 10^{-12}` の差で一致するが, 2つ目の極はそこから :math:`7 \times 10^{-7}` 離れており,
   ``dist`` をわずかに下回るだけである(これが ``spread`` である). 重みは :math:`3 \times 10^{-8}` ずれている.
   ここでもHankel行列のランクはその大きさ(8)に等しい.
-  ``nq = 16`` 以上では, 位置と重みは参照値と :math:`10^{-13}` 以下の差で一致する.
   円の外側の極が減衰するにつれて, Hankel行列のランクは2に近づく.
-  ``komega_ss_eig`` の打ち切り ``tol`` を :math:`10^{-12}` から :math:`10^{-2}` まで変えても, ここでは何も変わらなかった.
   二重項に対応するHankel行列の2つの特異値が, これよりずっと大きいためである.

実際の応用では参照値はない. ``nq``, ``nmom``, ``tol`` を変えて計算を繰り返し,
位置, 留数の和, ランクを比べること.

診断では分からないこと
~~~~~~~~~~~~~~~~~~~~~~

Python版はさらに2つの表を出力する(同じ計算機での実測値).

.. code-block:: none

   # sites {0,1}, one bond 1 + delta, dist = 1e-06:
   #   delta   true splitting  poles  clusters  ranks   spread        gap
       0e+00        1.332e-15      2         1  2       3.4e-14        inf
       1e-08        2.451e-10      2         1  2       2.5e-10        inf
       1e-06        2.451e-08      2         1  2       2.5e-08        inf
       1e-05        2.451e-07      2         1  2       2.5e-07        inf
       1e-04        2.446e-06      2         2  1 1     0.0e+00    2.4e-06
       1e-03        2.393e-05      2         2  1 1     0.0e+00    2.4e-05

   # sites {0,4}:  threshold of the solver  poles  sv(2)/sv(1)   rank with tol = 1e-6, 1e-9, 1e-12
                                   1e-13      1      3.7e-17   1, 1, 1
                                   1e-06      1      4.8e-17   1, 1, 1
                                   1e-04      2      2.5e-08   1, 2, 2

-  **近いが異なる固有値.** 1つのボンドを :math:`1 + \delta` に変えると二重項が分裂する.
   ``komega_ss_eig`` は分裂幅 :math:`2 \times 10^{-10}` まで2つの極を分離した.
   しかし ``dist`` :math:`= 10^{-6}` では, それより近い対はすべてランク2の1つのクラスターになり,
   縮退した二重項と区別がつかない. 異なるのは ``spread`` だけである(分裂幅に等しい. 縮退の場合は :math:`3 \times 10^{-14}`).
   したがってランク2は「``dist`` 以内に2つの状態がある」ことを意味し, 「二重に縮退した準位がある」ことは意味しない.
   分裂幅がそれより大きい場合には, ランク1のクラスターが2つになり, ``gap`` が分裂幅になる.
-  **雑音より小さいランクの閾値.** {0, 4}では, 2番目の特異値は厳密には0である.
   ソルバーの収束判定の閾値を :math:`10^{-4}` とすると, これが1番目の :math:`2.5 \times 10^{-8}` 倍になる
   (2つ目の極も現れる). ``rank_tol`` :math:`= 10^{-6}` ではランク1のままであるが,
   :math:`10^{-9}` と :math:`10^{-12}` では2になる. これを知らせるものはないので, 特異値そのものを見ること.
   閾値を :math:`10^{-2}` とした同じ計算では, 13個の極が返された. statusはすべて0であった.
-  **円の位置.** 二重項が中心から半径の0.9倍, 0.99倍, 0.999倍の位置に来るように円を動かしても,
   結果は変わらなかった(``nq = 16, nmom = 4`` で誤差は :math:`3 \times 10^{-12}` 未満).
   1.001倍では円の外側になり, 極は返されない. したがって, 円周が固有値を横切ると円内の重みは不連続に変わる.
   円周が固有値の近くを通らないようにすること.

Python
~~~~~~

``komega.ss_diagnose`` は同じルーチンである(``member`` は0から数え, 他のクラスターがない場合 ``gap`` は ``inf`` になる).

.. literalinclude:: ../../../example/python/residue_rank.py
   :language: python
   :start-after: [diagnose]
   :end-before: [diagnose-end]

.. code-block:: bash

   $ python3 install_dir/share/komega/example/python/residue_rank.py

Python 3とNumPy, および共有ライブラリが必要である
(:ref:`tutorialpython` と同じく, ``KOMEGA_LIB``, ``KOMEGA_BLAS``, ``KOMEGA_LAPACK`` でライブラリを指定できる).
このスクリプトは, 自身の位置からの相対パスで ``install_dir/share/komega/python`` の ``komega.py`` を読み込む.
スクリプトを別の場所にコピーして使う場合は ``PYTHONPATH=install_dir/share/komega/python`` を設定すること.
Cプログラムの2つの表と, 上の2つの表が出力される.

まとめ
~~~~~~

-  ランクを見る前に, 極の複製の留数の和をとること. ``komega_ss_diagnose`` がこれを行う.
-  ``dist`` とランクの閾値を結果とともに記録し, ``spread`` :math:`\ll` ``dist`` :math:`\ll` ``gap`` を確認すること.
-  ランクは縮退度の下界であり, ベクトルの選び方に依存する.
   ベクトルのGram行列のランクと比べること.
-  ランクが2以上であっても縮退の証明にはならない. ``dist`` より近い異なる固有値でも同じ結果になる.
-  数値の精度は ``g`` と ``komega_ss_eig`` の極の精度で決まる.
   ソルバーを十分に収束させ, Hankel行列のランクが ``nl*nmom`` より小さいことを確かめ, パラメーターを変えて繰り返すこと.
