.. _tutorialkpm:

カーネル多項式法による状態密度 (C)
----------------------------------

``example/c/dos_kpm.c`` (``install_dir/share/komega/example/c/`` にインストールされる)は,
``komega_kpm_*`` のルーチン (リファレンス: :ref:`kpm`, アルゴリズム: :ref:`kpmalgorithm`)を使う例である.
2000サイトの強束縛鎖について, 端のサイトでの局所状態密度

.. math::

   \rho(E) = \langle 0 | \delta(E - {\hat H}) | 0 \rangle

と, 複素エネルギーでのグリーン関数 :math:`\langle 0 | (z - {\hat H})^{-1} | 0 \rangle` を計算する.
線形方程式は解かない. チェビシェフモーメント
:math:`\mu_n = \langle 0 | T_n({\tilde H}) | 0 \rangle` を行列ベクトル積で一度計算すれば,
他のすべてはこの数値から得られる.
シフト線形方程式ソルバーと異なり, 計算コストはモーメントの数であらかじめ決まり,
これがスペクトル全体でのエネルギー分解能を決める.

ビルドと実行
~~~~~~~~~~~~

``install_dir`` はインストール先の絶対パスを表す.

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/c work
   $ cd work
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas run_kpm

リンクするのは ``libkomega`` とBLASだけである
(``BLAS_LIBS`` には使用する環境のBLASライブラリを指定する. この ``Makefile`` のデフォルトは ``-lblas``).
ライブラリのビルドディレクトリで ``make check`` を行うと, この例もビルドして実行される.

出力は次のようになる.

.. code-block:: none

   1. 200 moments from 100 products H v: status 0
      max |mu - mu_exact| = 1.56e-15
   2. komega_kpm_dos (Jackson kernel): status 0

   #     E        rho(E)      semi-infinite chain
      -1.50     0.210554     0.210542
      -1.25     0.248457     0.248481
      -1.00     0.275619     0.275664
      -0.75     0.295020     0.295081
      -0.50     0.308131     0.308202
      -0.25     0.315737     0.315813
       0.00     0.318232     0.318310
       0.25     0.315737     0.315813
       0.50     0.308131     0.308202
       0.75     0.295020     0.295081
       1.00     0.275619     0.275664
       1.25     0.248457     0.248481
       1.50     0.210554     0.210542
   max |rho - rho_exact| = 7.81e-05

   3. komega_kpm_green: status 0
      G(0.5+0.3i) = 0.2117558453 -0.8305420008i, |G - G_exact| = 1.57e-16
   OK

厳密値は半無限鎖のもの,
:math:`\rho(E) = \sqrt{4 t^2 - E^2} / (2 \pi t^2)` および
:math:`G(z) = (z - \sqrt{z^2 - 4 t^2}) / (2 t^2)`
(:math:`|z|` が大きいところで減衰する分枝)である.
2000サイトの鎖の端のサイトの最初の4000個のモーメントは, 半無限鎖のものに一致する.
末尾の桁はコンパイラやライブラリによって変わる.

ステップ1: 模型とモーメントの数
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/dos_kpm.c
   :language: c
   :start-after: [model]
   :end-before: [model-end]

行列はエルミートでなければならない. ライブラリが行列に触れるのはこの積を通してだけである.

.. literalinclude:: ../../../example/c/dos_kpm.c
   :language: c
   :start-after: [parameters]
   :end-before: [parameters-end]

ステップ2: 固有値の範囲
~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/dos_kpm.c
   :language: c
   :start-after: [init]
   :end-before: [init-end]

``emin`` と ``emax`` は行列のすべての固有値を含んでいなければならない.
この例では既知(:math:`|E| < 2 t`)であるが, 一般には安全な上下界
(たとえばGershgorinの円, もしくはLanczos法による見積もりを十分に広げたもの)を使う.
これは呼び出し側の責任である.
チェビシェフベクトルが発散すれば ``komega_kpm_update`` は ``status[1] = 2`` で停止するが,
わずかに外にある固有値や, 右辺ベクトルでの重みが小さい固有値は,
検出されないまま高次のモーメントを狂わせることがある( :ref:`kpm` の注意を参照).
右辺ベクトルは ``v2`` に入れて ``komega_kpm_init`` に渡す.
このルーチンは, 最大の要素が1/2と1の間になるようにベクトルを2の冪で割り
(この例では ``v2[0]`` は0.5になる), その因子を記憶する.
モーメントは元のベクトルに対するものであり,
ベクトル全体のスケールによってライブラリ内の内積がオーバーフローもしくはアンダーフローすることはない
(行列との積は呼び出し側の責任である. 保証される内容は :ref:`kpm` の ``komega_kpm_init`` を参照).
``v2`` は返されたまま使うこと.
``idouble = 1`` は1回の積からモーメントを2つ得る指定であり,
ブラとケットが同じベクトルなので可能である.
失敗した場合(引数が不正, ``v2`` にNaNまたはInfがある, すでにモーメントの計算が進行中である),
``komega_kpm_init`` は ``status[0]`` に負の値を返す(どの場合かは ``status[1]`` でわかる).

ステップ3: モーメント
~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/dos_kpm.c
   :language: c
   :start-after: [loop]
   :end-before: [loop-end]

ループはソルバーと同じリバースコミュニケーションである.
``status[0]`` が負になるまで, ``v2`` に返されたベクトルに行列を掛けて ``komega_kpm_update`` を呼ぶ.
終了後, ``status[1]`` が成否を, ``status[2]`` が ``mu`` に入っているモーメントの数を示す.
ブラがケットと異なる場合(``idouble = 0``)は, 各呼び出しの前に
``v_l[a]`` :math:`= \langle {\boldsymbol l}_a |` ``v2`` :math:`\rangle` を(``v2`` はそのまま使って)計算する.
このとき呼び出しは ``nmom`` 回必要であり, 最後の呼び出しの前の積は省略できる.
以降のステップに必要なのは配列 ``mu`` だけである. ファイルに保存して後で使うこともできる.

ステップ4: 状態密度
~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/dos_kpm.c
   :language: c
   :start-after: [dos]
   :end-before: [dos-end]

エネルギーは任意である. 同じモーメントをどのようなグリッド, どのカーネルにも使える.
Jacksonカーネルでは状態密度は非負になり, 各固有値は,
スペクトルの中央で幅 :math:`\pi a / N` のガウス関数に近い形に広げられる
(:math:`a`: 区間の半幅, :math:`N`: モーメントの数. この例では0.03).
これより細かい構造, たとえばこの鎖の個々の準位(間隔0.003)は均されて見えない.
分解能を上げるにはモーメント, すなわち行列ベクトル積を増やすしかない.

.. csv-table::
   :header: "NMOM", "行列ベクトル積", "rho の最大誤差"
   :widths: 10, 10, 20

   50, 25, 1.2e-03
   200, 100, 7.8e-05
   800, 400, 4.9e-06

(``make clean`` の後に ``make CFLAGS="-O2 -DNMOM=50" ... run_kpm`` とする.
最後の判定 ``OK`` が表示されるのはデフォルト値の場合だけである.)
``kernel = 2`` (Lorentz)では, かわりに小さな虚部を持つグリーン関数と同じローレンツ型の広がりになる.
``kernel = 0`` (カーネルなし)は実軸上では使うべきではない.

ステップ5: グリーン関数
~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/dos_kpm.c
   :language: c
   :start-after: [green]
   :end-before: [green-end]

実軸から離れたところでは, グリーン関数のチェビシェフ級数は等比級数的に収束する.
そのためカーネルは不要であり, この例では丸め誤差の精度で結果が得られている.
区間の内側の実数のエネルギーに対しては ``komega_kpm_green`` は遅延グリーン関数の値を返し,
モーメントが実数であれば(ブラとケットが同じベクトルであるこの例はそうである),
その虚部は同じカーネルでの ``komega_kpm_dos`` の結果の :math:`-\pi` 倍である.

Pythonから
~~~~~~~~~~

``python/`` のテスト用ツール(:ref:`tutorialpython` を参照)による同じ手順.

.. code-block:: python

   import numpy as np
   import komega

   n = 2000
   H = -(np.eye(n, k=1) + np.eye(n, k=-1))
   b = np.zeros(n); b[0] = 1.0

   mu = komega.kpm_moments(H, b, 200, -2.0, 2.0)          # <b|T_n|b>, 積は100回
   e = np.linspace(-1.5, 1.5, 13)
   rho = komega.kpm_dos(mu, -2.0, 2.0, e, kernel="jackson").real
   g = komega.kpm_green(mu, -2.0, 2.0, [0.5 + 0.3j])

