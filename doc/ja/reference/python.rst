.. _pythonapi:

Pythonインターフェース(試験的)
==============================

.. warning::

   このページのインターフェースは, その土台であるライブラリのソルバーオブジェクト(:ref:`solverobjects`)と同じく **試験的** なものである.
   バージョン3.0.0より後に追加されたもので, 名前や引数は次のリリースまでに変わる可能性がある.

モジュール ``komega`` (ファイル ``python/komega.py``)は, ``ctypes`` を通して共有ライブラリを呼び出す.
コンパイルが必要なコードは含まない.
サポートの対象は, 多数の周波数でのグリーン関数の計算である.

.. code-block:: python

   import numpy as np
   import komega

   res = komega.green(H, rhs, z, left=L)    # res.x[a, k] = <l_a| (z_k - H)^-1 |rhs>

- ``komega.green`` : 計算全体を1回の呼び出しで行う. 行列はNumPy配列(または ``H @ v`` が使えるもの)か関数で与える.
- ``komega.BiCGObject`` : 同じ反復を1ステップずつ進める. 行列ベクトル積を自分で行うプログラム向け.
- ``komega.library_info``, ``komega.has_solver_objects`` : 使用中のライブラリと, その機能を調べる.

サンプルは ``example/python/green_chain.py`` である(:ref:`tutorialpython`).

何の上に作られているか
----------------------

``green`` と ``BiCGObject`` は ``libkomega`` のソルバーオブジェクト ``komega_bicg_solver_*`` (:ref:`solverobjects`)を使う.
したがって計算の状態はライブラリの中ではなくオブジェクトにある.
複数の計算を同時に進めることができ, ある計算の行列ベクトル積の中から別の計算を始めることもできる.
エラーの後はオブジェクトを破棄すれば, ライブラリは元の状態に戻る.
反復はPython側で回し, 1回の反復ごとに ``komega_bicg_solver_step`` を1回呼ぶ.
Cインターフェースの ``komega_bicg_green`` は使わない. Pythonの行列ベクトル積が送出した例外は,
ループの途中にあるCの関数を通り抜けることができないためである.
結果は ``komega_bicg_update`` と同じ数値である.

モジュールの残りの部分は以前からあるもので, そのまま残してある.

- ``komega.solve`` / ``komega.recalc`` / ``komega.Solver`` : 4つの手法の ``komega_<method>_init`` などの薄いラッパーで, リスタートができる.
  状態をライブラリの中に持つ(1つのプロセスで同時に1つの計算)もので, テストで使われている.
  収束しなかった場合は例外を送出せず, 未収束の結果を返す.
- ``komega.ss_points`` / ``ss_eig`` / ``ss_diagnose``, ``kpm_*``, ``expm``, ``solve_block`` : 他のライブラリのラッパーで, テストとサンプルで使われている.
- ``shiftk.py`` : ミニアプリShiftKのPythonフロントエンド(:ref:`shiftklib`)で, ``ShiftK.out`` の入力ファイルを読む.
  これはそのプログラムのためのコマンドであり, このページのインターフェースには含まれない. ライブラリを読み込むために ``komega`` をインポートする.

必要なもの
----------

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - 項目
     - バージョン
   * - Komega
     - ソルバーオブジェクトを持つ共有ライブラリ ``libkomega``, すなわちリリース3.0.0より新しいもの.
       3.0.0のライブラリでもモジュールのインポートと ``komega.solve`` はできるが, ``komega.green`` は ``KomegaError`` を送出する.
   * - Python
     - 3.8以降(3.12と3.13でテスト済み)
   * - NumPy
     - 1.17以降(1.26と2.xでテスト済み)
   * - OS
     - LinuxとmacOS (``libkomega.so`` / ``libkomega.dylib``). Windowsには対応していない.

ライブラリにはバージョン番号を返すルーチンがない.
そのためモジュールは必要なルーチンがあるかどうかを調べ(``komega.has_solver_objects()``), ない場合はその旨を伝える.
``komega.__version__`` (pipのパッケージのバージョンでもある)は, このファイルが属するリリースのバージョンである.
次のリリースまでは, ``komega.green`` を含むファイルでも ``configure.ac`` のバージョンと同じ3.0.0のままである.
この値からは, 読み込まれているライブラリがどれかは分からない. それを調べるのは ``has_solver_objects()`` である.

インストール
------------

モジュールは1つのファイルで, ライブラリは使うときに探される. 方法は3つある.

1. **インストールしない.** ``make install`` は ``komega.py`` を ``PREFIX/share/komega/python`` に置く.

   .. code-block:: bash

      $ export PYTHONPATH=PREFIX/share/komega/python
      $ python3 -m komega          # 見つかったものを表示し, 小さなテストを実行する

   そこからは, 何も設定しなくても ``PREFIX/lib`` のライブラリが見つかる.
   ソースツリーではディレクトリは ``python/`` で, ライブラリは ``src/.libs`` のものである.

2. **pipで仮想環境に入れる.** 同じディレクトリに ``pyproject.toml`` がある.

   .. code-block:: bash

      $ python3 -m venv venv
      $ cp -r PREFIX/share/komega/python komega_py       # pipは与えられたディレクトリの中でビルドする
      $ venv/bin/python -m pip install numpy ./komega_py
      $ export PKG_CONFIG_PATH=PREFIX/lib/pkgconfig${PKG_CONFIG_PATH:+:${PKG_CONFIG_PATH}}
      $ venv/bin/python -m komega

   pipは与えられたディレクトリにビルド用のファイルを書き込む. コピーを使えば, それらがインストール先に残らない
   (ソースツリーの ``python/`` も同じ方法で使え, そこにも残らない).
   インストールされるのは ``komega.py`` だけなので, ライブラリはモジュールの隣にはない.
   ``pkg-config``, 環境変数 ``KOMEGA_LIB``
   (フルパス. ``PREFIX/lib/libkomega.so``, macOSでは ``libkomega.dylib``), またはシステムのローダーを通して探される(次の節).
   pipはビルドのために ``setuptools`` を, またNumPyがなければNumPyをダウンロードする. ネットワークに接続できない場合は1番目の方法を使うか,
   NumPyとsetuptoolsがすでにある環境で
   ``pip install --no-build-isolation --no-deps ./komega_py`` とする.
   ソースツリーの ``python/test_install.sh`` はこの手順を一時ディレクトリで行い, 結果をNumPyと比較する
   (ビルド済みのツリーでは ``KOMEGA_LIB=$PWD/src/.libs/libkomega.so sh python/test_install.sh``).
   ``KOMEGA_C_OUTPUT`` で ``example/c/green_chain`` の出力を保存したファイルを指定すると, Cのサンプルとも比較する.

3. ``make check`` はソースツリーのモジュールでテストを実行する. そのために何かをインストールする必要はない.

パッケージはPyPIには公開していない. コンパイルされる拡張モジュールも含まない.
Fortranのライブラリは, これまでどおり ``configure`` と ``make`` でビルドしてインストールする.

.. _pythonlibs:

ライブラリを探す場所
--------------------

``libkomega`` は次の順に探され, 最初に見つかったファイルが読み込まれる.

1. ``komega.load(path)`` の引数
2. 環境変数 ``KOMEGA_LIB`` (``libkomega.so`` または ``libkomega.dylib`` のフルパス)
3. モジュールから見た ``../src/.libs`` (ソースツリー)
4. モジュールから見た ``../../../lib`` と ``../../../lib64`` (モジュールが ``PREFIX/share/komega/python`` にあるときの ``PREFIX/lib``)
5. ``pkg-config --variable=libdir komega`` が表示するディレクトリ(``PKG_CONFIG_PATH`` を ``PREFIX/lib/pkgconfig`` にする)
6. システムのローダー(``ctypes.util.find_library``)

パスが指定されていて読み込めない場合はエラー(``OSError``)であり, 他のライブラリを探しにいくことはない.
``libkomega`` には必要なBLASが記録されていないので, モジュールはその前にBLASのライブラリを読み込む.
``KOMEGA_BLAS`` (フルパス)が設定されていればそのライブラリを, なければシステムのローダーが見つける ``openblas`` または ``blas`` を読み込む.
他のライブラリ(``libkomega_ss``, ``libkomega_expm``, ``libkomega_block``. ``green`` には不要)は ``libkomega`` の隣で探される.
``KOMEGA_SS_LIB``, ``KOMEGA_EXPM_LIB``, ``KOMEGA_BLOCK_LIB``, ``KOMEGA_LAPACK`` で変更できる.
``komega.library_info()`` は辞書を返す. ``"libkomega"`` が使用中のライブラリのパス,
``"solver_objects"`` がソルバーオブジェクトの有無で, ``"module"``, ``"python"``, ``"numpy"`` は
モジュール, Python, NumPyのバージョンである.

``komega.green``
----------------

.. code-block:: python

   res = komega.green(H, rhs, z, left=None, nl=None, Hdag=None, hermitian=False,
                      itermax=1000, threshold=1e-12, strict=True)

すべてのシフト :math:`z_k` について :math:`x_{a k} = \langle l_a | (z_k - H)^{-1} | {\rm rhs} \rangle` を
Shifted BiCG法で同時に計算する. :math:`H` は一般の複素行列である.

.. list-table::
   :header-rows: 1
   :widths: 18 82

   * - 引数
     - 意味
   * - ``H``
     - 形状 ``(ndim, ndim)`` の行列(NumPy配列やSciPyの疎行列など, ``H @ v`` が定義されているもの),
       または関数 ``v -> H v``. 関数には長さ ``ndim`` の ``complex128`` 配列が渡される. この配列は ``green`` のものであり,
       書き換えたり保持したりしてはならない. 関数は形状 ``(ndim,)`` の配列を返し, それはコピーされる.
   * - ``rhs``
     - 右辺ベクトル. 1次元で, 実数でも複素数でもよい. その長さが ``ndim`` である.
   * - ``z``
     - シフト(周波数). 1次元で, 実数でも複素数でもよい. 1つ以上.
   * - ``left``
     - 列がベクトル :math:`l_a` である形状 ``(ndim, nl)`` の配列, またはベクトルが1つの場合は形状 ``(ndim,)`` の配列.
       デフォルトは最初の ``nl`` 個の単位ベクトル, すなわち解ベクトルの最初の ``nl`` 成分.
   * - ``nl``
     - ``left`` を与えないときの射影の数(デフォルトは ``ndim`` で, 解ベクトル全体).
       どちらの場合も :math:`1 \le` ``nl`` :math:`\le` ``ndim`` でなければならない.
   * - ``Hdag``
     - 行列または関数としての :math:`H^\dagger`. ``H`` が行列の場合のデフォルトは ``H.conj().T``.
       ``H`` が関数の場合は, ``hermitian=True`` でない限り必須.
   * - ``hermitian``
     - ``True`` : ``H`` はエルミートであり, 両方の積に ``H`` を使う.
   * - ``itermax``
     - 最大反復回数(1以上). 1回の反復で :math:`H` との積と :math:`H^\dagger` との積を1回ずつ行う.
   * - ``threshold``
     - すべてのシフトの残差ベクトルの2-ノルムがこの値を下回ると反復を止める.
       ライブラリと同じく絶対値である(``rhs`` のノルムに対する相対値ではない).
   * - ``strict``
     - ``True`` (デフォルト): 収束しなかった計算は ``komega.NotConverged`` を送出する.
       ``False`` : 結果を返すので, ``res.converged`` を確認する必要がある.

結果 ``res`` は名前付きタプルである.

.. list-table::
   :header-rows: 1
   :widths: 18 82

   * - フィールド
     - 意味
   * - ``x``
     - 形状 ``(nl, nz)`` の ``complex128`` 配列. **1番目の添字が射影, 2番目の添字がシフト** で,
       ``x[a, k]`` :math:`= x_{a k}` である. Fortranの順序(Cインターフェースの配置 ``x[a + nl * k]``)で格納される.
   * - ``converged``
     - すべてのシフトが収束していれば ``True``.
   * - ``code``, ``message``
     - 0 収束, 1 ``itermax`` に到達, 2から4 手法の破綻, 5 NaNまたはInfが現れた
       (:ref:`usage` の ``status[1]`` のコード). ``message`` は ``komega.GREEN_STATUS_MESSAGE`` の文字列.
   * - ``iterations``
     - 実行した反復の回数.
   * - ``residual``
     - 各シフトの残差ベクトルの2-ノルム. 形状 ``(nz,)``. 残差がないとき(最初の反復での失敗)は ``None``.
   * - ``status``
     - 最後の反復の3つの整数(:ref:`usage`). 反復をしなかった場合は ``None``.

**型とコピー.** 引数はすべてコピーされて ``complex128`` に変換される. 引数が書き換えられることはなく,
結果が引数とメモリを共有することもない. 実数の入力も受け付けるが, 結果は常に複素数である.
``res.x`` は新しい配列で, 呼び出し側のものである.
行列 ``H`` はコピーされない. ``H @ v`` を通して使われるので, 疎行列は疎行列のままである.
``rhs`` がゼロの場合, 結果はゼロで, 行列ベクトル積は行われない.

**エラー.**

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - 例外
     - 送出される場合
   * - ``ValueError``, ``TypeError``
     - 形状が合わない. ``rhs``, ``z``, ``left`` にNaNまたはInfがある. 行列ベクトル積が別の形状の配列を返した.
       ``itermax``, ``nl``, ``threshold`` が正しくない. 関数の ``H`` に ``Hdag`` が与えられていない.
   * - 行列ベクトル積の例外
     - ``H`` または ``Hdag`` が例外を送出した. そのまま伝えられる.
   * - ``komega.NotConverged``
     - 計算が収束せずに止まり, ``strict`` が真である. 属性 ``result`` は上で説明した結果である
       (``x`` は最後の反復のもの). ``komega.KomegaError`` のサブクラスである.
   * - ``komega.KomegaError``
     - ライブラリにソルバーオブジェクトがない(リリース3.0.0以前), またはライブラリがオブジェクトの生成を拒否した
       (MPIが初期化されているプロセスで, MPIつきでビルドしたライブラリを使った).
   * - ``OSError``
     - ライブラリが見つからない, または読み込めない.
   * - ``MemoryError``
     - ライブラリがオブジェクトのメモリを確保できなかった.

どの場合も, 例外が ``green`` を出る前にライブラリのオブジェクトは破棄され, 次の呼び出しは通常どおり動作する.
反復の途中で行列ベクトル積が返したNaNやInfは, それ自体は例外にならない.
``green`` は各反復の2つの積を調べ, その反復を行う前にコード5で止まる.
したがって ``x``, ``iterations``, ``residual``, ``status`` はそれまでの反復のものである
(最初の反復だった場合, ``residual`` と ``status`` は ``None``).
積が有限でも反復の中で数値がオーバーフローした場合は, ライブラリ自身がコード5を報告する.
そのとき ``x`` にはNaNやInfが含まれることがある.

``komega.BiCGObject``
---------------------

.. code-block:: python

   with komega.BiCGObject(ndim, nl, z, itermax=0, threshold=1e-12) as s:
       v2 = rhs.astype(complex)
       v4 = v2.copy()
       while True:
           r_l = L.conj().T @ v2                       # v2 の射影, 長さ nl
           status = s.step(H @ v2, v2, Hdag @ v4, v4, r_l)
           if status[0] < 0:
               break
       x = s.x.copy()

1つのオブジェクトが1つの計算である(``komega_bicg_solver_create`` ... ``komega_bicg_solver_destroy``).
オブジェクトは同時にいくつあってもよく, 任意の順序で進めることができる.

- ``BiCGObject(ndim, nl, z, ...)`` では :math:`1 \le` ``nl`` :math:`\le` ``ndim`` でなければならない. ``z`` はコピーされる.
- ``step(v12, v2, v14, v4, r_l)`` : ``komega_bicg_solver_step`` と同じ1回の反復.
  ベクトルは連続した ``complex128`` 配列(要素数 ``ndim`` と ``nl``. 最初の4つは書き込み可能)で, コピーされない.
  戻ったとき ``v2`` と ``v4`` には次に掛けるベクトルが入っており, ``v12`` と ``v14`` は作業領域として上書きされている.
  それ以外の配列は ``ValueError`` になる.
  ``status`` (3つの整数, :ref:`usage`)を返す. ``green`` と違い, ベクトルの中のNaNやInfは調べない.
  ライブラリの動作は :ref:`usage` に書かれているとおりである.
- ``x`` : 各ステップで更新される形状 ``(nl, nz)`` の配列. オブジェクトのものなので, 残しておくにはコピーする
  (``close()`` の後も有効である).
- ``residual()`` : ライブラリが持っている残差ベクトルの2-ノルム. 持っていないとき
  (最初の反復の前, または最初の反復が失敗したとき)は ``None``. 失敗したステップの後の値は,
  そのステップのものとは限らない.
- ``iterations`` : 実行した反復の回数.
- ``close()`` : ライブラリのオブジェクトを解放する. ``with`` 文が呼び出す. 単に捨てられたオブジェクトは,
  Pythonが回収するときに解放される. ``closed`` で解放済みかどうかが分かる.
  解放の後は ``step()`` と ``residual()`` が ``KomegaError`` を送出し, ``iterations`` は0になる.
  これらは ``with`` ブロックの中で読むこと.
- ``itermax = 0`` (デフォルト): 上限なしで, 反復の履歴を保存しない. ライブラリのリスタート用ルーチン
  (``komega_bicg_solver_restart``, ``_getcoef``, ``_getvec``)は, このバージョンではPythonから使えない.

制限
----

- **逐次のみ.** コミュニケータは渡さない. MPIつきでビルドしたライブラリは, MPIを初期化していないプロセスでは使える
  (そのとき1プロセスで動作する). MPIが初期化されている(たとえば ``mpi4py`` による)と, ライブラリはオブジェクトの生成を拒否し,
  ``KomegaError`` が送出される. PythonからのMPI対応は未定である.
- **スレッド.** 行列ベクトル積はPythonの関数であり, グローバルインタプリタロックのもとで実行される. ``green`` がそれらを
  並列化することはない. 別々の計算を, それぞれのオブジェクトで, 別々のPythonスレッドから実行してよい.
  1つのオブジェクトを2つのスレッドから同時に使ってはならない. NumPy内部のBLASや行列ベクトル積の中のOpenMPは通常どおり動作する.
- **手法.** オブジェクトがあるのはShifted BiCG法だけなので, ``green`` はエルミート行列や対称行列に対しても
  常にこの手法の2つの積を行う. 他の3つの手法は ``komega.solve`` から使える(同時に1つの計算).
- **大きさ.** ``ndim``, ``nl * nz``, ``nl * itermax`` はCの ``int`` に収まらなければならない.
- **コスト.** 1回の反復ごとにPythonからライブラリを1回呼ぶ. そのコストは, ごく小さな行列を除けば
  行列ベクトル積に比べて無視できる.
