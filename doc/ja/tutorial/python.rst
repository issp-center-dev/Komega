.. _tutorialpython:

Pythonからグリーン関数を計算する
--------------------------------

モジュール ``komega`` (``python/komega.py``. ``PREFIX/share/komega/python`` にインストールされる)は, Pythonからライブラリを呼び出す.
Python 3とNumPy, および共有ライブラリ(``libkomega.so``)が必要である.
``komega.green`` は, 多数の周波数 :math:`z_k` について :math:`\langle l_a|(z_k - H)^{-1}|{\rm rhs}\rangle` を同時に計算する.
これは試験的なインターフェースである. モジュールのインストール方法やライブラリの探し方を含むリファレンスは :ref:`pythonapi` にある.

サンプル ``example/python/green_chain.py`` は, Cのチュートリアル(:ref:`tutorialgreen`)と同じ模型を使う.
100サイトのタイトバインディング鎖で, 最後のサイトに吸収があるため :math:`H` はエルミートではない.
行列は配列として与えることも, :math:`H v` と :math:`H^\dagger v` の2つの関数として与えることもできる.

.. literalinclude:: ../../../example/python/green_chain.py
   :language: python
   :start-after: [model]
   :end-before: [model-end]

**局所グリーン関数.** 行列と右辺 :math:`|i_0\rangle` を与え, ``left`` も同じベクトルにすると,
結果は1行で, :math:`G(\omega_k) = \langle i_0|(\omega_k + i\eta - H)^{-1}|i_0\rangle` である.

.. literalinclude:: ../../../example/python/green_chain.py
   :language: python
   :start-after: [local]
   :end-before: [local-end]
   :dedent: 4

``res.x`` の形状は ``(nl, nz)`` で, 1番目の添字が射影, 2番目の添字が周波数である.
``res.residual`` は各周波数の残差ベクトルのノルム, ``res.iterations`` は反復回数である.
``itermax`` 回の反復で収束しなかった計算は ``komega.NotConverged`` を送出する
(``strict=False`` とすると, 代わりに未収束の結果が返る).

**複数の射影.** ``left`` の列がベクトル :math:`\langle l_a|` である. ここでは3つのサイトを選ぶ.
行列は2つの関数で与え, 周波数は任意の複素数である.

.. literalinclude:: ../../../example/python/green_chain.py
   :language: python
   :start-after: [projections]
   :end-before: [projections-end]
   :dedent: 4

各周波数について保存されるのは射影した ``nl`` 個の成分だけで, 解ベクトルは保存されない.

.. code-block:: text

   $ python3 example/python/green_chain.py
   1. local Green's function: converged (100 iterations)

   #    omega       Re G          Im G       residual
      -2.5000 -6.561049e-01 -7.233591e-02   ...
   ...
   max |G - G_direct| = ...

   2. 3 projections, 7 frequencies: converged (100 iterations)
   ...
   max |x - x_direct| = ...
   OK

このプログラムは両方の結果を ``numpy.linalg.solve`` と比較する. 最初の表はCのサンプルの出力と同じ書式である.
``python3 example/python/green_chain.py --compare FILE`` は, ``example/c/green_chain`` の出力を ``FILE`` から読んで
数値を比較する(``make check`` はこれを行う).
インストールされたものも同じように実行できる: ``python3 PREFIX/share/komega/example/python/green_chain.py``
(``komega.py`` は ``PREFIX/share/komega/python`` から見つかる).

**複数の計算を同時に.** ``green`` は呼び出しの間ライブラリに何も残さないので, 別の計算の途中でも呼び出せる.
たとえば :math:`H` を掛ける関数の中から呼ぶことができる.

.. code-block:: python

   def matvec_with_self_energy(v):
       sigma = komega.green(H_bath, coupling @ v, [omega]).x[:, 0]   # 内側の計算
       return H @ v + coupling.conj().T @ sigma

``komega.BiCGObject`` は同じ反復を1ステップずつ進めるもので, 複数の計算を交互に進めるプログラムに向いている.
:ref:`pythonapi` を参照.

モジュールのその他のラッパー
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``komega.py`` の残りの部分は, テストと他のチュートリアルが使う小さなラッパーである.
これらはライブラリを試すためのツールであり, サポートされたインターフェースではない
(同じディレクトリの ``shiftk.py`` はミニアプリのPythonフロントエンドで,
``komega.py`` とともにインストールされる. :ref:`shiftklib` を参照).

.. code-block:: python

   import numpy as np
   import komega            # python/ の中で実行するか, PYTHONPATHに追加する

   n = 8
   H = np.diag(np.arange(1.0, n + 1)) + 0.1 * (np.eye(n, k=1) + np.eye(n, k=-1))
   b = np.ones(n)
   z = np.array([0.5 + 0.1j, 2.5 + 0.1j])

   res = komega.solve("cocg", H, b, z)       # x[:, k] = (z_k - H)^-1 b
   print(res.converged, res.iterations, res.x[:, 0])

   # 途中で止め, 続きを計算し, 行列ベクトル積なしで別のシフト点を求める
   first = komega.solve("cocg", H, b, z, itermax=3)
   res = komega.solve("cocg", H, b, z, restart=first.restart)
   new = komega.recalc("cocg", res.restart, np.array([1.5 + 0.1j]), nl=n)

第1引数で解法を選ぶ: ``"cg_r"``, ``"cg_c"``, ``"cocg"``, ``"bicg"``.
``komega.solve_block(H, B, z)`` は右辺ベクトルのブロック ``B`` に対してShifted block BiCG法を呼び出し
(線形従属な右辺ベクトルには ``deflation=True``. :ref:`tutorialblockdefl` 参照),
``komega.ss_points`` / ``komega.ss_eig`` / ``komega.ss_diagnose`` は櫻井・杉浦法のルーチンを呼び出す
(:ref:`tutorialssrank` でPythonから使っている).
ライブラリの場所は環境変数
``KOMEGA_LIB`` (``libkomega.so``)および ``KOMEGA_BLAS`` で指定できる.
``solve_block`` は ``libkomega_block.so`` (``KOMEGA_BLOCK_LIB``)を,
``ss_points`` / ``ss_eig`` / ``ss_diagnose`` は ``libkomega_ss.so`` (``KOMEGA_SS_LIB``)を必要とし,
どちらもLAPACKを必要とする(``KOMEGA_LAPACK``; BLASライブラリがLAPACKを含まない場合).
指定しなければ, これらのライブラリは ``libkomega.so`` と同じ場所で探される.

``komega.kpm_moments``, ``komega.kpm_dos``, ``komega.kpm_green`` はカーネル多項式法のルーチン
(:ref:`kpm`. ``libkomega.so`` に含まれる)を呼び出す. 例は :ref:`tutorialkpm` の最後にある.

時間発展(:ref:`expm`)は ``komega.expm`` で使うことができる
(``libkomega_expm.so`` とLAPACKが必要. ``KOMEGA_EXPM_LIB``, ``KOMEGA_LAPACK`` で指定できる).

.. code-block:: python

   psi0 = np.zeros(n, dtype=complex); psi0[0] = 1.0
   res = komega.expm(H, psi0, -1j * 0.5, tol=1e-10, mmax=30)   # exp(-0.5i H) psi0
   print(res.finished, res.nprod, res.nstep, res.error, res.psi)

``python/shiftk_tool.py`` は, ミニアプリ ``ShiftK.out`` 用の小さな入力を作成し,
その出力を直接解法と比較する.

.. code-block:: bash

   $ python3 python/shiftk_tool.py generate work --ndim 12 --kind complex
   $ python3 python/shiftk_tool.py check work --shiftk app/src/ShiftK.out
   PASS: ndim=12 nomega=41 max|G - G_ref| = ...

詳細は ``python/README.md`` を参照.
