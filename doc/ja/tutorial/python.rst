.. _tutorialpython:

Pythonからライブラリを試す
--------------------------

ソースツリーの ``python/`` ディレクトリにテスト用の小さなツールがある.
Python 3とNumPy, および共有ライブラリ(``libkomega.so``)が必要である.
これらはテスト用のツールであり, ライブラリのサポートされたPythonインターフェースではない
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
