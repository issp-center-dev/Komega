.. _top:

Kω マニュアル
=============

:math:`K\omega` はクリロフ部分空間法に基づくシフト線形方程式群ソルバーライブラリである.
バージョン3.0.0からは, 呼び出し側が与える同じ行列ベクトル積の上に作られた4つの手法も含む.
ライブラリが行列そのものを受け取ることはない.
本マニュアルではライブラリとそのミニアプリ ShiftK を説明する.

どこから読むか
--------------

.. grid:: 1 2 2 3
   :gutter: 2

   .. grid-item-card:: 多数の周波数でのGreen関数

      Shifted CG, COCG, BiCG法.

      * :ref:`Cのチュートリアル <tutorialgreen>`
      * :ref:`Fortranのチュートリアル <tutorialfortran>`
      * :ref:`MPIプロセスに分散したベクトル <tutorialmpi>`
      * :ref:`GPU上での積 (OpenMP target) <tutorialgpu>`
      * :ref:`シフト型ソルバーのリファレンス <usage>`

   .. grid-item-card:: 円の内側の固有値

      櫻井・杉浦法.

      * :ref:`櫻井・杉浦法のチュートリアル <tutorialss>`
      * :ref:`縮退した固有値の留数のランク <tutorialssrank>`
      * :ref:`libkomega_ss のリファレンス <ss>`

   .. grid-item-card:: 状態密度

      カーネル多項式法.

      * :ref:`カーネル多項式法のチュートリアル <tutorialkpm>`
      * :ref:`カーネル多項式法のリファレンス <kpm>`

   .. grid-item-card:: 時間発展

      :math:`\exp(c{\hat H}){\boldsymbol v}` のクリロフ部分空間法.

      * :ref:`時間発展のチュートリアル <tutorialexpm>`
      * :ref:`libkomega_expm のリファレンス <expm>`

   .. grid-item-card:: 複数の右辺

      Shifted block BiCG法.

      * :ref:`ブロックソルバーのチュートリアル <tutorialblock>`
      * :ref:`libkomega_block のリファレンス <block>`

   .. grid-item-card:: プログラムを書かずに計算する

      ミニアプリ ShiftK. コマンドラインまたはPythonから使える.
      そのライブラリはCからも呼び出せる.

      * :ref:`PythonからShiftKを使う <shiftkpython>`
      * :ref:`ShiftKのマニュアル <shiftk>`

どの手法がどのライブラリを必要とするかは :ref:`overview` に,
ビルドとリンクの方法は :ref:`install` にまとめてある.

最初の実行
----------

インストール(:ref:`install`)の後, 最初のサンプルは次のようにビルドして実行する.
``install_dir`` はインストール先の絶対パスを表す.

.. tab-set::

   .. tab-item:: C

      .. code-block:: bash

         $ cp -r install_dir/share/komega/example/c work
         $ cd work
         $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas run

      ``BLAS_LIBS`` には使用する環境のBLASライブラリを指定する(サンプルの ``Makefile`` のデフォルトは ``-lblas``).
      MPI版のライブラリでは ``FC=mpif90`` を加える.
      プログラムの説明は :ref:`tutorialgreen` にある.

   .. tab-item:: Fortran

      .. code-block:: bash

         $ cp -r install_dir/share/komega/example/fortran work_fortran
         $ cd work_fortran
         $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas run

      ``BLAS_LIBS`` には使用する環境のBLASライブラリを指定する(サンプルの ``Makefile`` のデフォルトは ``-lblas``).
      MPI版のライブラリでは ``FC=mpif90`` を加える.
      プログラムの説明は :ref:`tutorialfortran` にある.

   .. tab-item:: Python

      .. code-block:: bash

         $ cp -r install_dir/share/komega/sample/chain_complex . ; cd chain_complex
         $ python3 install_dir/share/komega/python/shiftk.py namelist.def

      Python 3とNumPyが必要である.
      これはミニアプリ ShiftK を実行する. 説明は :ref:`shiftkpython` にある.

目次
----

.. toctree::
   :maxdepth: 1
   :caption: はじめに

   overview
   install
   tutorial/index

.. toctree::
   :maxdepth: 1
   :caption: リファレンス

   reference/index
   algorithm
   app/index

.. toctree::
   :maxdepth: 1
   :caption: 開発

   development/index

.. toctree::
   :maxdepth: 1
   :caption: このソフトウェアについて

   release_notes
   license
   contact
   references
