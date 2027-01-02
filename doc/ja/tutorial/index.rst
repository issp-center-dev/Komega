.. _tutorial:

チュートリアル
==============

各ページでは, 1つのサンプルプログラムの全体を順に説明する.
最初のページは ``komega_wrap.h`` (:ref:`cwrapper`)を通して本ライブラリを使うCプログラム,
次のページは同じ計算をライブラリのルーチンを直接呼び出して行うFortranプログラムである.
3番目のページでは, ベクトルをMPIプロセスに分散して同じ計算を行う.
4番目のページでは, ソルバーオブジェクト(試験的)を使って1つのプロセスで2つのグリーン関数を計算する.
その後のページでは手法を1つずつ扱う. 行列ベクトル積をGPU上で計算する例のページもある.
続いてPythonからグリーン関数を計算する方法(試験的なインターフェース),
最後に既存のプログラムへライブラリを接続する方法(:ref:`tutorialintegration`)を示す.

.. toctree::
   :maxdepth: 1
   :caption: ライブラリ

   green_c
   green_fortran
   green_mpi
   objects
   ss
   ss_rank
   kpm
   expm
   block
   gpu
   python
   integration

ミニアプリ ShiftK (:ref:`shiftk`)には別のチュートリアルがある.

.. toctree::
   :maxdepth: 1
   :caption: ミニアプリ ShiftK

   shiftk_python
   shiftk_restart
   shiftk_c
