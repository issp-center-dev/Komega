<a name= "japanese">
日本語 / [English](README.md#english)

<img src="doc/figs/komega.png" width="300">

[![CI](https://github.com/issp-center-dev/Komega/actions/workflows/ci.yml/badge.svg)](https://github.com/issp-center-dev/Komega/actions/workflows/ci.yml)
[![License: LGPL](https://img.shields.io/badge/License-LGPL-blue.svg)](COPYING.LESSER)
[![Documentation](https://img.shields.io/badge/docs-online-blue.svg)](https://issp-center-dev.github.io/Komega/)

# What ? 

Shifted-Krylov部分空間法に基づくソルバーライブラリと,
それを用いてHamiltonianと励起状態ベクトルから動的Green関数を計算するミニアプリである.

# Download

 * 最新版のパッケージはこちらから.
 
   https://github.com/issp-center-dev/Komega/releases/download/v2.0.0/komega-2.0.0.tar.gz

 * リリースノート
 
   https://github.com/issp-center-dev/Komega/releases/tag/v2.0.0
 * 過去のリリース
 
   https://github.com/issp-center-dev/Komega/releases

# Prerequisite

 * fortranコンパイラ
 * BLASライブラリ
 * LAPACKライブラリ(`libkomega_ss`, `libkomega_expm`, `libkomega_block`, テスト, ミニアプリで使用. `libkomega` 自体はBLASのみ)
 * MPIライブラリ(Optional)
 
# Documents

 * Manual for the Library
   * Japanese ([HTML](https://issp-center-dev.github.io/Komega/library/ja/_build/html/index.html)/[PDF](https://issp-center-dev.github.io/Komega/library/ja/_build/latex/komega.pdf))
   * English ([HTML](https://issp-center-dev.github.io/Komega/library/en/_build/html/index.html)/[PDF](https://issp-center-dev.github.io/Komega/library/en/_build/latex/komega.pdf))
 * Manual for the sample program
   * Japanese ([HTML](https://issp-center-dev.github.io/Komega/software/ja/_build/html/index.html)/[PDF](https://issp-center-dev.github.io/Komega/software/ja/_build/latex/shiftk.pdf))
   * English ([HTML](https://issp-center-dev.github.io/Komega/software/en/_build/html/index.html)/[PDF](https://issp-center-dev.github.io/Komega/software/en/_build/latex/shiftk.pdf))

# Directory Tree

 * `app/`: ミニアプリ関連のディレクトリ
   * `src/`: ミニアプリソースコードのディレクトリ
   * `sample/`: ミニアプリサンプル用ディレクトリ
     * `Shiftk.nb`: テスト用Mathematicaノートブック(開発者向け)
     * `denovo/`: ハミルトニアンや右辺ベクトルの入力ファイルを用いない場合の例
     * `from_file/`: ハミルトニアンや右辺ベクトルの入力ファイルを用いる場合の例
     * `chain_real/`, `chain_complex/`: `make check`で使われる小規模な(12サイト)`from_file`型の例. `python/README.md`を参照
 * `example/c/`: ライブラリを使うCプログラムの例(ライブラリのマニュアルのチュートリアルを参照)
 * `doc/`: ドキュメント用ディレクトリ
   * `index.html` : ドキュメントのトップページ
   * `library/`: ライブラリのドキュメントのディレクトリ
   * `software/`: ミニアプリのドキュメントのディレクトリ
 * `configure`: ビルド環境指定ファイル
 * `src/`: ライブラリ本体のディレクトリ
 * `test/`: ライブラリのテスト用ディレクトリ

# Install

もっともシンプルには次のとおりである.

 * コンソールで `$ ./configure --prefix=install_dir; make; make install` とタイプする.
   ただし`install_dir`はインストール先のディレクトリの絶対パスとする
   (以後各自のディレクトリ名で読み替えること).
 * `install_dir`で指定したディレクトリに以下のものが作られる.
   * `install_dir/lib/`内: 共有および静的ライブラリ
   * `install_dir/include/`内: C/C++用ヘッダーファイル(`komega.h`, `komega_wrap.h`, `komega_expm_wrap.h`)とFortranのモジュールファイル
   * `install_dir/bin/ShiftK.out`: ミニアプリ
   * `install_dir/share/komega/sample/`: ミニアプリのサンプル入力(`denovo/`, `from_file/`, `chain_real/`, `chain_complex/`)
   * `install_dir/share/komega/example/`: ライブラリを使うプログラムの例

詳しくはマニュアルを参照のこと.

# ミニアプリのテスト

 * `app/sample/denovo/`もしくは`app/sample/from_file/`ディレクトリに移動する.
   インストール済みの環境では, `install_dir/share/komega/sample/`以下の同名のディレクトリを
   書き込み可能な場所にコピーして使う.
 * `install_dir/bin/ShiftK.out namelist.def`とやる
   (あらかじめ環境変数`LD_LIBRARY_PATH`に`install_dir/lib`を追加しておく).
 * `dynamicalG.dat`などが作られると成功.
 * `namelist.def`の書式はマニュアル参照

# ライブラリの使用方法

## プログラム内での各ルーチンの呼び出し方

### fortran/C/C++の場合

マニュアル参照

## ライブラリのリンク方法

``` bash
$ gfortran myprog.f90 -L install_dir/lib -lkomega -lblas -I install_dir/include
$ gcc myprog.c -L install_dir/lib -lkomega -lblas -I install_dir/include
```
など.
静的ライブラリをC/C++から使う場合は, FortranおよびOpenMPのランタイムライブラリが追加されるように
Fortranコンパイラでリンクする
(例: `gcc -c myprog.c -I install_dir/include; gfortran myprog.o -L install_dir/lib -lkomega -lblas -fopenmp`).

動的リンクを行ったファイルを実行するときには,
環境変数`LD_LIBRARY_PATH`に`install_dir/lib`ディレクトリを追加しておく必要がある.

# ライブラリのテスト(Optional)

 * `test/`ディレクトリに移動する.
 * `$ ./solve_cc.x < complex_freq.in`とやる.
 * Residual vectorが十分小さくなっていれば成功
 * `solve_rc.x` も同様. `solve_cr.x`, `solve_rr.x` に関しては入力ファイル `real_freq.in` を使う.
 * `complex_freq.in`(名称は自由)のパラメーターは次の通り
   * `ndim`: 擬似ハミルトニアンの次元
   * `nl`: 射影のテスト用. 解ベクトルの先頭から`nl(<=ndim)`番目までを計算する.
   * `nz`: 振動数の点数
   * `itermax`: 最大反復回数
   * `threshold`: 収束判定のthreshold
   * `rnd_seed`: 擬似Hamiltonian生成のための乱数の種
   * このnamelistの後ろに振動数を1行に1個ずつ書く.
     
