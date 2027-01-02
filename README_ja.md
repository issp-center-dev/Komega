<a name= "japanese">
日本語 / [English](README.md#english)

<img src="doc/figs/komega.png" width="300">

[![CI](https://github.com/issp-center-dev/Komega/actions/workflows/ci.yml/badge.svg)](https://github.com/issp-center-dev/Komega/actions/workflows/ci.yml)
[![License: LGPL](https://img.shields.io/badge/License-LGPL-blue.svg)](COPYING.LESSER)
[![Documentation](https://img.shields.io/badge/docs-online-blue.svg)](https://issp-center-dev.github.io/Komega/)

# What ? 

Shifted-Krylov部分空間法に基づくソルバーライブラリと,
それを用いてHamiltonianと励起状態ベクトルから動的Green関数を計算するミニアプリである.

ライブラリは行列そのものを受け取らず, 行列とベクトルの積は呼び出し側が与える.
バージョン3.0.0からは, シフト型ソルバーに加えて, 同じ積の上に作られた4つの手法を含む.

| 計算するもの | 手法 | ライブラリ | 必要なもの | MPI |
|---|---|---|---|---|
| 多数の `z` でのGreen関数 `<i\|(z-H)^{-1}\|j>` を同時に | Shifted CG, COCG, BiCG法 | `libkomega` | BLAS | 対応 |
| 複素平面上の円の内側の固有値とその重み | 櫻井・杉浦法(シフト型ソルバーの解の後処理) | `libkomega_ss` | LAPACK | 不要(射影された解だけを扱う) |
| スペクトル全体の状態密度とGreen関数(積の回数は固定) | カーネル多項式法(KPM) | `libkomega` | BLAS | 対応 |
| `exp(cH)v`(実時間・虚時間発展), 誤差の見積もり付き | クリロフ部分空間法 | `libkomega_expm` | LAPACK | 対応 |
| 複数の右辺のGreen関数を1つのクリロフ過程で | Shifted block BiCG法 | `libkomega_block` | LAPACK | 対応 |

それぞれについて, リファレンスの節, サンプルプログラム付きのチュートリアル
(`example/c/`. シフト型ソルバーは `example/fortran/` にもある)があり, Pythonから試すこともできる(`python/README.md`).
ミニアプリ `ShiftK.out` が使うのはシフト型ソルバー(COCGとBiCG)である. その計算部分はライブラリ `libshiftk`
になっており, Pythonフロントエンド `python/shiftk.py` では同じ入力に対してカーネル多項式法と櫻井・杉浦法も使える
(下の「ミニアプリのテスト」を参照).
バージョン2.0.0からの変更点と, 2.0.0向けに書かれたプログラムが知っておくべきことは [NEWS.md](NEWS.md) にまとめてある(英語).

# Download

 * 最新版のパッケージはこちらから.
 
   https://github.com/issp-center-dev/Komega/releases/download/v3.0.0/komega-3.0.0.tar.gz

 * リリースノート
 
   https://github.com/issp-center-dev/Komega/releases/tag/v3.0.0
 * 過去のリリース
 
   https://github.com/issp-center-dev/Komega/releases

# 引用について

Kωを用いた成果を発表する際は, 使用したバージョンのソフトウェアと, 手法およびライブラリを説明した論文の両方を引用していただきたい.

 * ソフトウェア(バージョン3.0.0. ソフトウェアのDOIはまだ発行されていない):

   Kω, version 3.0.0 (2026), https://github.com/issp-center-dev/Komega/releases/tag/v3.0.0

 * 論文:

   T. Hoshi, M. Kawamura, K. Yoshimi, Y. Motoyama, T. Misawa, Y. Yamaji, S. Todo, N. Kawashima, and T. Sogabe,
   "Kω — Open-source library for the shifted Krylov subspace method of the form (zI−H)x=b",
   Comput. Phys. Commun. **258**, 107536 (2021). https://doi.org/10.1016/j.cpc.2020.107536

論文のDOIと, Mendeley Dataにある旧版(バージョン2.0.0-r1b)のプログラムのDOIは, バージョン3.0.0を指すものではない.
同じ情報は [CITATION.cff](CITATION.cff) にある. GitHubの "Cite this repository" で得られるBibTeXはソフトウェアのものだけなので, 論文は別に引用する.
Kωを同梱するプログラム(HΦなど)を使った場合は, そのプログラムが含むKωのバージョンを引用する
(ほかのバージョン: https://github.com/issp-center-dev/Komega/releases).

# Prerequisite

 * fortranコンパイラ
 * BLASライブラリ
 * LAPACKライブラリ(`libkomega_ss`, `libkomega_expm`, `libkomega_block`, テスト, ミニアプリで使用. `libkomega` 自体はBLASのみ)
 * MPIライブラリ(Optional)
 
# Documents

マニュアルはライブラリとミニアプリの両方を扱う(チュートリアル, リファレンス, アルゴリズム).

 * [マニュアル](https://issp-center-dev.github.io/Komega/) (全バージョンの一覧. 先頭のリンクは最新のリリース版, 3.0.0のリリースまでは開発版を開く)
 * リリース版(`stable`, 3.0.0以降)
   * 日本語 ([HTML](https://issp-center-dev.github.io/Komega/stable/ja/index.html)/[PDF](https://issp-center-dev.github.io/Komega/stable/ja/komega.pdf))
   * 英語 ([HTML](https://issp-center-dev.github.io/Komega/stable/en/index.html)/[PDF](https://issp-center-dev.github.io/Komega/stable/en/komega.pdf))
 * 開発版(`latest`, `master`ブランチ)
   * 日本語 ([HTML](https://issp-center-dev.github.io/Komega/latest/ja/index.html)/[PDF](https://issp-center-dev.github.io/Komega/latest/ja/komega.pdf))
   * 英語 ([HTML](https://issp-center-dev.github.io/Komega/latest/en/index.html)/[PDF](https://issp-center-dev.github.io/Komega/latest/en/komega.pdf))

マニュアルのビルドと公開の方法: [doc/README.md](doc/README.md)(英語).

# Directory Tree

 * `app/`: ミニアプリ関連のディレクトリ
   * `src/`: ミニアプリソースコードのディレクトリ
   * `sample/`: ミニアプリサンプル用ディレクトリ
     * `Shiftk.nb`: テスト用Mathematicaノートブック(開発者向け)
     * `denovo/`: ハミルトニアンや右辺ベクトルの入力ファイルを用いない場合の例
     * `from_file/`: ハミルトニアンや右辺ベクトルの入力ファイルを用いる場合の例
     * `chain_real/`, `chain_complex/`: `make check`で使われる小規模な(12サイト)`from_file`型の例. `python/README.md`を参照
     * `restart/`: 中断した計算, そのリスタート, 別の周波数での再計算の3段階の例
 * `example/c/`, `example/fortran/`: ライブラリを使うプログラムの例(マニュアルのチュートリアルを参照)
 * `example/cmake/`: インストール済みのKωを使ってこれらの例をビルドするCMakeプロジェクト
 * `skills/komega-integration/`: 既存のアプリケーションへのライブラリの組み込みを案内する, コーディングエージェントClaude Code用のスキル(同ディレクトリの`README_ja.md`を参照)
 * `python/`: ライブラリを試す, テストするためのPythonの補助スクリプトと, ミニアプリのPythonフロントエンド`shiftk.py`(`python/README.md`を参照)
 * `NEWS.md`: 各リリースの変更点(英語)
 * `CITATION.cff`: ソフトウェアの引用情報(Citation File Format)
 * `doc/`: マニュアル(`doc/README.md`を参照)
   * `en/`, `ja/`: 英語・日本語のマニュアル(ライブラリとミニアプリ)
   * `Makefile`, `conf_common.py`: マニュアルのビルド(トップディレクトリで`make docs`)
 * `configure`: ビルド環境指定ファイル
 * `src/`: ライブラリ本体のディレクトリ
 * `test/`: ライブラリのテスト用ディレクトリ

# Install

もっともシンプルには次のとおりである.

 * コンソールで `$ ./configure --prefix=install_dir; make; make install` とタイプする.
   ただし`install_dir`はインストール先のディレクトリの絶対パスとする
   (以後各自のディレクトリ名で読み替えること).
 * `install_dir`で指定したディレクトリに以下のものが作られる.
   * `install_dir/lib/`内: 共有および静的ライブラリ(ミニアプリのライブラリ`libshiftk`を含む),
    CMakeパッケージ(`cmake/Komega/`), pkg-configファイル(`pkgconfig/komega*.pc`)
   * `install_dir/include/`内: C/C++用ヘッダーファイル(`komega.h`, `komega_wrap.h`, `komega_expm_wrap.h`, および`libshiftk`の`shiftk.h`)とFortranのモジュールファイル
   * `install_dir/bin/ShiftK.out`: ミニアプリ
   * `install_dir/share/komega/python/`: ミニアプリのPythonフロントエンド`shiftk.py`と, それが使う`komega.py`
   * `install_dir/share/komega/sample/`: ミニアプリのサンプル入力(`denovo/`, `from_file/`, `chain_real/`, `chain_complex/`, `restart/`)
   * `install_dir/share/komega/example/`: ライブラリを使うプログラムの例(`c/`, `fortran/`, `cmake/`)
   * `install_dir/share/komega/skills/`: スキル`komega-integration`(通常のファイルのみ. ホームディレクトリやClaude Codeの設定には何も書き込まない. 使うにはアプリケーションの`.claude/skills/`ディレクトリにコピーする)

詳しくはマニュアルを参照のこと.

# ミニアプリのテスト

 * `app/sample/denovo/`もしくは`app/sample/from_file/`ディレクトリに移動する.
   インストール済みの環境では, `install_dir/share/komega/sample/`以下の同名のディレクトリを
   書き込み可能な場所にコピーして使う.
 * `install_dir/bin/ShiftK.out namelist.def`とやる
   (あらかじめ環境変数`LD_LIBRARY_PATH`に`install_dir/lib`を追加しておく).
 * `dynamicalG.dat`などが作られると成功.
 * `namelist.def`の書式はマニュアル参照
 * ミニアプリの計算部分はライブラリ`libshiftk`(Cヘッダー`shiftk.h`)になっている.
   サンプルのディレクトリで`python3 ../../../python/shiftk.py namelist.def`
   (インストール後は`python3 install_dir/share/komega/python/shiftk.py namelist.def`)
   とするとPythonから同じ計算ができ(逐次. Python 3とNumPyが必要), `--method kpm` / `--method ss`
   オプションでカーネル多項式法と櫻井・杉浦法による計算ができる.
   `example/c/shiftk_green.c`はCからライブラリを呼び出す例.
   マニュアルの「ライブラリとPythonフロントエンド」を参照.
   MPI並列には`ShiftK.out`を使うか, `MPI_Init`を呼んだプログラムからライブラリを呼び出す.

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

その他の手法は別のライブラリになっており, `-lkomega` の前に指定する. これらはLAPACKも必要とする.
``` bash
$ gfortran myprog.f90 -L install_dir/lib -lkomega_ss -lkomega -llapack -lblas -I install_dir/include     # 櫻井・杉浦法
$ gfortran myprog.f90 -L install_dir/lib -lkomega_expm -lkomega -llapack -lblas -I install_dir/include   # 時間発展
$ gfortran myprog.f90 -L install_dir/lib -lkomega_block -lkomega -llapack -lblas -I install_dir/include  # ブロックBiCG
```
(カーネル多項式法は `libkomega` に含まれる).

これらの指定はCMakeやpkg-configから得ることもできる. CMakeパッケージ
(`find_package(Komega 3.0 CONFIG REQUIRED)`, ターゲットは `Komega::komega`, `Komega::block`, `Komega::ss`, `Komega::expm`)
とpkg-configファイル(`pkg-config --cflags --libs komega`. 他に `komega-block`, `komega-ss`, `komega-expm`)がインストールされる.
マニュアルの「インストール方法」の章の「インストールしたライブラリを他のプロジェクトから使う」を参照.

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
     
