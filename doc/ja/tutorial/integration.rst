.. _tutorialintegration:

自分のプログラムへの組み込み
----------------------------

このチュートリアルの他のページでは, 完結したサンプルプログラムを説明している.
このページではその次の段階, すなわち行列ベクトル積をすでに持っている既存のアプリケーションに
本ライブラリを接続する作業を扱う.
その作業のチェックリストを示し, AIコーディングアシスタントに同じチェックリストに従わせるための
`Claude Code <https://code.claude.com/docs/en/skills>`_ 用スキル ``komega-integration`` を説明する.

チェックリスト
~~~~~~~~~~~~~~

#. **アプリケーションを調べる**: 言語とビルドシステム, MPI / OpenMP,
   行列ベクトル積の正確な定義(出力に加算するのか. :math:`{\hat H}` を掛けるのか
   :math:`{\hat H}-E_0` を掛けるのか), ベクトルの型と分散のしかた.
#. バージョン番号ではなく **インストールされたライブラリそのものを見る**:
   どのヘッダー(``komega.h``, ``komega_wrap.h``)とモジュールファイルがあるか,
   ヘッダーがどのルーチンを宣言しているか, ライブラリがMPI付きでビルドされているか.
   スキルに含まれるスクリプト ``scripts/komega_probe.sh`` がこれを表示する.
#. 行列とシフトから **手法を選ぶ** (:ref:`usage`):
   実数シフトにはシフトCG法, 複素対称(実対称を含む)行列にはシフトCOCG法,
   それ以外にはシフトBiCG法. BiCG法では :math:`{\hat H}^\dagger` との積も必要であり,
   同じルーチンを両方に使えるのは :math:`{\hat H}` がエルミートの場合に限られる.
#. アプリケーションのベクトルを別の配置にコピーせずに, その積のまわりに **ループを書く**.
   テンプレート(:ref:`tutorialgreen`, :ref:`tutorialfortran`, またはスキルのテンプレート)から始める.
#. 小さな問題で, 本ライブラリを使わない解(密行列の直接解法, 解析解)とすべてのシフトで比較して
   **検証する**. MPIでは複数のプロセス数でも比較する.
   収束したというステータスだけでは検証にならない.

スキル
~~~~~~

ソースツリーのディレクトリ ``skills/komega-integration``
(``install_dir/share/komega/skills/komega-integration`` にインストールされる)には以下が含まれる.

``SKILL.md``
   上の手順を Claude Code が読む形式で書いたもの.

``references/``
   ソルバーの選択, CおよびFortranのインターフェース, MPI, 検証,
   レシピ(相関関数, 収束判定値の選び方, 納品するプログラムに含めるもの),
   トラブルシューティング(ステータスコード, ブレークダウン, NaN, バージョンの不一致)についての資料.

``templates/``
   CおよびFortranの完結したプログラム(逐次版とMPI版. アプリケーションに合わせて置き換える部分に
   ``HOST:`` と書いてある), 随伴行列との積の検査と密行列による参照解を持つCのヘッダーとFortranのモジュール,
   ビルド用ファイル(``Makefile``, ``CMakeLists.txt``).

``scripts/komega_probe.sh``
   手順2のスクリプト.

``tests/``
   テンプレートのテスト. ``make check`` で実行される.

テンプレートとスクリプトは Claude Code を使わない場合にも役に立つ.

.. code-block:: bash

   $ sh install_dir/share/komega/skills/komega-integration/scripts/komega_probe.sh install_dir
   $ cp install_dir/share/komega/skills/komega-integration/templates/c/komega_green.c \
        install_dir/share/komega/skills/komega-integration/templates/c/komega_host_checks.h \
        install_dir/share/komega/skills/komega-integration/templates/build/Makefile .
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas run

スキルのインストール
~~~~~~~~~~~~~~~~~~~~

Claude Code がスキルを読み込むのは, プロジェクトのディレクトリ ``.claude/skills/``
(あるいは利用者のすべてのプロジェクトで有効な ``~/.claude/skills/``)からであり,
本ライブラリのソースツリーやインストール先からは読み込まない.
``make install`` がホームディレクトリや Claude Code の設定に書き込むことはない.
スキルを使うには, 本ライブラリを使う側のアプリケーションにコピーする.

.. code-block:: bash

   $ mkdir -p /path/to/your/app/.claude/skills
   $ cp -r install_dir/share/komega/skills/komega-integration /path/to/your/app/.claude/skills/

その後, アプリケーションのディレクトリで Claude Code を起動し, 必要なことを依頼する.
例: 「Komegaを使って動的構造因子の計算を追加してください. Komegaは ``install_dir`` にインストールされています」.
``/komega-integration`` で明示的に呼び出すこともできる.
削除するには, コピーしたディレクトリを消す.

期待できること
~~~~~~~~~~~~~~

*  スキルはアシスタントに, インストールされたヘッダーを読み, そこに宣言されたルーチンだけを呼ぶよう指示する.
   3.0.0より前のリリースでは, 4つのシフトソルバーの低レベルルーチンを使うことになり,
   ``komega_wrap.h`` は使えない.
*  行列がエルミートでなく, アプリケーションが :math:`{\hat H}^\dagger` との積を持たない場合,
   アシスタントは同じ積を2回渡すのではなく, 作業を止めて代わりの選択肢を示すよう指示されている.
*  アシスタントの結果は, プログラムへの他の変更と同じように確認しなければならない.
   スキルは独立な解との比較と, 検証していない項目の一覧を求めるので, まずその報告を読むとよい.
*  ``make check`` は, テンプレートがコンパイル・実行でき, 独立な解を再現することを検査する.
   アシスタントがそれをどう適用するかは検査できない.
   これを手作業でどう評価したか, どう再現するかは
   ``skills/komega-integration/tests/README.md`` に書かれている.
