# komega-integration: Claude Code スキル

既存の C / C++ / Fortran アプリケーションに Komega ライブラリを組み込む作業を
Claude に案内する [Claude Code スキル](https://code.claude.com/docs/en/skills) です。
アプリケーションの調査、インストール済み Komega が提供する機能の確認、ソルバーの選択、
アプリケーション自身の行列ベクトル積を使った逆通信ループの作成、
独立な解との比較による検証までを手順として持ちます。

(English: [README.md](README.md))

## このディレクトリの内容

| パス | 内容 |
|---|---|
| `SKILL.md` | Claude が従う手順 (スキルの入口) |
| `references/` | ソルバーの選択、C / Fortran インターフェース、MPI、検証、レシピ、トラブルシューティング。必要な段階で Claude が読みます |
| `templates/c/`, `templates/fortran/` | そのまま動くプログラム (4 サイト鎖、厳密な Green 関数と比較)。`HOST:` と書かれた部分をアプリケーションの積に置き換えます |
| `templates/build/` | インストール済み Komega を使う側の `Makefile` と `CMakeLists.txt` |
| `scripts/komega_probe.sh` | インストールされているもの (ヘッダー、モジュール、ライブラリ、MPI、リリースの世代) を表示 |
| `tests/` | テンプレートのテスト (Komega の `make check` で実行) と手動評価用の素材 |

## ここは配布用ディレクトリであり、インストール先ではありません

Claude Code はこの場所からスキルを読み込みません。読み込まれるのは

- `<あなたのプロジェクト>/.claude/skills/<名前>/SKILL.md` (プロジェクトスキル。そのプロジェクトで作業する全員が使う)
- `~/.claude/skills/<名前>/SKILL.md` (個人スキル。自分のすべてのプロジェクトで有効)

などです (プラグイン、`--add-dir` もあります。
[公式文書](https://code.claude.com/docs/en/skills#where-skills-live) 参照)。
したがって Komega のソースツリーの中では、このスキルは有効になりません。

## アプリケーションへのインストール

Komega を使う側のアプリケーションに、ディレクトリごとコピー (またはシンボリックリンク) します。
Komega のソースツリーから:

```sh
mkdir -p /path/to/your/app/.claude/skills
cp -r skills/komega-integration /path/to/your/app/.claude/skills/
```

Komega を `make install` した後なら、インストールされたコピーから:

```sh
mkdir -p /path/to/your/app/.claude/skills
cp -r PREFIX/share/komega/skills/komega-integration /path/to/your/app/.claude/skills/
```

Komega の `make install` がホームディレクトリや Claude の設定に何かを書き込むことはありません。
スキルをどこで有効にするかは利用者が決めます。削除するにはコピーしたディレクトリを消します。

その後、アプリケーションのディレクトリで Claude Code を起動します。
`/skills` に `komega-integration` が表示され、該当する依頼をすると自動的に使われます。例:

> Komega を使って動的スピン構造因子の計算を追加してください。
> Komega は /opt/komega にインストールされています。

`/komega-integration` で明示的に呼び出すこともできます。

## このスキルがすること、しないこと

- インストール済みの `komega.h` / `komega_wrap.h` を読み、そこに宣言されたルーチンだけを呼びます。
  3.0.0 より前のリリースでは低レベルルーチンを使い、何が使えないかを伝えます。
- アプリケーションのデータ配置と行列ベクトル積はそのまま使い、差分を小さくします
  (新しいソース 1 個とビルド設定の数行)。
- 小さな問題で直接解法の結果と比較し、数値と、検証していない項目を報告します。
- ホームディレクトリや Claude の設定を変更しません。システム全体へのインストール、commit、push もしません。
- 随伴行列との積が無い非エルミート行列に BiCG ソルバーを使うことはせず、代わりの選択肢を示します。

## テンプレートのテスト

```sh
KOMEGA=/path/to/prefix BLAS_LIBS=-lopenblas sh tests/run_template_tests.sh
```

そのインストールに対してすべてのテンプレートをコンパイルして実行します
(MPI ビルドでは `KI_MPI=1 FC=mpif90 MPICC=mpicc` を追加)。
Komega の `make check` は同じスクリプトをビルドツリーのライブラリに対して実行します。
このテストが確認するのはテンプレートと調査スクリプトであり、
Claude がスキルをうまく適用できるかどうかは確認できません。
それをどう評価したか、どう再現するかは [tests/README.md](tests/README.md) にあります。

## 互換性

Komega 3.0.0 と、<https://code.claude.com/docs/en/skills> に書かれた Claude Code スキルの仕様に
合わせて書かれています (frontmatter は `name` と `description` のみで、
Agent Skills 形式 <https://agentskills.io> でも有効です)。
テンプレートと `scripts/komega_probe.sh` はパブリックドメイン (CC0) で、どのアプリケーションにもコピーできます。
`tests/fixtures/komega-2.0.0-include/komega.h` は Komega 2.0.0 の LGPL のヘッダーです。
