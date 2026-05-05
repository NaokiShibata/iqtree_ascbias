# iqtree ascbias

IQ-TREE の `+ASC` モデルで使用するために、PHYLIP アラインメントから不変サイトを除去する Python スクリプトです。

English documentation: [README.en.md](README.en.md)

## Motivation

IQ-TREE で `-m GTR+ASC` などの `+ASC` モデルを使う場合、入力アラインメントから不変サイトがあらかじめ除去されている必要があります。

RAxML 用には [`raxml_ascbias`](https://github.com/btmartin721/raxml_ascbias) の Python スクリプトがよく使われますが、IQ-TREE の不変サイトの扱いとは一致せず、不変サイトが残る場合があります。このリポジトリの `iqtree_ascbias.py` は、IQ-TREE に渡す前処理として不変サイトを除去することを目的にしています。

## 不変サイトの判定

このスクリプトでは、各サイトについて全 taxon を説明できる共通の塩基状態が 1 つ以上ある場合、そのサイトを不変サイトとして除去します。

IUPAC 曖昧塩基は可能な塩基集合として扱います。

| 文字                                             | 扱い                             |
| ------------------------------------------------ | -------------------------------- |
| `A`, `C`, `G`, `T`                               | 通常の塩基                       |
| `U`                                              | `T` として扱う                   |
| `R`, `Y`, `S`, `W`, `K`, `M`, `B`, `D`, `H`, `V` | IUPAC 曖昧塩基として扱う         |
| `N`, `X`, `.`, `~`, `!`, `O`, `?`, `-`           | 欠損として扱い、判定から除外する |

例:

| site    | 判定                                                           |
| ------- | -------------------------------------------------------------- |
| `A A A` | 不変                                                           |
| `A R A` | 不変。`R` は `A/G` なので共通状態 `A` で全サンプルを説明できる |
| `A R G` | 可変。全サンプルに共通する塩基がない                           |
| `A C G` | 可変                                                           |
| `N ? -` | 不変扱い。観察された塩基がないため除去される                   |

## 依存関係

- Python 3.10 以上
- 外部 Python パッケージは不要

## 対応入力

- sequential PHYLIP 形式 ([vcf2phylip.py](https://github.com/edgardomortiz/vcf2phylip) の出力を想定)
- 先頭行は `<taxa数> <サイト数>`
- 各 taxon は `taxon_name sequence` 形式
- sequence は複数行に折り返されていても、指定サイト数に達するまで読み込まれます

現在の実装は interleaved PHYLIP を対象にしていません。

## 使用方法

```bash
python3 iqtree_ascbias.py -i input.phy -o output.ascbias.phy
```

詳細ログを出す場合:

```bash
python3 iqtree_ascbias.py -i input.phy -o output.ascbias.phy -v
```

ログファイルにも保存する場合:

```bash
python3 iqtree_ascbias.py \
  -i input.phy \
  -o output.ascbias.phy \
  -v \
  --log-file output.ascbias.log
```

## オプション

| オプション        | 説明                                          |
| ----------------- | --------------------------------------------- |
| `-i`, `--input`   | 入力 PHYLIP ファイル。必須                    |
| `-o`, `--output`  | 出力 PHYLIP ファイル。必須                    |
| `-v`, `--verbose` | ログを詳しくする。`-vv` で debug レベル       |
| `-q`, `--quiet`   | エラーのみ表示                                |
| `--log-file`      | stderr に加えて指定ファイルにもログを書き出す |

## 出力ファイル

出力は、不変サイトを除去した PHYLIP ファイルです。ヘッダーのサイト数は、保持された可変サイト数に更新されます。

実行が成功すると、保持した可変サイト数と除去した不変サイト数がログに出力されます。

例:

```text
WARNING: Wrote output.ascbias.phy: 25 taxa, 12345 variable sites retained, 678 invariant sites removed
```

すべてのサイトが不変サイトとして除去され、可変サイトが残らない場合はエラー終了します。

## IQ-TREE での使用例

```bash
python3 iqtree_ascbias.py -i input.phy -o input.ascbias.phy

iqtree2 -s input.ascbias.phy -m GTR+ASC
```

モデル選択を行う場合も、`+ASC` を含むモデルで解析する入力には、不変サイト除去後のファイルを指定してください。

```bash
iqtree2 -s input.ascbias.phy -m MFP+ASC
```

## 注意点

- このスクリプトは DNA/RNA 塩基配列用です。
- `N`, `X`, `.`, `~`, `!`, `O`, `?`, `-` のみからなるサイトは除去されます。
- sequential PHYLIP では `.` を欠損として扱います。
- 未対応の文字が含まれる場合はエラーになります。
- taxon 名に空白を含む PHYLIP は対象外です。
- raxml_ascbiasのリポジトリのデモデータでraxml_ascbias.pyと比較して同様の出力が得られることは確認済
