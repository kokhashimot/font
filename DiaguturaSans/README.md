# Diagutura Sans Light

内側の線が約17°右下がりになる、線幅一定の欧文サンセリフ。大文字・小文字・数字・記号・アクセント付き文字を収録。

| ファイル | 用途 |
| --- | --- |
| `DiaguturaSans-Light.otf` | Illustrator などの制作用(基本はこちら) |
| `DiaguturaSans-Light.ttf` | OTF が使えないアプリ用。OTF と両方は入れない |
| `web/` | Web サイト用の WOFF2 / WOFF |
| `preview.html` | 確認ツール。ダブルクリックでブラウザに開く |
| `source/` | 字形の生成スクリプト、自動検査、元の 1.000 |

斜線なしの 0 は、OpenType のスタイルセット1(ss01)で使える。

## 作り直す

`source/` で実行する。全形式と確認ツールを書き出し、最後に自動検査を行う。

```
python -m pip install -r requirements.txt
python make.py
```
