# Reid の既約性問題

2026-12-24 / v0.1　日本語研究草稿

[研究方針](research/PLAN.md) · [研究ノート](research/NOTES.md) · [主原稿](papers/reids-fantasy.tex) · [文献](papers/references.bib) · [作業指示](AGENTS.md)

$M_N=\#_N(S^3\times S^3)$ 上の標準束が自明な複素構造を研究する。Reid の固定した N での既約性の問いと、有界族ごとに一つの既約解析族を求める構想を主稿 §1 で区別した。主稿にある証明は研究段階で、既約性一般や次の三問題すべてを解決したという主張はしない。

## 三つの中心問題

- **A　五次超曲面からの二種類の転移**　[§3](papers/sections/chain.tex)・[§4](papers/sections/bridge.tex)。二直線と直線・二次曲線の小平滑化はともに $M_{103}$。境界の積分モノドロミーの幅は 2 と 5。定理 4.1 で標準束が自明な滑らかな変形同値の証明を与えた。系 4.6 では特定の同じ五次超曲面に対する二つの収縮先を一つの既約な底に載せる。経路全体での ∂∂̄ 補題は未確定。
- **B　$M_2$ の一次元モジュライ**　[§5](papers/sections/period.tex)。一関係をもつ射影的小解消からの横断的退化で、階数四の周期の正規形、基底不変量、Abel–Jacobi 像との対応を示した。系 5.8, 5.9 はコンパクト化と境界の型を仮定する。実現される周期曲線と成分の分類は未解決。
- **C　$S^3\times S^3$ 上の標準束自明な ∂∂̄ 構造**　[§6](papers/sections/rigid.tex)。正規 canonical で双対化層自明な中心を考える。定理 6.1 は局所交叉形式を用い、定理 6.8 は剛性を用いて Moishezon 中心からの平滑化を排除する。直接構成を含む存在問題は残る。

## 再現

標準の TeX Live または MacTeX に LuaTeX-ja、原ノ味フォント、BibTeX、latexmk が必要。検算は Python 3 と SymPy（1.14.0 で確認）を使う。リポジトリ直下で実行する。

```sh
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/reids-fantasy.tex"
python3 scripts/check.py
```

VS Code ではこのリポジトリをフォルダとして開き、LaTeX Workshop で主稿を組版する。PDF と SyncTeX は `build/` に生成される。生成物は追跡しない。

[検算コード](scripts/check.py) は印付き判別式、接錐と Hessian、四次式の判別式、二例の幅、周期微分式、二を法とする二次形式の置換を厳密計算する。解析的収縮、局所変形と大域変形の比較、平滑化の障害の論証は本文で扱う。証明の点検と記号計算を行っており、形式証明、第三者査読、新規性の確定は未実施。
