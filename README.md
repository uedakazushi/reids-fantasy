# Reid の既約性問題

2026-12-25 / v0.7.1　日本語研究草稿 v0.7・研究ノートと計算 v0.7.1

[研究方針](research/PLAN.md) · [研究ノート](research/NOTES.md) · [主原稿](papers/reids-fantasy.tex) · [文献](papers/references.bib) · [作業指示](AGENTS.md)

$M_N=\#_N(S^3\times S^3)$ 上の標準束が自明な複素構造を研究する。Reid の固定した N での既約性の問いと、有界族ごとに一つの既約解析族を求める構想を主稿 §1 で区別した。主稿にある証明は研究段階で、既約性一般や次の三問題すべてを解決したという主張はしない。

[研究ノート §6](research/NOTES.md) に、複数の収縮を一つの既約族で比較する研究案を記した。Schoen の 27 本に関する整数計算と、部分平滑化を用いた幾何的な実現の課題を分けている。

## 三つの中心問題

- **A　五次超曲面から共通の既約族へ**　[§3](papers/sections/chain.tex)・[§4](papers/sections/bridge.tex)・[定理 4.8](papers/sections/polar.tex)・[§5](papers/sections/degrees.tex)。滑らかな五次三次元超曲面上の交わらない二本の $(-1,-1)$ 曲線の次数を $a\le b$ とする。五次式の対への制限が全射なら $a+b\le24$ で、可能な 144 組すべてを実現した。二曲線の収縮の小平滑化の変形型は $\gcd(a,b)$ で分類される。$a\le6,\ b\le11$、$a=7,\ b\le10$、$a=8,\ b\le9$ の計 57 組では、全射を仮定せず任意のこのような配置を扱える。[次数 (8,9)](papers/sections/nine.tex) では両方向の線形関係を用いる。[命題 5.9](papers/sections/eleven.tex) は (7,11) でも制限の余核次元が五以下の配置を扱う。
- **B　$M_2$ の一次元モジュライ**　[周期の正規形](papers/sections/period.tex)・[幾何的な三例](papers/sections/examples.tex)。一関係をもつ退化を調べ、Schoen の同一の射影的小解消から幅 26, 32, 2198 の三つの境界を得た。楕円曲線と Abel–Jacobi 像は共通。[定理 6.12–6.14](papers/sections/rankglobal.tex) では三つの境界の十分近くで、双正則同型と偏極付き整 Hodge 同型は同値であり、同じ円板の $z$ と $\pm z$ に限る。さらに [系 6.17・命題 6.18](papers/sections/fourpoints.tex) では、すべての境界が §6 の $q=z^2$ 型なら、幅 2198 の端を含む有理曲線には少なくとも五つの欠損点が必要となる。[定理 6.19](papers/sections/five.tex) により三例を含む五点の場合、モノドロミー表現は忠実でなく、中央の Higgs 写像の零点は重複度込みで二つとなる。[命題 6.20・系 6.21](papers/sections/five.tex) では幅 2198 の端を頂点とする分割の五辺のうち、少なくとも一辺で消滅方向の直交が起こることを示した。共通辺だけで直交するなら、その二方向は Lagrange 平面を張る。[定理 6.22–系 6.24](papers/sections/normalization.tex) では、三例の芽を含む五点の場合、底が無標識の周期像の正規化となり、一つの芽を共有する五点での延長が同型を除いて一意になる。五点での実現も三例の変形同値も未解決。
- **C　$S^3\times S^3$ 上の標準束自明な ∂∂̄ 構造**　[§7](papers/sections/rigid.tex)・[解消上の障害](papers/sections/obstruction.tex)。特異な正規 canonical で双対化層自明な中心からの平滑化なら、任意の解消で非零の de Rham 完全な正則二形式が生じる。Frölicher スペクトル系列が $E_1$ 退化する解消や pluriclosed 計量をもつ解消は許されない。[定理 7.11–7.12](papers/sections/rigidmore.tex) は特異曲線の横断 ADE 格子から第三 Betti 数を評価し、特異集合の各連結成分に全正則ベクトル場の共通零点が必要なことを示す。[定理 7.14・命題 7.16](papers/sections/badpoints.tex) と [定理 7.17・系 7.18](papers/sections/plane.tex) では横断型が変わる点にも拡張した。例えば特異集合の一次元連結成分に沿って局所直積の破れる点が有限個で、各点で $xy=f(z,w)$、その被約平面曲線が正規交叉でない点では全空間が滑らかなら、$b_3\ge4$ となる。[定理 7.19–7.23](papers/sections/genuszero.tex) では全空間が特異な場合を調べた。特に $xy=z^2(z-w^k)^s$、$s=1,2$、$k\ge2$ の一点だけで $b_3\ge4$ を得る。[定理 7.25・系 7.26](papers/sections/powers.tex) では $xy=g^n$ で根が各段階で一様に等分されるときの局所種数を求めた。被約な $g=0$ が特異なら通常二重点も含めて同じ障害を得る。等分されない場合の十分条件と限界は命題 7.27・例 7.28 とその直後を参照。[定理 7.29](papers/sections/triple.tex) は $xy=z^3(z-w^k)$ の $k=2$ を無条件で排除し、$k=3$ で残る分裂指数の比を三つに絞る。存在問題は残る。

**既約性への帰結**　A の定理 5.8 は、最大公約数を固定して上の条件を満たす全収縮先を同時に含む固有平坦族を構成する。互いに素な 90 組には当初の二直線と直線・二次曲線が含まれ、幅は全部で 78 種類ある。滑らかなファイバーはすべて $M_{103}$ で、標準束の自明性、∂∂̄ 補題、三次の偏極を保つ。底は 102 次元の Hausdorff な既約複素多様体であり、節点のあるファイバーも含め全点で半普遍である。異なる底点が同型なファイバーをもつ可能性は残る。

## 再現

標準の TeX Live または MacTeX に LuaTeX-ja、原ノ味フォント、BibTeX、latexmk が必要。検算は Python 3 と NumPy 2.3.5、SymPy 1.14.0 で確認した。リポジトリ直下で実行する。

```sh
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/reids-fantasy.tex"
python3 scripts/check.py
python3 scripts/chains.py
python3 scripts/incidence.py
python3 scripts/septic.py
python3 scripts/eight.py
python3 scripts/nine.py
python3 scripts/eleven.py
python3 scripts/schoen.py
python3 scripts/periods.py
python3 scripts/five.py
```

VS Code ではリポジトリをフォルダとして開き、LaTeX Workshop で主稿を組版する。PDF と SyncTeX は `build/` に生成される。生成物は追跡しない。

| コード | 検算の範囲 |
| --- | --- |
| [check.py](scripts/check.py) | 印付き判別式、接錐と Hessian、四次式の判別式、二例の幅、周期微分式、二を法とする二次形式の置換、四つの局所モノドロミーの法 8 での積、四点・五点での面積不等式と法 4 の指標、共通辺だけで直交するときの行列と交点数、§7 の四次式の恒等式と判別式の十四例、三重の枝の指数比 |
| [chains.py](scripts/chains.py) | 96 個の鎖の有限体上の階数条件と 144 組への到達。標数零への持ち上げと滑らかさは §5 の証明による |
| [incidence.py](scripts/incidence.py) | 系 5.2 の二次式の束、三次式による四次式の生成、次数 (7,9) の射影直線上の階数の下界 |
| [septic.py](scripts/septic.py) | (7,10) での七次式の生成と二元形式の一次・二次の関係を避ける射影部分空間。二を法とする係数行列の階数を計算 |
| [eight.py](scripts/eight.py) | (8,8) での線形関係と二次式の制限の余核。行列束の開条件と階数軌跡の余次元の検証 |
| [nine.py](scripts/nine.py) | (8,9) の双方向の階数評価。射影平面での全射性、階数二の点での一次変分、逆方向の核の指定 |
| [eleven.py](scripts/eleven.py) | (7,11) の平面切片の評価と一次変分、階数二の点の接錐と法方向、直線の一次近傍、外積写像と行列束 |
| [schoen.py](scripts/schoen.py) | 主稿 §6 の三配置での整数小行列式、関係、幅。研究ノート §6 の 27 本に対する直線の重複度と 11 通りの除去での全最大小行列式 |
| [periods.py](scripts/periods.py) | 命題 6.13 の整数基底の交叉数と留数周期比の有理区間評価。実部の等式には複素共役も用いる |
| [five.py](scripts/five.py) | 定理 6.19–系 6.21 の辺長、トレースの不等式、法 11 の貼り合わせ、二つの積の直交補上の条件と交点数の整性。分割と交点数の論証は本文にある |

解析的収縮、周期の一様評価、既約族の貼り合わせ、平滑化の障害は本文で論証した。計算の再現と論証の点検を行った研究草稿で、形式証明、第三者査読、新規性の確定は未実施である。
