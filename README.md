# Reid の既約性問題

2026-12-25 / v0.10　日本語研究草稿・研究ノート・計算

[研究方針](research/PLAN.md) · [研究ノート](research/NOTES.md) · [主原稿](papers/reids-fantasy.tex) · [文献](papers/references.bib) · [作業指示](AGENTS.md)

$M_N=\#_N(S^3\times S^3)$ 上の標準束が自明な複素構造を研究する。Reid の固定した N での既約性の問いと、有界族ごとに一つの既約解析族を求める構想を主稿 §1 で区別した。主稿にある証明は研究段階で、既約性一般や次の三問題すべてを解決したという主張はしない。

**中心結果**　[定理 5.17](papers/sections/mirror-family.tex) と[定理 5.20・系 5.21](papers/sections/toric.tex) で、五次単体に含まれる反射的多面体のうち、鏡を取る操作で閉じた59区間を扱う。各トーリック超曲面の方程式空間のある Zariski 開稠密集合の全入力について、滑らかな射影的解消と双有理型同値なモデルを、下の十八型とともに一つの既約解析族に入れる。底は滑らかな102次元で、族は全点で半普遍。滑らかなファイバーは $M_{103}$ で標準束が自明、Frölicher スペクトル系列は $E_1$ で退化し、滑らかな部分の真の閉実解析部分集合の外で ∂∂̄ 補題が成り立つ。全域での ∂∂̄ 補題と偏極は未確認。

- **大域族**　格子同型を除いて少なくとも33,058,031個の多面体。入力の順序付き Hodge 数の組は少なくとも2,835通りで、異なる組の入力は双有理でない。2,816通りには一般点で局所変形を尽くす代表があり、2,795通りでは鏡の側も同時に尽くせる。多面体数を変形型の個数とはみなさない。
- **一つの半普遍芽**　[指数行列と二直線の証明書](scripts/toric-seeds.txt) の第9行だけで、同じ収縮先の任意の小さい半普遍近傍に2,562通りが現れる。この主張での入力は各係数空間の非空な解析的開集合に属する。対応は双有理モデルを介し、滑らかな解消自体を同じ族の滑らかなファイバーとするものではない。

**節点に限った場合**　[定理 5.14](papers/sections/nodal-quintics.tex) は、滑らかな五次、[行列式五次の小解消十四型](papers/sections/determinants.tex)、[複数の平面を含む五次の小解消三型](papers/sections/planes.tex) の計十八の射影変形型から、各方程式空間の Zariski 開稠密集合の全入力を、双有理型同値を介して一つの既約解析族に入れる。底は滑らかな 102 次元で、節点のあるファイバーも含めて全点で半普遍。滑らかなファイバーは $M_{103}$ で標準束が自明であり、∂∂̄ 補題と三次の偏極を満たす。十八型で Betti 数の組は十二通り。特殊メンバー全体への適用は未解決。

[定理 5.10・命題 5.11](papers/sections/arrangement.tex) で消滅周期の指定成分を零にし、対応する節点を同時小解消して部分収縮の半普遍変形を得る。任意の部分集合での比較と偏極の一様評価を証明した。この部分と各型の二直線の存在、[定理 5.8 の貼り合わせ](papers/sections/degrees.tex) で十八型の比較ができる。

**五次とその鏡**　鏡を特異五次で表すこと、単項式写像、滑らかな五次の二直線の収縮後の変形には先行研究がある。標準の商の正則部分では有理曲線の次数が 5 の倍数になり、鏡に双有理な五次に特異点が節点しかない場合は stringy Euler 数の上界に反する。[命題 5.15](papers/sections/mirror-model.tex) は、正則部分が単連結で、一般のパラメータで交わらない二本の剛な直線をそこにもつ鏡の五次モデルを与える。[命題 5.16・定理 5.17](papers/sections/mirror-family.tex) では、二直線の収縮先の 102 次元の半普遍底に、五次に対応する 101 次元の超曲面とその中の鏡の曲線を得る。[命題 5.18・補題 5.19](papers/sections/regular-open.tex) によって正則部分の単連結性と canonical 性を近くの全ファイバーに移せる。滑らかな五次と解消済みの鏡自身は第二 Betti 数が異なり、一つの既約な固有平坦族の滑らかなファイバーにはなれない。

## 三つの中心問題

- **A　五次超曲面から共通の既約族へ**　[§3](papers/sections/chain.tex)・[§4](papers/sections/bridge.tex)・[定理 4.8](papers/sections/polar.tex)・[§5](papers/sections/degrees.tex)。滑らかな五次三次元超曲面上の交わらない二本の $(-1,-1)$ 曲線の次数を $a\le b$ とする。五次式の対への制限が全射なら $a+b\le24$ で、可能な 144 組すべてを実現した。二曲線の収縮の小平滑化の変形型は $\gcd(a,b)$ で分類される。$a\le6,\ b\le11$、$a=7,\ b\le10$、$a=8,\ b\le9$ の計 57 組では、全射を仮定せず任意のこのような配置を扱える。[次数 (8,9)](papers/sections/nine.tex) では両方向の線形関係を用いる。[命題 5.9](papers/sections/eleven.tex) は (7,11) でも制限の余核次元が五以下の配置を扱う。
- **B　$M_2$ の一次元モジュライ**　[周期の正規形](papers/sections/period.tex)・[幾何的な三例](papers/sections/examples.tex)。一関係をもつ退化を調べ、Schoen の同一の射影的小解消から幅 26, 32, 2198 の三つの境界を得た。楕円曲線と Abel–Jacobi 像は共通。[定理 6.12–6.14](papers/sections/rankglobal.tex) では三つの境界の十分近くで、双正則同型と偏極付き整 Hodge 同型は同値であり、同じ円板の $z$ と $\pm z$ に限る。さらに [系 6.17・命題 6.18](papers/sections/fourpoints.tex) では、すべての境界が §6 の $q=z^2$ 型なら、幅 2198 の端を含む有理曲線には少なくとも五つの欠損点が必要となる。[定理 6.19](papers/sections/five.tex) により三例を含む五点の場合、モノドロミー表現は忠実でなく、中央の Higgs 写像の零点は重複度込みで二つとなる。[命題 6.20・系 6.21](papers/sections/five.tex) では幅 2198 の端を頂点とする分割の五辺のうち、少なくとも一辺で消滅方向の直交が起こることを示した。共通辺だけで直交するなら、その二方向は Lagrange 平面を張る。[定理 6.22–系 6.24](papers/sections/normalization.tex) では、三例の芽を含む五点の場合、底が無標識の周期像の正規化となり、一つの芽を共有する五点での延長が同型を除いて一意になる。[補題 6.25–定理 6.27](papers/sections/nested.tex) では、一般ファイバーが $M_3$ の族の判別式 14 直線のうち 11 本で一節点を小解消し、異なる幅の $M_2$ の退化を得た。追加十例では局所的な無標識周期が単射で、元の三例と合わせ十三例を双有理型同値まで分離する。$35\le N\le103$ では十三例を $N-2$ 本ずつの収縮を介して一つの既約族に収容できる。五点での実現も元の三例の滑らかな変形同値も未解決。
- **C　$S^3\times S^3$ 上の標準束自明な ∂∂̄ 構造**　[§7](papers/sections/rigid.tex)・[解消上の障害](papers/sections/obstruction.tex)。特異な正規 canonical で双対化層自明な中心からの平滑化なら、任意の解消で非零の de Rham 完全な正則二形式が生じる。Frölicher スペクトル系列が $E_1$ 退化する解消や pluriclosed 計量をもつ解消は許されない。[定理 7.11–7.12](papers/sections/rigidmore.tex) は特異曲線の横断 ADE 格子から第三 Betti 数を評価し、特異集合の各連結成分に全正則ベクトル場の共通零点が必要なことを示す。[定理 7.14・命題 7.16](papers/sections/badpoints.tex) と [定理 7.17・系 7.18](papers/sections/plane.tex) では横断型が変わる点にも拡張した。例えば特異集合の一次元連結成分に沿って局所直積の破れる点が有限個で、各点で $xy=f(z,w)$、その被約平面曲線が正規交叉でない点では全空間が滑らかなら、$b_3\ge4$ となる。[定理 7.19–7.23](papers/sections/genuszero.tex) では全空間が特異な場合を調べた。特に $xy=z^2(z-w^k)^s$、$s=1,2$、$k\ge2$ の一点だけで $b_3\ge4$ を得る。[定理 7.25・系 7.26](papers/sections/powers.tex) では $xy=g^n$ で根が各段階で一様に等分されるときの局所種数を求めた。被約な $g=0$ が特異なら通常二重点も含めて同じ障害を得る。等分されない場合の十分条件と限界は命題 7.27・例 7.28 とその直後を参照。[定理 7.29](papers/sections/triple.tex) は $xy=z^3(z-w^k)$ の $k=2$ を無条件で排除し、$k=3$ で残る分裂指数の比を三つに絞る。[定理 7.30–7.32](papers/sections/horizontal.tex) では水平持ち上げの極と絶対三形式の二乗可積分性を比較し、横断周期初項の有理型延長と第三 Betti 数二での完全性を示した。水平持ち上げが単純極なら全特異曲線の正規化は有理となる。存在問題は残る。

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
python3 scripts/quintics.py
python3 scripts/mirror.py
python3 scripts/schoen.py
python3 scripts/periods.py
python3 scripts/five.py
mkdir -p build
python3 scripts/toric.py > build/inverses.txt
g++ -std=c++17 -O3 -march=native -fopenmp scripts/intervals.cpp -o build/intervals
OMP_NUM_THREADS=7 build/intervals < build/inverses.txt
```

列挙には符号なし128ビット整数を使える GCC / Clang が必要。GCC 14.2.0 で検算した。OpenMP がなければ `-fopenmp` を省ける。上の既定値ではメモリ数 GB を使う。第9行のみの全数検算は `build/intervals 9 9 0 < build/inverses.txt`。三引数は開始行・最終行・各行の上限で、0 は無制限。既定の上限は1–21行が各 $2^{24}$、22–59行が各 $2^{20}$。出力の `full` は全数、`prefix` は打ち切りを表す。各行と合計の末尾三列は順に、全体・多項式変形で尽くす側・両側で尽くす場合の異なる Hodge 数の組の個数。合計は `combined 179633819 2835 2816 2795`、格子同型類の下界は `inequivalent >= 33058031`。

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
| [quintics.py](scripts/quintics.py) | 分解束の全候補と交点形式の判別式、平面を含む三型の節点数・Hodge 数を命題 5.12–5.13 の表と照合し、十八型で N=103 となることを確認 |
| [mirror.py](scripts/mirror.py) | 命題 5.15 の指数行列式と座標境界、法 7 で二直線の非交差性・五次式の消滅・制限のヤコビ行列式。標数零への移行はエタール性による |
| [toric.py](scripts/toric.py)・[入力](scripts/toric-seeds.txt) | 59個の指数行列と境界の生成格子を整数上で、二直線の条件を有限体上で確認し、逆行列を出力 |
| [intervals.cpp](scripts/intervals.cpp) | 格子点の極を二度取って列挙、Hodge 数と補正項、格子不変量を集計。証明と数え方は系 5.21 |
| [schoen.py](scripts/schoen.py) | 主稿 §6 の三配置での整数小行列式、関係、幅。定理 6.26–6.27 の 27 本に対する直線の重複度と 11 通りの除去での全最大小行列式、第二の関係の三鎖係数、三配置の和集合 |
| [periods.py](scripts/periods.py) | 命題 6.13 の整数基底の交叉数と留数周期比の有理区間評価。実部の等式には複素共役も用いる。定理 6.26 の第二の関係の Abel–Jacobi 像の虚部の比と二倍の非消滅 |
| [five.py](scripts/five.py) | 定理 6.19–系 6.21 の辺長、トレースの不等式、法 11 の貼り合わせ、二つの積の直交補上の条件と交点数の整性。分割と交点数の論証は本文にある |

解析的収縮、周期の一様評価、既約族の貼り合わせ、平滑化の障害は本文で論証した。計算の再現と論証の点検を行った研究草稿で、形式証明、第三者査読、新規性の確定は未実施である。
