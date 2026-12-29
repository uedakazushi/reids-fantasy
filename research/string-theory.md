# 弦理論と Reid の構想

2026-12-29 / v0.73　[研究方針](PLAN.md)・[原文の射程](NOTES.md)・[主稿 §1](../papers/reids-fantasy.tex)・[課題5](tasks/conifold.md)

**弦理論が具体的に説明するのは、異なる位相型の大体積極限をもつ真空の枝が、なぜ同じ特異極限で出会えるかである。** Reid が求めた一つの既約解析族を得るには、さらに二つの問題が残る。収縮で全ての二次ホモロジーを消す場合に、何が大体積近似に代わるのか。局所的に構成した変形を、同じ一般ファイバーの微分同相型を保ってどう解析接続するのか。この二問はそれぞれ別の文献に手掛かりがある。

まず [Reid p.333](https://gdz.sub.uni-goettingen.de/de/id/PPN235181684_0278?tify=%7B%22pages%22%3A%5B347%5D%7D)、[Kontsevich pp.1–3](https://www.ihes.fr/~/maxim/TEXTS/ModuliCFT-AT1995.pdf)、[Greene–Morrison–Strominger §§4–5](https://arxiv.org/pdf/hep-th/9504145)、[Becker ほか §6.1](https://arxiv.org/pdf/hep-th/0310058#page=67)、[Chuang–Kachru–Tomasiello §3.3](https://arxiv.org/pdf/hep-th/0510042#page=15)、[Collins–Gukov–Picard–Yau §6](https://arxiv.org/pdf/2111.10355#page=30)、[Picard §3.3](https://arxiv.org/pdf/2501.19313#page=21) の順に読むとよい。課題5への帰結は末尾にまとめた。

## 1　Reid の原問と弦理論の問い

M. Reid, [The moduli space of 3-folds with K=0 may nevertheless be irreducible](https://doi.org/10.1007/BF01458074), Math. Ann. **278** (1987), 329–334。1986年受理。出発点は K3 曲面の非代数的変形、Hirzebruch の例、Clemens と Friedman の着想である。原論文は弦理論から仮説を導いていない。p.334 の校正時追記でも §4 の対象を *rakshasa* と呼ぶことを提案し、滑らかな Kähler の場合を Calabi–Yau と呼んでいる。

| 問い | 固定するもの | 求めるもの |
| --- | --- | --- |
| [Reid §§4,6,8](https://gdz.sub.uni-goettingen.de/de/id/PPN235181684_0278?tify=%7B%22pages%22%3A%5B346%2C347%5D%7D) | 十分大きな一つの $N$ と $M_N=\#_N(S^3\times S^3)$ | Moishezon 空間の変形に由来し $K=0$ の複素構造のモジュライの既約性。先立つ問題は収縮可能な孤立有理曲線の存在で、構成には整数 $H_2$ を張る本数が必要 |
| Reid §9 | 有界な入力族 $\mathcal F$ ごとに $N$ を選べる | 一般ファイバーが $M_N$ となる一つの既約解析族。各入力はその**あるファイバーと双有理型同値**でよく、特異ファイバーを許す |
| 転移グラフ | 許す特異点・頂点・辺の種類 | 二つの変形族の間に辺の有限列があるか。途中で位相型が変わる |
| 物理的な真空空間 | 弦理論の種類、超対称性、離散データ、含める自由度 | ポテンシャルの零点の枝が接するか。双対性で同じ理論になるか、時間発展で到達するかはさらに別の問い |

§4 は canonical 特異点、標準束自明、余次元二以上の解析集合を除いた後の単連結性と、滑らかな場合の Hodge 数の条件を掲げる。§8 の帰納極限は構成されていない。§9 は §8 の二問への肯定的な答えを仮定した構想である。現代の $\partial\bar\partial$ 補題はここでの作業条件で、原文の文言とは区別する。[Rossi, Geometric transitions, 予想5.4, 5.9](https://arxiv.org/pdf/math/0412514) と [Collins, An introduction to conifold transitions, §5.2 予想5.1](https://arxiv.org/pdf/2509.01002#page=23) を比べると後世の用法の違いが分かる。後者の辺は出発点の一般メンバーからの転移である。例えば $uv=0$ の二軸は原点で接して連結でも可約である。真空の局所模型がこの方程式だと仮定する必要はない。

### 物理との接点が生じた時期

- P. S. Green–T. Hübsch, [Connecting moduli spaces of Calabi–Yau threefolds](https://doi.org/10.1007/BF01218081), Commun. Math. Phys. **119** (1988), 431–441 は、ある族の一般元が別の族の節点特殊化の小解消になることを調べ、Reid と超弦模型の統一を明示的に結びつけた。同年の [Possible Phase Transitions Among Calabi–Yau Compactifications](https://doi.org/10.1103/PhysRevLett.61.1163) も参照。
- P. Candelas–P. S. Green–T. Hübsch, [Finite distance between distinct Calabi–Yau manifolds](https://doi.org/10.1103/PhysRevLett.62.1956) (1989)、*Rolling Among Calabi–Yau Vacua*, Nucl. Phys. B **330** (1990), 49–102。節点までの有限距離が、低エネルギー理論の特異性の解釈に先行した。[Hübsch の回顧と原著目録](https://tristan.nfshost.com/Research/Conifolds.html) は研究の成立事情を区別している。
- M. Kontsevich, [The moduli space of all Calabi–Yau threefolds](https://www.ihes.fr/~/maxim/TEXTS/ModuliCFT-AT1995.pdf), [Bonn Arbeitstagung 1995](https://archive.mpim-bonn.mpg.de/id/eprint/2058/1/preprint_1995_50.pdf)。この5頁の講演ノートが現在の研究と最も直接に交わる。p.2 に曲線類の関係空間と座標超平面による層別、p.3 に $H^{3,0}$ の直線の合併としての Lagrange 錐と A 模型の斉次化した prepotential の微分のグラフがある。普遍的な B 模型の錐を考え、層そのものの幾何と層を横断する特異性を鏡対称性が交換するという構想を述べる。著者自身が通常の弦模型の及ばない非 Kähler 型を意識している。普遍錐や大域的な貼り合わせの証明は書かれていない。[Morrison, Through the Looking Glass, §4 末尾](https://arxiv.org/pdf/alg-geom/9705028#page=17) もこの講演を引用する。
- M. Kontsevich, [Mirror symmetry in dimension 3, §1.4, p.279](https://www.numdam.org/article/SB_1994-1995__37__275_0.pdf#page=6)。1995年6月の Bourbaki 講演、1996年刊。正規化した体積形式の消滅周期を節点の平滑化座標に選べば、座標ベクトルが例外曲線類への写像の核に入ることまで明記している。§3.2 では二つの錐を比較する。

## 2　節点の一つの関係空間を二方向から読む

互いに交わらない $k$ 本の $(-1,-1)$ 曲線 $C_i\subset Y$ を通常二重点に収縮し、全節点を平滑化できるとする。$X$ を平滑側、$Z$ を中心、$\delta_i\subset X$ を消滅三球面とする。

$$
Y\xrightarrow{\ \mathrm{small}\ }Z\longleftarrow X
\quad\text{（右の矢印は退化を表す）},\qquad
c=\operatorname{rk}\langle[C_i]\rangle,\quad
r=\operatorname{rk}\langle[\delta_i]\rangle .
$$

階数は有理係数で取る。手術の完全列で $r+c=k$。両者の外部を同一視し向きをそろえると

$$
H_3(X,\mathbb Q)\xrightarrow{\,\gamma\mapsto(\gamma\cdot\delta_i)_i\,}
\mathbb Q^k\xrightarrow{\,e_i\mapsto[C_i]\,}H_2(Y,\mathbb Q)
\longrightarrow H_2(X,\mathbb Q)\longrightarrow0 .
$$

したがって曲線の関係空間は $r$ 次元で、消滅球の関係空間は $c$ 次元である。$X\to Y$ の向きに読むと

$$
\Delta b_2=c,\qquad\Delta b_3=-2r,\qquad \Delta\chi=2k .
$$

両側が通常の Kähler Calabi–Yau 三次元多様体なら $(\Delta h^{1,1},\Delta h^{2,1})=(c,-r)$。$Y\to X$ の向きで $H_2(Y,\mathbb Z)$ を全て消し、$X$ が二連結となれば $N=b_3(X)/2=1+h^{2,1}(Y)+r$ である。整数生成と有理的な階数、全節点に効く平滑化の存在は別々に要る。

- **複素側**　Friedman の平滑化判定に現れるのは $\sum a_i[C_i]=0$、全 $a_i\ne0$ という関係である。変形の仮定は [R. Friedman §2](https://arxiv.org/pdf/1708.00828) と [Collins §4](https://arxiv.org/pdf/2509.01002) を参照。任意の非 Kähler 空間に対する無条件の判定としては使わない。
- **シンプレクティック側**　[Smith–Thomas–Yau, Symplectic conifold transitions, 定理2.9](https://arxiv.org/pdf/math/0209319) では、互いに交わらない Lagrange 三球面について $\sum b_i[\delta_i]=0$、全 $b_i\ne0$ が、ある小解消の選択で例外球面をシンプレクティックにできる条件になる。これは手術と両立する構造の話である。
- **周期側**　[Lee–Lin–Wang, Towards A+B theory, 定理0.1–0.3](https://arxiv.org/pdf/1502.03277) は射影的な転移でこの双対性を使い、余分な方向の Gauss–Manin 接続と Dubrovin 接続の対数部分を結びつける。再構成には補空間と消滅球・例外曲線に関するデータが入る。[Castaño-Bernard–Matessi, 定理7.3 と予想8.3](https://arxiv.org/pdf/1301.2930) はトロピカルな二サイクルから両側の良い関係を作る。逆向きの一般性には予想が残る。

## 3　四次元 $\mathcal N=2$ 有効理論で何が正則になるか

**一つの消滅球。** [A. Strominger, Massless Black Holes and Conifolds in String Theory](https://arxiv.org/pdf/hep-th/9504090), §§2–4, (2.4), (2.7), (3.8), (4.1)。通常の IIB 型では $z=\int_\delta\Omega$ がベクトル多重項の局所座標で、双対周期の多価部分は向きの規約を除き $z\log z/(2\pi i)$。従って計量の対数発散は距離では可積分である。D3 ブレーンが $\delta$ を巻いた BPS 粒子の質量は $e^{K_{\rm cs}/2}|z|$ に比例する。これを消去した作用の一ループ補正が対数項を再現する。質量零になる場を含めた Wilson 有効作用を考える理由がここにある。[C. Vafa, A Stringy Test of the Fate of the Conifold](https://arxiv.org/pdf/hep-th/9505023), (4)–(5), 脚注2 は種数一の重力結合による検査である。指数で相殺する余分なベクトル多重項と超多重項の対までは排除しない。

**平面を含む五次。** 平面を $x_0=x_1=0$ と置くと五次式は $x_0 f_4+x_1g_4$ と書ける。平面上で一般の二つの四次式が交わる16点が節点になる。[B. R. Greene–D. R. Morrison–A. Strominger, Black Hole Condensation and the Unification of String Vacua](https://arxiv.org/pdf/hep-th/9504145), §§3–5 は消滅球にただ一つの関係 $\sum_i\delta_i=0$ があることを使う。電荷ベクトルは基底の取り方により $e_1,\ldots,e_{15},-\sum e_i$ である。

| 量 | 平滑な五次 $X$ | 射影的小解消 $Y$ |
| --- | ---: | ---: |
| $(h^{1,1},h^{2,1})$ | $(1,101)$ | $(2,86)$ |
| $\chi$ | $-200$ | $-168$ |
| IIB の質量零ベクトル多重項数 | 101 | 86 |
| 普遍超多重項を含む中性超多重項数 | 2 | 3 |

16個の超多重項から実 $3\cdot15$ 本のモーメント写像方程式と $15$ 次元のゲージ作用を引くと実4次元が残る。一般にも相互に局所的な電荷で、各節点から一つの超多重項が現れて全 $U(1)^r$ が Higgs 化されると仮定すれば、横断的な Higgs 枝の四元数次元は $k-r=c$。これは小解消の存在を電荷の数だけから証明する議論ではない。さらに [Greene–Morrison–Vafa, A Geometric Realization of Confinement](https://arxiv.org/pdf/hep-th/9608039#page=11), (3.13)–(3.18) は、この等係数一関係の局所模型で Higgs 側の商が $xy=u^{16}$ となることを示す。場を残した作用の正則性と、真空空間の滑らかさは別である。

**世界面の検査。** 固定したフェルミオン数の規約で、滑らかなコンパクト $(2,2)$ SCFT の離散スペクトルが保たれる変形に沿って Witten 指数は一定である。幾何学的極限では $Z_{\rm ell}(\tau,0)=\chi$ となる [Kawai–Yamada–Yang §5.3 (5.6)–(5.7)](https://arxiv.org/pdf/hep-th/9306096#page=15)。表の差32は、二つの理論の間をこのような変形だけで結ぶことを妨げる。一方、[Ooguri–Vafa](https://arxiv.org/pdf/hep-th/9511164) と [Ooguri–Wang §2.2, (2.15)–(2.16), 脚注13](https://arxiv.org/pdf/2405.00674#page=18) が論じる**鏡五次**の conifold 点では、有限距離で $\Delta=1/2$ から連続スペクトルが現れる。これは表の16節点の計算とは別の例である。後者は二次元 QFT による Reid の問題の理解を将来の課題とする。IIA 型で同じ複素構造退化を考えると超多重項側になり、[Ooguri–Vafa, Summing up D-Instantons](https://arxiv.org/pdf/hep-th/9608079) は重力を切り離す極限で Euclid 的 D2 ブレーンの補正を扱う。

## 4　非 Kähler 側に入る二通りの転移

### 二次ホモロジーを消す平滑化

[Becker–Becker–Dasgupta–Green–Sharpe, Compactifications of Heterotic Strings on Non-Kähler Complex Manifolds II, §6.1](https://arxiv.org/pdf/hep-th/0310058#page=67) (2003) は $M_N$ を名指しし、$N=1$ の正則体積形式が当時知られていなかったことと、大体積近似に関する困難を指摘した。後者は次の計算で精密に言える。固定したコンパクト Kähler 三次元多様体 $Y$ 上で曲線類が実 $H_2$ を張るなら

$$
\left(\int_{C_i}\omega_t\to0\quad\forall i\right)
\Longrightarrow [\omega_t]\to0
\Longrightarrow \operatorname{Vol}(Y,\omega_t)=\tfrac16\int_Y\omega_t^3\to0 .
$$

第一の含意は有限次元の双対性、第二は三次交叉形式の連続性である。射影的な中心に大きな偏極を残せる場合と異なり、残りの空間を大きく保ちながらこの収縮を Kähler 類の極限で実現することはできない。解析的収縮は計量極限を仮定しないし、非閉な Hermitian 形式にもこの体積の論証は適用できない。同論文中の位相型に関する略述は、単連結性と整数ホモロジーの検査に置き換えて用いる。

[Collins–Gukov–Picard–Yau, Special Lagrangian Cycles and Calabi–Yau Transitions](https://arxiv.org/pdf/2111.10355) は、この方向の幾何と物理を一つの論文で論じる。**定理1.1** は単連結 Kähler の $Y$ からの転移で十分小さい平滑化上の消滅球を摂動し、剛直な特殊 Lagrange 三球面を作る。ここで $\omega|_L=0$ と $\operatorname{Im}(e^{-i\theta}\Omega)|_L=0$ を課し、$d\omega^2=0$ を使う。$d\omega=0$ は仮定していない。**§6, pp.31–32 の物理解釈** は、四次元で $\mathcal N=2$ から $\mathcal N=1$ への移行を質量項により説明しようとする提案である。この解釈では IIB の消滅球を巻く粒子は BPS でない。存在定理から直ちに通常のシンプレクティック深谷圏や $\mathcal N=2$ の BPS スペクトルは得られない。

### 独立な三球面一つを消す小解消

$k=r=1$ のとき、フラックスのない一電荷の模型で超多重項を $(u,v)\in\mathbb C^2$ とすれば、零レベルの方程式 $uv=0,\ |u|^2-|v|^2=0$ の解は原点だけである。対応する小解消の例外曲線は実ホモロジーで零なので、Kähler 形式の正値性とも両立しない。

1. [Polchinski–Strominger, New Vacua for Type II String Theory](https://arxiv.org/pdf/hep-th/9510227#page=11), (39)–(41), pp.11–12 は RR フラックスによるモーメント写像の項を軽い場の凝縮で相殺する。非 Kähler 空間の可能性に言及して Reid を引用した。
2. [Chuang–Kachru–Tomasiello, Complex/Symplectic Mirrors](https://arxiv.org/pdf/hep-th/0510042), §§2, 3.3, 4 は、IIB で消える $A$ に対し交叉双対な $B$ に $F_3$ のフラックスを入れる。普遍超多重項の寄与で方程式が変わり、小結合で凝縮量は規約を除き $g_s\sqrt{n}$ のオーダーとなる。非零フラックスでは元の複素構造の方向にポテンシャルが生じる。フラックスなしの平坦な枝をそのまま延長したものではない。
3. 同論文 (3.4) は新しい真空を **IIB の複素非 Kähler 小解消** $\Delta(b_2,b_3)=(0,-2)$、(3.5) はその鏡を **IIA のシンプレクティック手術** $(-1,0)$ と解釈する。例外曲線の積分から排除できるのは当該曲線を正にする閉形式である。p.16 で幾何学的同定を予想と明記し、pp.20–21 では大半径の超重力近似での制約と小解消付近の弦補正を論じる。pp.24–25 の鏡版 Reid 構想では質量をもつ場も含む配置空間を考える。配置空間がつながってもポテンシャルの零点集合がつながるとは限らない。

ここでは **平滑側が通常の Calabi–Yau** である。一つ前の節の **小解消側が Kähler** という仮定との向きの違いが重要である。両側とも非 Kähler の $M_2\to M_1$ を実現する論文は今回確認できなかった。

## 5　ヘテロティック弦と非 Kähler 計量

### どの方程式まで解けているか

ここでは [Picard, Calabi–Yau Threefolds Across Quadratic Singularities, §3.3.1](https://arxiv.org/pdf/2501.19313#page=22) の規約で書く。$\Omega$ は零点のない正則三形式、$\omega$ は Hermitian 形式、$h$ は正則ベクトル束 $E$ の Hermitian 計量であり、$F_h$ と $R_\omega$ はそれぞれの Chern 曲率とする。行列式を自明化した場合の方程式は

$$
d(\|\Omega\|_\omega\omega^2)=0,\qquad
F_h^{0,2}=0,\quad F_h\wedge\omega^2=0,\qquad
i\partial\bar\partial\omega=\alpha'
\left(\operatorname{Tr} F_h\wedge F_h-\operatorname{Tr} R_\omega\wedge R_\omega\right).
$$

最後が異常消去に関する Bianchi 恒等式である。複素三次元では $d\omega_0^2=0$ を満たす balanced 形式を共形変換して第一式を得られ、中央の零傾斜の方程式はこの共形変換で保たれる。最後の式には別の解析が要る。

| 原典と参照箇所 | 平滑化・小解消に関して得られたもの | 仮定と限界 |
| --- | --- | --- |
| [Gutowski–Ivanov–Papadopoulos (2002), 定理1](https://arxiv.org/pdf/math/0205012) | $N\ge2$ の連結和で Bismut 接続の制限ホロノミーを論じた初期の研究 | $\partial\bar\partial$ 補題だけから balanced 性を推論しない。以下の存在論には Fu–Li–Yau を用いる |
| [Fu–J. Li–Yau, 定理1.2・系1.3](https://arxiv.org/pdf/0809.4748#page=2) | 有限基本群をもつ滑らかな Kähler Calabi–Yau からの十分小さい平滑化上で balanced 計量を構成 | $N\ge2$ の各 $M_N$ 上にこの方法で得られる例がある。あらゆる複素構造に対する主張ではない |
| [Chuan](https://arxiv.org/abs/1012.3107) と [Collins–Picard–Yau, 定理1.1、注意1.2–1.4](https://arxiv.org/pdf/2102.11170#page=4) | 前者は付加条件を満たす束、後者は Fu–Li–Yau 計量に関して平滑側の正則接束に Hermitian–Yang–Mills 計量を構成 | 背景計量と接束計量を区別する。消滅球付近を拡大した極限での性質だけでは大域的な異常消去には足りない |
| [Giusti–Spotti, 冒頭の定理](https://arxiv.org/pdf/2301.11636#page=2) | 節点をもつ Kähler Calabi–Yau のコンパクト小解消に Chern–Ricci 平坦な balanced 計量 | 中心に特異 Calabi–Yau 計量を仮定。一般の $M_2$ の節点境界にその入力はない |
| [B. Friedman–Picard–Suan, 定理1.3、注意1.1](https://arxiv.org/pdf/2404.11840#page=3) | 有限基本群をもつ Kähler 側からの転移を、balanced 計量と接束の HYM 計量の各々で Gromov–Hausdorff 連続に実現 | 各系列で両側から中心の同じ距離空間に収束する。二系列の極限距離の相互一致や弦の真空の連続性までは述べていない |
| [Picard, 予想3.8、注意3.9–10](https://arxiv.org/pdf/2501.19313#page=22) | Yau の予想。十分小さい各 $t$ で上の全系を満たす計量、束計量と $\alpha'_t>0$ を求める | 最も簡単な版は $E=T^{1,0}X_t$ とする。$\alpha'$ を固定した単一の連続族という主張まで含めない |

**解の空間にも問題がある。** [de Lázari–Lotay–Sá Earp–Svanes, 定理1.1 と直後](https://arxiv.org/pdf/2409.04382#page=2) の heterotic $SU(3)$ 系では固定した非零の $\alpha'$ で変形・障害の空間の次元が等しく、期待次元は零となる。実次元が正の解族もあり、全解の剛性や非連結性は従わない。著者ら自身が Reid の問題への適用で $\alpha'$ の可変性を論じる。[García-Fernández–Gonzalez Molina–Streets §8.5](https://arxiv.org/pdf/2408.11674#page=67) は、別の接続の選択を許し、先に Bianchi 恒等式を満たしてそれを保つ流で残りの方程式を解く方針を示す。各複素構造での存在、解の選択の連続性、特異極限の制御を区別すべきである。

**物理的近似の範囲。** [Ivanov–Papadopoulos](https://arxiv.org/pdf/hep-th/0008232) のコンパクト・無源・閉じた捩率をもつ超対称背景への制約、[McOrist–Picard v3 (2026) §§6.1–6.3](https://arxiv.org/pdf/2507.02388) の $\alpha'^2$ までの解析を参照。後者では作用の Hull 接続と変数変換後の式を区別する。固定した $b_2=0$ のコンパクト多様体上で、全ての場に滑らかで非退化な $\alpha'\to0$ 極限があり無源の通常の閉捩率の仮定に入れば、極限に Kähler 計量が必要になり矛盾する。特異極限や高次補正を含む背景についての一般の不存在は従わない。[Foscolo–Garcia-Fernandez (2026)](https://arxiv.org/abs/2609.28280) による IIB 系の余等質性一の完備な非 Kähler 解は非コンパクトな conifold 平滑化上の結果で、コンパクトな転移の別の問題を扱う。

### 束と五ブレーンを含めた転移

ヘテロティック弦で幾何学的データを比較するには、適切な規約で $c_2(TX)-c_2(E)=[W]$ となる五ブレーンの曲線類も追う。これは位相条件であり、微分形式の方程式や束の安定性とは別の条件である。

- [Candelas–de la Ossa–He–Szendrői, Triadophilia, §3](https://arxiv.org/pdf/0706.3134) は束を運ぶための条件を検討し、小解消の例外曲線への制限の自明性を具体例で調べた。
- [Anderson–Brodie–Gray (2023), §§2–4](https://arxiv.org/pdf/2211.05804) は余接束の変化を small instanton 転移で解釈し、束・五ブレーンの対応と $(0,2)$ 模型の標的空間双対性との関係を提案した。式 (2.19) の左端の単射性の検証範囲について脚注3を参照。
- [Anderson–Gray–Patil–Scanlon, Mapping moduli across heterotic conifolds](https://arxiv.org/pdf/2512.18124#page=23), [Phys. Rev. D **114**, 086011 (2026)](https://doi.org/10.1103/7wbt-88y4), §§5–6 は、一例で95世代の摂動的超ポテンシャルの正則湯川結合147,440個がモジュライの関数として一致すると報告する。対称三次の係数の数 $\binom{97}{3}$ と一致する。Kähler 部分の完全な対応と非摂動的な検査が残る。ここで問う双対性は二つの記述が同じ理論を表すという主張である。二つの異なる真空の枝がある点で出会うことと区別したい。

### 世界面からの直接の提案

[A. Adams, Conformal Field Theory and the Reid Conjecture (2007)](https://arxiv.org/pdf/hep-th/0703048), pp.1–4 は特に重要である。$K3\times T^2$ と非 Kähler な Fu–Yau 型トーラス束の $(0,2)$ GLSM で、小半径の Landau–Ginzburg オービフォールド相がボソン化・フェルミオン化を介して同型になる例を構成した。著者が注意した通り、世界面超重力と結合する前の probe CFT の比較である。p.4 で連結和上のヘテロティック理論の難しさにも触れる。$K3\times T^2$ 自身が単連結でなく、Reid §4 の範囲外にある。

[Becker–Tseng–Yau (2007)](https://arxiv.org/pdf/0706.4290) は K3 のオービフォールド極限と M 理論双対を使う。[Israël–Melnikov–Minasian–Proto, Topology change and heterotic flux vacua](https://arxiv.org/pdf/2312.08923) は超電荷8個の例で Narain T 双対性を新超対称指数により検査し、同じ方法が適用できない四次元 $\mathcal N=1$ の例も扱う。特殊な相の同一視から一般の単連結三次元多様体の既約性は導けない。

## 6　大域的連結性をめぐる証拠の範囲

| 文献 | 結論 | どこで一般化が止まるか |
| --- | --- | --- |
| [Green–Hübsch](https://doi.org/10.1007/BF01218081)、[S.-S. Wang 定理1.1＝5.6](https://arxiv.org/pdf/1603.03929) | 射影空間の積の完全交叉 Calabi–Yau 三次元多様体のパラメータ空間を conifold 転移の有限列で結ぶ | 各段で半普遍族が変わり得る |
| [J. Xu 定理3・系1](https://arxiv.org/pdf/1202.1110) | 多重次数の各成分が正の一般の完全交叉から曲線を収縮・平滑化して $M_N$ に至る | 異なる入力が同じ $N$ の同じ既約族に入るかは残る |
| [Chiang–Greene–Gross–Kanter pp.16–20](https://arxiv.org/pdf/hep-th/9511204#page=16)、[Avram–Candelas–Jančić–Mandelberg pp.3–4](https://arxiv.org/pdf/hep-th/9511230#page=3) | 重み付き射影超曲面7,555のリストの間に多面体と特殊化を使う道を報告 | 通常二重点より悪い特異点を含み、電気・磁気双方の軽い状態が同時に現れ得る。全辺に §3 の可換模型を適用できない |
| [Rossi 系16・定理29](https://arxiv.org/pdf/1304.1695)、[Davies 定理4.7–4.8](https://arxiv.org/pdf/1309.6778) | 通常の conifold 転移は基本群を保存する。巡回群による局所商を許す hyperconifold 転移は基本群を変え得る | 単連結性を外すと通常二重点だけのグラフは非連結。さらに因子を点へ収縮する原始的な II 型転移そのものは conifold 転移に変形できない。別経路まで排除しない |
| [Anderson–Gray–Nally–Taylor (2026) §§II–IV](https://arxiv.org/abs/2606.08427) | 明白な種数一ファイブレーションを欠く Kreuzer–Skarke の29,223多面体と53個の完全交叉配置を、ファイブレーションをもつ側に結ぶ。後者のうち48は分割、残り5は半直線の追加 | 非反射的な多面体やオービフォールド特異点をもつ中間模型も許す。全てのファイブレーションを相互に結ぶ問題、全ての辺の局所幾何、固定 $N$ の問いは残る |

これらの結果の解釈には次の四点が役に立つ。

1. **flop と conifold transition。** [Witten (1993)](https://arxiv.org/pdf/hep-th/9301042) と [Aspinwall–Greene–Morrison (1993)](https://arxiv.org/pdf/hep-th/9301043) は複素化した Kähler モジュライで異なる幾何学的な相の間を動く機構を与えた。flop では小解消の選択が変わり、上記の平滑化との比較で生じた Euler 数の跳びは起きない。壁の実余次元と複素化後の特異集合を区別する。
2. **特異点の種類と軽い状態。** [Davies (2011) pp.18–20](https://arxiv.org/pdf/1102.1428#page=18) は $S^3/\mathbb Z_m$ を巻く D3 に $m$ 通りの平坦な線束があり、$m$ 個の超多重項と一つの $U(1)$ が現れることを $\Delta(h^{1,1},h^{2,1})=(m-1,-1)$ と照合する。[Katz–Morrison–Plesser §§2–3](https://arxiv.org/pdf/hep-th/9601108) では種数 $g$ の曲線に沿う横断的 $A_{n-1}$ 特異点が IIA 型で $SU(n)$ と随伴表現の超多重項 $g$ 個を与える。物理の Type II と収縮の II 型も異なる用語である。
3. **六次元と五次元。** [Morrison–Vafa §7](https://arxiv.org/pdf/hep-th/9603161) と [Taylor §4.9.2](https://arxiv.org/pdf/1104.2051) は楕円ファイバー付き三次元多様体を使う六次元 F 理論で、底を固定した Higgs 化と底の曲線の収縮に伴う張力零の弦を議論する。五次元 M 理論の粒子を作るのは二サイクルを巻く M2 ブレーンである。[Mohaupt–Saueressig](https://arxiv.org/pdf/hep-th/0410273) はその有効模型で時間発展と転移点付近への捕捉を研究した。各理論で何を動かせるかは異なる。
4. **運動とフラックス。** [Lukas–Palti–Saffin](https://arxiv.org/pdf/hep-th/0411033) の IIB 宇宙論では転移の実現が軽い場の初期励起に依存する。[Gao–Lou–Wang](https://arxiv.org/pdf/2505.15305) は消滅球を貫くフラックスを零とするオリエンティフォールド模型で、解消側と非幾何学的と解釈する側の間のトンネル効果を推定した。[Schachner (2026年12月)](https://arxiv.org/abs/2612.31213) は消滅球を貫くフラックスも用いた極値探索とモノドロミーによる極小点の列を論じる。ポテンシャルの異なる極小点を追えることから、真空の連続変形や解析族は得られない。

## 7　鏡対称性、D ブレーン、位相的弦

**周期錐の交換。** [別稿](../papers/period-cones.tex)の定義3.3は、小解消の曲線類と鏡側の消滅球面の関係を比較する。同じ転移の内部での直交性とは区別する。[Wuebben, Theorem A, Proposition 3.5](https://bwuebben.github.io/papers/cy-conifold-relations/paper.pdf#page=16) は指定した Batyrev 族で admissibility、(U)、(Proj) と係数領域の条件を課し、整数関係の一致を主張するプレプリントである。正則項や全ての部分小解消の比較までを含む別稿定義4.4の図式全体についての主張はそこからは従わない。

**離散データは経路を妨げ得る。** [Aspinwall–Morrison、付録 Gross, Stable Singularities in String Theory](https://arxiv.org/pdf/hep-th/9503208) は、幾何学的な平滑化が存在しても捩れにより相関関数の連続的変形が妨げられる模型を論じた。[Katz–Klemm–Schimannek–Sharpe §§3–5](https://arxiv.org/pdf/2212.08655) と [Schimannek (2025)](https://arxiv.org/pdf/2504.06115) は節点の非 Kähler 小解消で例外曲線が非零の捩れ類をもつ場合、平坦な分数 $B$ 場、非可換解消と捩れを区別する不変量を研究する。滑らかな $M_N$ では $H_2(M_N,\mathbb Z)=0$ なので、定数係数の $H^2(M_N;U(1))=0$。ここでの平坦な離散 $B$ 場は使えない。非零曲率の背景や特異中心上のデータは別である。

**開弦と閉弦の比較には異なる精度の結果がある。** [Gopakumar–Vafa](https://arxiv.org/pdf/hep-th/9811131) と [Ooguri–Vafa](https://arxiv.org/pdf/hep-th/0205297) の大ランク双対性は、局所模型 $T^*S^3$ の零切断上の Chern–Simons 理論と解消 conifold 上の閉じた位相的 A 模型を結ぶ。ここでのランクは $M_N$ の $N$ と無関係である。コンパクト版では [Vafa §6](https://arxiv.org/pdf/hep-th/0008142) が全電荷の相殺を伴うブレーン・反ブレーンの機構を提案し、[Diaconescu–Florea](https://arxiv.org/pdf/hep-th/0302076) が種数零で具体例を検査した。[Diaconescu–Donagi–Pantev §§2–3](https://arxiv.org/pdf/hep-th/0506195) は射影的な crepant 解消をもつ状況で、閉弦側の prepotential の法線方向の一次変化と開弦側の鎖積分・Abel–Jacobi 写像の関係を混合 Hodge 理論で証明した。後者は本研究の相対周期を比較する有力な出発点だが、非 Kähler 両側への拡張は必要である。

**特異項には異なる重みがある。** 種数一について [Ghoshal–Vafa](https://arxiv.org/pdf/hep-th/9506122) は局所 conifold と自己双対半径の $c=1$ 弦を対応させた。数学的には [Fang–Lu–Yoshikawa 定理8.2](https://arxiv.org/pdf/math/0601411#page=43) の一節点の式と [Eriksson–Freixas i Montplet–Mourougane 定理B、7.3](https://arxiv.org/pdf/1809.05452#page=41) がある。滑らかな全空間から円板への射影的な退化で、一般ファイバーが Calabi–Yau 三次元多様体、中心の特異点が節点 $k$ 個なら、$\log\tau_{\rm BCOV}$ の $\log|t|^2$ の係数は $k/6$。次節のモノドロミーの係数は電荷の二乗を重みとする。二つは原理的に異なる。非 Kähler な $M_N$ の族に射影的 BCOV 定理を適用することはできない。

## 8　本研究の A・B・C に対する読み方

以下は文献と [主稿](../papers/reids-fantasy.tex) の対応の整理である。主稿の各定理は研究草稿の主張として引用する。物理的な実現をその仮定や証明に用いていない。

**A　共通の解析族。** [定理5.10](../papers/sections/arrangement.tex) で曲線類の関係空間 $R=\ker(\mathbb C^k\to H_2(Y,\mathbb C))$ への消滅周期写像を考えると、節点を残す条件は対応する座標が零になることである。Kontsevich の Bonn 講演 p.2 に関係空間と層別があり、Bourbaki 講演 p.279 に消滅周期による線形化もある。先行研究との比較で焦点となるのは、部分集合ごとの同時小解消が**各部分収縮の半普遍変形を尽くす**ことと、それを使って異なる入力を一つの既約族に収容することにある。[定理5.30](../papers/sections/common-ci.tex) は $142\le N\le401$ で射影空間内の完全交叉五型について後者を主張する。これを全真空の統一や固定 $N$ の全モジュライの既約性と読み替えることはできない。

**B　幅と電荷。** [主稿 (5.6)](../papers/sections/arrangement.tex) の周期の対数項は、消滅周期を $P_i=D_i z$ と書くと

$$
w_{\rm sing}=-\frac1{2\pi i}\sum_i D_i^{\mathsf t}P_i\log P_i,\qquad
\left(\frac{\partial w}{\partial z}\right)_{\rm sing}
=-\frac1{2\pi i}\sum_i D_i^{\mathsf t}D_i\log P_i .
$$

第二式では一価正則な項を省いた。電荷を比較するときは原始的な整数基底に戻す。これは符号の規約を除いて [Greene–Morrison–Strominger (4.9)–(4.13)](https://arxiv.org/pdf/hep-th/9504145#page=9) の一ループ係数を一般の電荷行列に書き直したものと同じ形である。[Bastian–van de Heisteeg–Schlechter (4.41)–(4.43)](https://arxiv.org/pdf/2306.01059#page=45) も一変数の周期とモノドロミーを比較する。

[定理6.1](../papers/sections/period.tex) の場合、$\delta_i=m_i\delta$、$\delta$ は原始元とし、横断円板で $\kappa=\sum m_i^2$ となる。$m_i$ は **例外曲線の関係** の係数でもある。本ノートの $k$ は主稿 §6 の節点数 $r$ にあたり、本ノートの $r$ はここで1である。[幅245の例](../papers/sections/elliptic-flops.tex) では次の数を得る。

| $\lvert m_i\rvert$ | 1 | 2 | 3 | 4 | 5 | 6 | 合計 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 節点の個数 | 8 | 7 | 2 | 5 | 3 | 1 | 26 |
| 幅への寄与 | 8 | 28 | 18 | 80 | 75 | 36 | 245 |

すなわち節点数26、消滅球の階数1、曲線類の階数25、幅245である。主稿の係数列から絶対値の度数、最大公約数1、平方和を再計算した。$H^3$ の偏極については [Chi Li 定理1.2](https://arxiv.org/pdf/2202.10353) が小平滑化に適用される。有限距離と同じ対数係数を得ても、この非 Kähler 例に26個の BPS 粒子が存在するとは結論できない。また正則な部分や同一周期の異なる小解消を見分けるには、絶対周期に加えて鎖積分や精密第二 Chern 類が必要になる。

**C　原始一節点。** [定理8.1・8.4](../papers/sections/primitive-boundary.tex) の仮定下で、$M_2$ の節点境界のモノドロミーの幅を分岐次数で割った $\kappa_*$ が1なら、消滅球の係数は一つだけで $\pm1$ となる。だが $M_1$ 上で $\partial\bar\partial$ 補題を得るにはさらに

$$
e(Z)=\dim_{\mathbb C}\operatorname{Ext}^1_Z(\Omega_Z^1,\mathcal O_Z)=1
$$

が要る。電荷の階数は大域変形次元を決めない。[課題5](tasks/conifold.md) の幅245から原始一節点へ向かう経路に必要な Torelli モノドロミーや相対周期の条件も、軽い状態の数え上げでは検出できない。

**$M_1$ での計量の検査。** [s3xs3 主稿 v1.5、定理1.1 の構成](https://github.com/uedakazushi/s3xs3/blob/e57ed2ab3e72e9f0c825697c12812ac76e785347/papers/s3xs3.tex) のように、標準束自明でも代数次元が正なら有効因子がある。$M_1$ 上の balanced 形式なら $\omega^2$ は閉じて $H^4(M_1,\mathbb R)=0$ より完全であり、その因子上の積分は零になる。これは正値性に反する。従ってこの構成のままでは共形 balanced 条件も満たせない。2003年に指摘された正則体積形式の問題を越えても、通常のヘテロティック解までにはこの障害がある。

さらに、仮に C の解があっても、$\partial\bar\partial$ 補題により $H^{2,2}_{BC}(M_1)\hookrightarrow H^4(M_1,\mathbb C)=0$ となるのは異常消去のコホモロジー条件に過ぎない。実際、$E=T^{1,0}M_1$ で両方に同じ接続を使うと $\partial\bar\partial\omega=0$ になってしまう。共形 balanced 条件から得る閉じた正の $(2,2)$ 形式 $\beta=\|\Omega\|_\omega\omega^2$ は $\partial\bar\partial$ 完全なので、部分積分すると $\int\omega\wedge\beta=0$ となり矛盾する。これは $M_N$ 上でも同仮定の下で成り立つ。同じ正則束に**異なる計量**を使う選択はこの論証で排除されない。

### 次に原稿と照らす箇所

- 部分小解消の半普遍性と包含への両立は主稿定理5.10、正則化後の法方向の段階的縮約は別稿命題2.3を使う。鏡側の比較には飽和指数と商に移る前の境界周期も調べる。
- [課題5](tasks/conifold.md) では対数項を差し引いた正則部分と、同じ道で運んだ相対周期を重点的に調べる。節点数や絶対周期だけを条件にした模型は $e(Z)$ や実際の中心を保証しない。物理からの示唆はこの比較に用いる。
- [s3xs3 の代数次元零の課題](https://github.com/uedakazushi/s3xs3/blob/main/research/tasks/zero-dimension.md) では、balanced 計量の存在、束の HYM 条件、異常消去、物理的な摂動展開を順に分ける。C の定義にはどの計量条件も加えない。

### 調査範囲と確実性

2026年12月29日までに検索できた公開資料を対象とした。Reid の原誌画像（特に pp.330–333）、Kontsevich の手書き5頁、弦理論の原論文、数学論文の該当定理を中心に、書名・著者・引用文献と arXiv の本文を相互にたどった。初期の研究史には原著抄録と Hübsch の回顧も用いた。リンクの頁・式番号は主にリンク先のプレプリントに従う。コンパクトな三次元多様体の転移に重点を置き、局所模型や flux landscape は比較に関わるものに絞った。未確認の一般化について不存在や優先権を主張しない。講演の着想、低エネルギー有効理論の計算、数学的存在定理、研究草稿での主張は証拠の範囲が異なる。
