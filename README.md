# Reid の既約性問題

2026-12-29 / v0.74　日本語研究草稿・研究ノート・計算

[研究方針](research/PLAN.md) · [研究ノート](research/NOTES.md) · [主原稿](papers/reids-fantasy.tex) · [曲線の交換](papers/curve-exchange.tex) · [周期錐](papers/period-cones.tex) · [文献](papers/references.bib) · [作業指示](AGENTS.md)

$M_N=\#_N(S^3\times S^3)$ 上の標準束が自明な複素構造を研究する。Reid の固定した N での既約性の問いと、有界族ごとに一つの既約解析族を求める構想を主稿 §1 で区別した。主稿にある証明は研究段階で、既約性一般や次の三問題すべてを解決したという主張はしない。

**並行課題 5**　[研究方針](research/PLAN.md)から[コニフォールド転移と Torelli モノドロミー](research/tasks/conifold.md)に進む。目標は $M_2$ の節点境界を小解消して、$M_1=S^3\times S^3$ 上に標準束自明で $\partial\bar\partial$ 補題を満たす構造を得ること。幅 245 の既知の端から幅 1 の端への接続は未構成である。全中心の一次変形次元が一で節点だけを許す球面上の族なら、指定した幅 245 の端と同じ消滅方向の幅 1 の端の共存には **59 個以上の特異値** が必要となる。一般の開いた底での接続はこの制限を受けない。

| 目的 | 再開先 |
| --- | --- |
| 弦理論との関係と一次文献を調べる | [弦理論と Reid の構想](research/string-theory.md)・[主稿 §1.1](papers/reids-fantasy.tex) |
| 普遍的な B 模型の周期錐を定義し、鏡での交換を判定する | [別稿](papers/period-cones.tex) の命題2.3・定理3.1・定義4.4。局所の縮約と線形な交換には証明がある。正則項までの復元には追加条件を課し、大域的な交換は未解決 |
| 節点境界を小解消して $M_1$ に移る | [課題 5 の方針・ノート](research/tasks/conifold.md)・[主稿 §8](papers/sections/primitive-boundary.tex) |
| $M_1$ を平滑化で得るときの障害を調べる | [ノート §5](research/NOTES.md#積を平滑化として得る方向)・[主稿 §7](papers/sections/rigid.tex) |
| $M_2$ の変形成分を区別する | [ノート §4](research/NOTES.md#同じ成分の三つのモデルを一周で入れ替える)・[主稿 §6](papers/sections/period.tex) |
| 固定した $N$ で共通の既約族を作る | [曲線の交換による五型の共通族](papers/curve-exchange.tex)・[直接比較の下限](papers/sections/common-ci.tex) |
| 数値を検算し論文を組版する | [再現手順とコード別の検証範囲](#再現) |

## 三つの問題を結ぶ方針

A の共通収縮先、B の周期と変形成分、C の存在問題を同じリポジトリで研究する。複数の問題で使える定理と具体例を優先する。§5 では97節点の全小解消を分類し、§8 では節点境界からの逆定理と部分小解消の平滑化判定を得た。M₁ 上で ∂∂̄ 補題も満たす構造の存在と固定 N の既約性は未解決。定理 5.44・8.10・8.17 の証明とそれらに必要な整数計算は独立に点検した。新しい一般化には原稿中の証明があり、外部査読・形式検証・新規性の確定は未了。

## 関連研究の正本

- [s3xs3](https://github.com/uedakazushi/s3xs3) で $M_1$ 上の[正則体積形式の構成と変形](https://github.com/uedakazushi/s3xs3/blob/main/papers/s3xs3.tex)、[分類・接触形式・Reeb 流](https://github.com/uedakazushi/s3xs3/blob/main/papers/classification.tex)、[位相的 Brauer 群](https://github.com/uedakazushi/s3xs3/blob/main/papers/brauer-index.tex)を扱う。既知の代数次元一の構造には有効因子があるため、問題 C の $\partial\bar\partial$ 条件が残る。主稿 §8 の小解消の制約には分類論文の定理 9.22・9.28 が関わり、系 10.7 はその一般形を与える。
- [algebraic-specialization](https://github.com/uedakazushi/algebraic-specialization) で[一般の固有平坦族の代数次元と Moishezon 性の特殊化](https://github.com/uedakazushi/algebraic-specialization/blob/main/papers/algebraic-specialization.tex)を扱う。節点境界での次元差の計算と直接証明は本リポジトリの[定理 8.20・系 8.21](papers/sections/effective-limit.tex)にある。

## M₂ の境界から M₁ を構成する

[主稿 §8](papers/sections/primitive-boundary.tex) では $M_2$ 上の標準束自明な ∂∂̄ 構造の退化で、特異な中心 $Z$ が正規、双対化層自明の場合を扱う。$Z$ の解消として $S^3\times S^3$ 上の標準束自明な ∂∂̄ 構造が得られる必要十分条件は、特異点が通常二重点一つ、消滅球面が整数上原始的、かつ $\dim\operatorname{Ext}^1_Z(\Omega_Z^1,\mathcal O_Z)=1$ であること。**この中心の存在は未解決**。逆向きには一本の $(-1,-1)$ 曲線を含む解がこの境界を与える。

解消に標準束の自明性を課して ∂∂̄ 補題を外すと、上の三条件のうち最初の二つが必要十分である。この場合にも解消の代数次元は零に限る。[分類論文の系 10.7](https://github.com/uedakazushi/s3xs3/blob/main/papers/classification.tex) では $b_2=0$、標準束自明で、代数次元が正または零点のない正則場をもつなら、反射的標準層の冪が自明な正規モデルの一意性を示した。ファイバーの被約性・正規交叉性は不要。

- 定理 8.1–系 8.6　節点境界では分岐を除いた幅が一であることが最初の二条件に同値。ここでは平滑化の三次の偏極が自動的に従い、無標識の周期からこの幅を復元できる。定理 6.89 の22本は幅が少なくとも26で、元の端のままでは使えない。
- 命題 8.7–8.9　$M_3$ の二節点の交叉を使う経路も調べた。27直線の原点では全節点が戻るが、消滅球面を共通の道で運び、別の場所で二つだけ残す場合の格子条件を満たす組は351組中9組。大域一次変形次元二の下で、さらに局所変形への接写像の階数二が必要で、三次の偏極があればこれは自動的。解析的な交叉は未構成。[再開先](research/PLAN.md)・[整数検算](scripts/elliptic.py)。
- [定理 8.10–系 8.14](papers/sections/maximal-boundary.tex)　$M_b$ の節点境界で、一本の平滑化の三次がカップ積で偏極されれば、大域一次変形次元が $b-1$ であることと小解消の ∂∂̄ 補題が同値。全小解消の偏極、節点パラメータへの接写像の階数、二次整数ホモロジーを決定した。節点数 $r$ と消滅球面の階数が一致し、格子が原始的なら $M_{b-r}$ を得る。さらに $b_1(X_t)=0$、$b_3(X_t)=2b$ で第二 Betti 数が任意の場合、同じ最小次元条件から三次の純性と偏極を得る。全次数の ∂∂̄ 補題には $H^1(Z,\mathcal O_Z)=0$ が必要十分。
- [定理 8.15–命題 8.18](papers/sections/maximal-boundary.tex)　部分小解消の半普遍底を決定した。27節点のどの二つを小解消しても残る25節点の空間は剛であり、平滑化できない。行16,23ではさらに $H_2=0,\ b_3=2$ である。一つの射影的小解消から任意の有限巡回群を $H_2$ とする剛な25節点空間を構成した。群ごとに同一のホモトピー型で位相型が無限個ある。偏極を仮定しない場合、接写像の階数の落ち幅は $\operatorname{rk}d_1^{1,1}$ であり、その偶奇は未決定。
- [定理 8.19](papers/sections/maximal-boundary.tex)　部分小解消の平滑化判定に $H^1(\mathcal O_Z)$ の消滅は不要。全次数での ∂∂̄ 補題の成否は対称行列の行列式で判定する。
- [定理 8.20・系 8.21](papers/sections/effective-limit.tex)　一般点で $b_1=2h^{0,1}$ なら、非常に一般の代数次元が最小。滑らかな族のほか、正規な中心の孤立特異点で Milnor ファイバーの二次までの簡約有理コホモロジーが消える次元3以上の平滑化を扱う。非可算個の Moishezon ファイバーから中心の Moishezon 性を得る。特に孤立完全交叉で穿孔上滑らかな場合を含む。節点の大域一次変形次元の超過分を、構造層への余核次元と例外曲線への制限の核上の第一微分の階数の和として決定した。三次元の節点境界の設定で穿孔円板上に一つでも Kähler ファイバーがあれば、定理 8.10 の偏極と最小次元を仮定せずに中心と小解消の Moishezon 性を得る。
- [定理 8.22](papers/sections/torsion-smoothing.tex)　26節点の単連結な平滑化で $H_2=\mathbb Z/m$、$b_3=4$。幅1600で全正偶数、2327で全正奇数の $m$ を実現する。各 $(m,u)$ で平滑化の微分同相型と幅を固定しても中心の位相型が無限個ある。
- [命題 8.23–8.24](papers/sections/transported-periods.tex)　原始方向を運ぶとき幅は外部周期の $2\pi i f''(0)$。幅245から一へ移るには別の枝が要る。$f$ が代数関数なら全ての節点型の端の消滅方向が一致し、幅の種類数は次数以下。
- [定理 8.25・系 8.26–8.27](papers/sections/transported-periods.tex)　実際の正則部分の任意の有限ジェットを保ち、候補九組全てを別々の点で再交叉させる偏極付き整 Hodge 構造の変動を構成した。第26行には幅245と幅一の八点が共存する。幾何的な中心の構成、元の周期の芽全体の解析接続は未解決。[次の検査と証明の範囲](research/tasks/conifold.md#幅245の軸からの解析接続)。
- [定理 8.28–8.33](papers/sections/transport-monodromy.tex)　実際の幅245の族で八本のフロップを選び、同一周期で円周上の全空間が有限被覆を許しても互いに微分同相にならない123例を得た。第二 Chern 類の剰余が単元の例では、同じ消滅方向で幅一に至るには無限位数の Torelli モノドロミーが必要。穴あき球面で全端が階数一の節点型なら少なくとも九端が必要で、九端をもち二端を単純弧で結べるなら他の幅の一つは41の倍数。
- [命題 8.34–系 8.37](papers/sections/angular-continuation.tex)　相対三鎖の周回のずれは位数35。軸の絶対・相対周期を全次数で保つ抽象的な持ち上げと、二変数の芽そのものを運ぶ場合を分けた。後者の二直線型を外部周期の Hessian と経路積分で判定する。いずれも実際の芽の解析接続の存在は仮定する。
- [定理 8.38–系 8.40](papers/sections/nodal-chern.tex)　コンパクトな底の全端が節点境界で全空間が滑らかな場合、構造層の第二高次直像の長さを含めて節点数を決定し、第二 Chern 類の局所寄与の和を抑えた。全端での $e=1$ は全端での正則一形式の消滅に同値。横断族の局所的な底変換には重み付きの式を使う。指定した $w=52$ の端を含む球面上の族では、九端なら長さ 25 以上、総節点数 635 以上、別の小解消上に非閉な正則一形式が必要。全端で $e=1$ なら特異値 58 個以上、重み付き節点数 610 以上となり、同方向で幅一の端があれば 59 個以上を要する。一本ずつのフロップで同じ周期を保っても局所寄与は四次で増える。証明の範囲と原資料は[課題ノート](research/tasks/conifold.md#コンパクトな底と第二-chern-類)を参照。

## M₂ のモジュライと連結性

$M_2=\#_2(S^3\times S^3)$ 上の標準束自明な ∂∂̄ 構造を双正則同型で割る。全同型類を覆う族と同型判定、貼り合わせと成分を決定するのが目標。三次の偏極をもつ部分の明示例から始める。これまでの十三の退化における周期による同型判定は、指定した小解消の範囲で成り立つ。

### 同じ滑らかな変形成分での周期の重複

- **[定理 6.94・系 6.97](papers/sections/cyclic.tex)**　幅245の平滑化で、同じ周期をもち、互いに双有理型同値で双正則同型でない三つのモデルを一つの滑らかな族で結んだ。各点で半普遍な穿孔円板上で $z=s^3$ と書け、通常の周期を一周すると三枚が巡回する。これを一価な曲線のフロップと組み合わせ、同一周期上にそのような三つ組をいくらでも多く作れる。異なる三つ組の間の変形同値は未決定。
- [補題 6.95](papers/sections/cubic-obstruction.tex)　節点を通る次数十一の切断は中心の中で二次まで動き、三次で初めて障害をもつ。全空間での Douady 円板から平滑化の底への射が三次で分岐する。三本を順に結ぶ三鎖の和は消滅球面一つを表し、消滅周期の係数が ±2 なので精密第二 Chern 類の芽が三つに分かれる。命題 6.98 は同様の分岐次数 $e\ge3$ と節点の係数 $m_R$ に対し、同じ変形成分内で $e/\gcd(e,4|m_R|)$ 個以上を区別する。この方法で実現したのは $e=3$。
- [定理 6.101・系 6.102](papers/sections/finite-orders.tex)　偏極を仮定せず、任意の $X\in\mathcal M_2$ で有限位数の自己同型は正則三形式を保つ。三次に自明に作用する非自明な有限位数の元の固定集合は一本の滑らかな種数二曲線。自己同型群の有限性は仮定も結論もしていない。

### 無限個の退化と同じ周期上のモデル

- [定理 6.76・命題 6.77](papers/sections/elliptic-pencil.tex)　Schoen の五次の同じ射影的小解消の中に有理楕円曲面を作る。切断一本を替え、幅 $704n^4+52n^3+56n^2+12n+11$ の無限列を得た。各円板を個別に縮めると、非交和の全点を無標識の周期で区別できる。別の列を挟むと、隣り合う二つを各々一本の収縮を介して一般ファイバーが $M_3$ の二次元族に置ける。
- [定理 6.78](papers/sections/elliptic-flops.tex)　幅245の一つの退化で、同じ三次の偏極付き整 Hodge 構造をもつ双有理型モデルの同型類数が退化点に近づくにつれて無限大に向かう。切断を一本ずつフロップし、精密第二 Chern 類の芽を相対周期の一次係数で区別した。任意の有限個について共通の穿孔円板をとれる。固定した一点での無限性は未決定。
- [定理 6.79・系 6.80](papers/sections/infinite-ends.tex)　通常の周期曲線の芽への写像は、零次と一次の有理ホモロジーの直和で、像も核も無限次元になる。特に $b_0(\mathcal M_2)+b_1(\mathcal M_2)=\infty$。偏極部分の成分が有限個なら、ある一成分の基本群は可算無限階数の自由群を分裂商にもつ。偏極部分は、その中に全ファイバーをもつ滑らかな準射影底上の滑らかな固有正則族を有限個集めても覆えない。有限型代数曲線上の非定数な偏極付き整 Hodge 構造の変動と通常の周期像の一つの枝を共有すれば非連結となる。そのような枝の存在、成分数と解析的な貼り合わせは未解決。
- [定理 6.81–系 6.87](papers/sections/simultaneous.tex)　同じ幅245の族 $X_z$ で、最初の $m$ 本の切断を $0<|z|<e^{-Cm}$ で互いに交わらないように変形した。そのうち $k\ge m-O(\log m)$ 本で、フロップの $2^k$ 通り、節点への収縮も許すと $3^k$ 通りすべてを曲線の指定なしに区別できる。同じ周期をもつ滑らかな双有理型モデルはある $\alpha>0$ に対して少なくとも $|z|^{-\alpha}$ 個。無限個の番号を一度選んで全ての有限部分集合を芽として区別できる。半径は最大番号に依存する。
- [定理 6.88](papers/sections/higher-flops.tex)　任意の $b\ge2$ で、出発点の連結成分を一つ固定できる。任意の $k$ について、その成分内のある開集合の各点から、同じ偏極付き三次の整変動をもつ $2^k$ 個の相異なるモデルが得られる。フロップ後にどの成分に入るかは未決定。
- [定理 6.89・系 6.90](papers/sections/elliptic-star.tex)　$X_z$ を共有する互いに異なる無限個の二次元変形を構成した。一般ファイバーは $M_3$ で、各々の27判別直線のうち22本で残る節点の小解消が $M_2$ となる。共有する一本以外の21本は別の変形のものも含めすべて幅が異なる。
- [定理 6.91](papers/sections/local-radius.tex)　曲面の近くにとどまる切断 $E_n$ の延長半径は指数の上下界をもつ。無限本が共通の円板まで延びるなら、各々は退化点の指数的近くで曲面から離れた固定のコンパクト集合に達する。これより先の延長の可否が残る。
- [定理 6.99・補題 6.100](papers/sections/independent.tex)　別の八点による幅245の族では、無限列から高々三つの番号を除くと相対周期の芽は整数絶対周期を法として整係数で独立。最初の $m$ 本のうち $m-4$ 本以上の全選択を区別できる。可算集合の外では個々のファイバーで体積形式に対する曲線の相対周期の像の階数が少なくとも $c\log(1/|z|)$。
- [検証と次の課題](research/NOTES.md)　主稿に証明を記載。次数十一の切断と一次変形を円分体、二次の持ち上げと三次障害の非消滅を整数の剰余で検証。別の八点の乗法座標と、元の曲面の四つの可約ファイバーでの平行移動を検算した。新規性は未確定。外部査読・形式検証は未実施。

### 有限個の節点での同型判定

- **曲線を指定した対の分類**　[定理 6.41](papers/sections/wang.tex) で、幅 155,825 の例で残る101節点について、小解消と例外集合の対を決定した。曲線の番号も収縮写像も忘れて $2^{101}$ 通りの選択が全て異なる。命題 6.42 で残る101本のどれも、座標超平面内の直線から来る別の304本へ移せないことを示した。例外集合を忘れると異なる選択が同型になるかは未解決。
- **例外集合を忘れた分類**　[定理 6.56](papers/sections/negative.tex) で、上の全選択間の双正則同型は自己同型も含め三次ホモロジーに恒等的に作用することを示した。[定理 6.69](papers/sections/support.tex) により、異なる選択の同型は少なくとも16本の指定曲線を指定外に移す。[定理 6.65](papers/sections/overlap.tex) により少なくとも 56,549,620,857,443,358,284 通りは他のどの選択とも同型にならない。
- **同一周期上の双正則同型類**　[定理 6.70](papers/sections/fibres.tex) は同じ穿孔円板の各点で少なくとも 46,312,162,643,661,328,128,379 個を区別する。平滑化の台の係数を加えて部分和を数え、この補助情報を忘れる際の重複度を十次元格子上の候補の差が作るグラフから高々18と評価した。各点で双有理型同値であり、同じ偏極付き整 Hodge 構造の変動をもつ。
- **一次係数の決定**　[精密第二 Chern 類](papers/sections/flop-class.tex) と [相対周期](papers/sections/firstjet.tex) の比較に使う実対称形式を、係数和と内積が零の範囲で求めた。[命題 6.50](papers/sections/logarithms.tex) の二次曲面の閉路、[定理 6.51・補題 6.52](papers/sections/finite-part.tex) の Clebsch 三次曲面上の有理関数と局所積分で、二直線に由来する定数は $\gamma=\log 5-\frac45\log((1+\sqrt5)/2)$ と決まる。[命題 6.54](papers/sections/phase.tex) で実部の整数条件も使う。一方、12か所が異なる $2^{89}$ 組で精密類の差が整数絶対周期を法として複素一次項まで消える。
- **二次係数による判別**　[定理 6.58・補題 6.59–6.60](papers/sections/second-jet.tex) はこの $2^{89}$ 組それぞれで二つの多様体が同型でないことを示す。台が交わらない湯川結合の極限をブローアップ上の三重積で表し、3での整性を証明した。直線係数が27の倍数であるため、五次式の Jacobian 環の積と節点の Hessian から非消滅が判定できる。定理 6.61 はこの合同式を線形に拡張し、一次までの16条件を含め、少なくとも20本の独立な有理線形条件を与える。
- **台が重なる二次係数**　[命題 6.62–定理 6.64](papers/sections/overlap.tex) は体積形式の尺度を補正した正則三次形式が関係格子全体で $\mathbb Z_{(3)}[\zeta_5]$ に値をとることを示す。一次の16条件と正則二次係数を合わせた写像の有理階数はちょうど20。[二直線の相対周期](papers/sections/mixed.tex) を使い、全ての差で27を法とする二次係数、直線係数が零なら729を法とする値を一次の16条件の下で求めた。次元78の部分空間では二次係数の厳密値を決定し、一般の場合に残る混合項を七方向に絞った。[命題 6.68](papers/sections/support.tex) では一周・定数項と一次の16条件の下で、平滑化の台に係数が現れる差の最小長は27、二直線に係数が現れる最小長は31と決まる。
- **一次の実部と短い差**　[命題 6.66・系 6.67](papers/sections/circulation.tex) は平滑化の台を避ける全関係で、複素一次項までの一致を判定する。二次曲面の閉路から得られる境界格子の指数は25で、虚部の消滅後に実部の整数条件がさらに指数5の部分格子を切り出す。[系の一般形](papers/sections/phase-full.tex) で二直線と重なる場合も含めて全ての符号差を複素一次項まで判定した。台にかかる長さ27と二直線にかかる長さ31の最短例は一次まで一致し、二次で区別できる。七元部分和で残る四対のうち三対は Abel–Jacobi 条件、最後の一対はこの実部の条件で排除できる。
- **中心での有理同値**　[命題 6.71](papers/sections/coordinate-lines.tex) で、375本の座標直線と125本の符号付き例外曲線の零ホモローグな結合のうち、例外係数和零のものの Chow 群での像を $E_\tau[5]$ と同定する。幅 26, 32, 2198 の三関係は整数係数で有理同値に零となる。
- **有限配置から得る位相の下界**　[命題 6.29–定理 6.31](papers/sections/ends.tex) と [命題 6.72–系 6.74](papers/sections/hausdorff.tex) では、倉西円板から位相を定めた同型類空間の分離的な解析空間への普遍写像を構成した。この有限配置だけでも奇数幅17,221通りを用いて $b_0+b_1\ge 46\,312\,162\,643\,667\,111\,072\,320$ を得た。連結なら基本群は階数 46,312,162,643,667,111,072,319 の自由群を分裂商にもつ。連結性と全同型類の網羅は未解決。[命題 6.34・系 6.35](papers/sections/packing.tex) は指定した十三の端を含む有限型の周期曲線の種数を制約する。
- **検証と次の課題**　原稿に証明を記載し、下記の整数計算と周期区間を検算した研究段階。外部査読は未実施で新規性は未確定。[研究ノート §4](research/NOTES.md) に例外集合を忘れた後の同型問題と、十一の退化に共通する周期の補間式を整理した。

## 共通の既約族に関する成果

**五型を固定した位相で結ぶ**　[独立稿の定理 1.1・系 1.2](papers/curve-exchange.tex) は、各 $103\le N\le401$ で射影空間内の Calabi–Yau 完全交叉三次元多様体の全五型を一つの既約解析族に入れる。$N=103$ では $(5),(2,4),(3,3),(2,2,3),(2,2,2,2)$ から順に 2, 14, 30, 30, 38 本の直線を収縮する。各型の方程式空間のある Zariski 開稠密集合の全点と、条件を満たす全配置を扱う。底は滑らかな $N-1$ 次元で各点で半普遍。滑らかな入力の比較では全ての滑らかなファイバーが $M_N$ で $\partial\bar\partial$ 補題と三次の偏極を保つ。正則部分の単連結性と配置条件を満たす正規 canonical な特異入力まで含めると、滑らかな部分の $E_1$ 退化と真の閉実解析部分集合の外での $\partial\bar\partial$ 補題が結論となる。

**下限を下げる仕組み**　[主稿定理 5.30](papers/sections/common-ci.tex) の同時収縮に対し、[独立稿の定理 2.1・命題 4.1・補題 5.1](papers/curve-exchange.tex) は二つの射影の例外直線を交わらせ、二次数 $(1,1)$ の補助曲線を一本保って収縮対象を順次交換する。鎖の外の曲線が二次ホモロジーを張る場合の周期の評価を伴う。$103$ は滑らかな五次から互いに交わらない $(-1,-1)$ 曲線を収縮して平滑化する方法で最小。任意の双有理型モデルでの最小性、特殊な全入力、モジュライ全体の既約性は未解決。原稿中の証明と[検算](scripts/curve_exchange.py)の段階で、外部査読・形式検証・新規性の確定は未了。

**直接比較の最小値と交わり**　[定理 5.35・系 5.36–5.37](papers/sections/common-ci.tex) では、五次と二次・四次完全交叉から同一空間を互いに交わらない $(-1,-1)$ 曲線の収縮で得るときの最小値が $142$ となる。例では $141$ 次元の一つの半普遍底の中で $101$ 次元と $89$ 次元の部分芽が $49$ 次元に沿って横断的に交わる。ほかの三型に対する下限の達成は未確認。

**最小例の再構成**　[定理 5.38・系 5.39](papers/sections/ci-reconstruction.tex) は定理 5.35 の最小例をすべて交代行列と三つの双一次式から再構成する。二偏極を保つ同型の判定、グラフの変形の局所完全性、全例での横断性を示した。特異点が曲線をなす場合も含む。[命題 5.40–5.41](papers/sections/rank-five.tex) により二次超曲面の階数は 6, 5, 4 がすべて実現する。階数4では滑らかなグラフは存在せず、一般の表示から三節点のグラフを得る。[定理 5.42](papers/sections/rank-five.tex) でその判別式は三直線と47次元の芽との積になり、八つの小解消のうち射影的なものは二つ。共通収縮先の97節点には $2^{97}$ 通りの小解消がある。例外曲線上の正値性を満たす24通りのうちちょうど13通りが射影的で、残りの全ては非 Kähler。[系 5.43](papers/sections/rank-five.tex) によりこの13個は Hodge 数 $(3,47)$ が共通で、整数係数の次数付きコホモロジー環が互いに異なる。

**全小解消の分類**　[定理 5.44](papers/sections/resolution-types.tex) は非 Kähler の場合を含む。一般の双一次式を固定すると、$2^{97}$ 個の小解消は双正則同型を除いてもすべて異なり、各自己同型群は自明。六組ごとの反転本数が一致することと滑らかな変形同値、微分同相、位相同型が同値で、349,648 型に分かれる。三重積と第一 Pontryagin 類の整数同値の排除と安定化群の決定に有限計算を用いた。定理 5.45 で整数係数次数付き環とホモトピー型はともに349,644型と決定した。四対だけが合流する。系 5.46 では部分小解消の局所自明な変形型が6,071,418,990個となり、一般係数で全 $3^{97}$ 通りを双正則同型まで区別した。

**一般の変形理論**　[定理 5.24](papers/sections/lci.tex) は、正規で高々 canonical な射影的局所完全交叉三次元多様体で、双対化層自明、$H^1(\mathcal O)=0$、$H^1(\Omega^1)$ が直線束の第一 Chern 類で張られる場合を扱う。特異曲線があっても、正則部分の交わらない $(-1,-1)$ 曲線の収縮先の半普遍底は滑らかで、消滅周期は次数行列の核への沈め込みになる。各部分小解消の変形底も同時に決まる。曲線による全方向の生成や元の空間の平滑化は仮定しない。[命題 5.18](papers/sections/regular-open.tex) は固有平坦な解析族の正規連結な中心で、特異集合の余次元が $q\ge2$ 以上なら、正則部分の間で中心から近くへ $\pi_j$ を $j<q-1$ で同型、$j=q-1$ で全射にする写像を与える。

**型ごとの比較**　[系 5.25](papers/sections/lci.tex) と[定理 5.26–5.29](papers/sections/ci-lines.tex) では、各型の中で特異直線をもつ具体例と一般の完全交叉を比較した。各型別なら $103\le N\le501$ を選べる。別に $\mathbb P^1\times\mathbb P^3$ の二重次数 $(2,4)$ で二つの独立な周期関係を実現した。証明の点検範囲と文献比較は[ノート §6A](research/NOTES.md)。外部査読は未実施で、新規性は未確定。

**五次とトーリック超曲面**　[定理 5.17](papers/sections/mirror-family.tex) と[定理 5.20・系 5.21](papers/sections/toric.tex) で、五次単体に含まれる反射的多面体のうち、鏡を取る操作で閉じた59区間を扱う。各トーリック超曲面の方程式空間のある Zariski 開稠密集合の全入力について、滑らかな射影的解消と双有理型同値なモデルを、下の十八型とともに一つの既約解析族に入れる。底は滑らかな102次元で、族は全点で半普遍。滑らかなファイバーは $M_{103}$ で標準束が自明、Frölicher スペクトル系列は $E_1$ で退化し、滑らかな部分の真の閉実解析部分集合の外で ∂∂̄ 補題が成り立つ。全域での ∂∂̄ 補題と偏極は未確認。

- **大域族**　格子同型を除いて少なくとも33,058,031個の多面体。入力の順序付き Hodge 数の組は少なくとも2,835通りで、異なる組の入力は双有理でない。2,816通りには一般点で局所変形を尽くす代表があり、2,795通りでは鏡の側も同時に尽くせる。多面体数を変形型の個数とはみなさない。
- **一つの半普遍芽**　[指数行列と二直線の証明書](scripts/toric-seeds.txt) の第9行だけで、同じ収縮先の任意の小さい半普遍近傍に2,562通りが現れる。この主張での入力は各係数空間の非空な解析的開集合に属する。対応は双有理モデルを介し、滑らかな解消自体を同じ族の滑らかなファイバーとするものではない。

**先行研究と差が出る箇所**　[主稿 §1](papers/reids-fantasy.tex)・[ノート §6A](research/NOTES.md) で比較した。五次の共通係数空間への特殊化は既知で、各区間で一つの101次元の芽に全入力型の双有理モデルが現れることも直ちに従う。本稿で問題とするのは、特異曲線を許す五次で二直線を収縮し、正則部分の単連結性を全点で保ちつつ、一般ファイバーを $M_{103}$ にすること。単なる型数や芽の個数に新規性は求めない。

**孤立特異点の限界**　[命題 5.22–5.23](papers/sections/toric.tex) で、五次単項式の台から特異集合の有限性を判定した。第4区間ではすべての鏡対に対して両側の一般の五次モデルの特異集合が有限。第9区間ではすべての鏡対で少なくとも一方の線形系の全メンバーが曲線に沿って特異となる。後者の2,562組のうち1,467組では、第9区間内に特異集合が有限な代表がない。いずれも指定した五次モデルに関する結論で、他の双有理モデルを排除しない。

**節点に限った場合**　[定理 5.14](papers/sections/nodal-quintics.tex) は、滑らかな五次、[行列式五次の小解消十四型](papers/sections/determinants.tex)、[複数の平面を含む五次の小解消三型](papers/sections/planes.tex) の計十八の射影変形型から、各方程式空間の Zariski 開稠密集合の全入力を、双有理型同値を介して一つの既約解析族に入れる。底は滑らかな 102 次元で、節点のあるファイバーも含めて全点で半普遍。滑らかなファイバーは $M_{103}$ で標準束が自明であり、∂∂̄ 補題と三次の偏極を満たす。十八型で Betti 数の組は十二通り。特殊メンバー全体への適用は未解決。

[定理 5.10・命題 5.11](papers/sections/arrangement.tex) で消滅周期の指定成分を零にし、対応する節点を同時小解消して部分収縮の半普遍変形を得る。任意の部分集合での比較と偏極の一様評価を証明した。この部分と各型の二直線の存在、[定理 5.8 の貼り合わせ](papers/sections/degrees.tex) で十八型の比較ができる。

**五次とその鏡**　鏡を特異五次で表すこと、単項式写像、滑らかな五次の二直線の収縮後の変形には先行研究がある。標準の商の正則部分では有理曲線の次数が 5 の倍数になり、鏡に双有理な五次に特異点が節点しかない場合は stringy Euler 数の上界に反する。[命題 5.15](papers/sections/mirror-model.tex) は、正則部分が単連結で、一般のパラメータで交わらない二本の剛な直線をそこにもつ鏡の五次モデルを与える。[命題 5.16・定理 5.17](papers/sections/mirror-family.tex) では、二直線の収縮先の 102 次元の半普遍底に、五次に対応する 101 次元の超曲面とその中の鏡の曲線を得る。[命題 5.18・補題 5.19](papers/sections/regular-open.tex) によって正則部分の単連結性と canonical 性を近くの全ファイバーに移せる。滑らかな五次と解消済みの鏡自身は第二 Betti 数が異なり、一つの既約な固有平坦族の滑らかなファイバーにはなれない。

## A・B の基礎結果と C の平滑化障害

- **A　五次超曲面から共通の既約族へ**　[§3](papers/sections/chain.tex)・[§4](papers/sections/bridge.tex)・[定理 4.8](papers/sections/polar.tex)・[§5](papers/sections/degrees.tex)。滑らかな五次三次元超曲面上の交わらない二本の $(-1,-1)$ 曲線の次数を $a\le b$ とする。五次式の対への制限が全射なら $a+b\le24$ で、可能な 144 組すべてを実現した。二曲線の収縮の小平滑化の変形型は $\gcd(a,b)$ で分類される。$a\le6,\ b\le11$、$a=7,\ b\le10$、$a=8,\ b\le9$ の計 57 組では、全射を仮定せず任意のこのような配置を扱える。[次数 (8,9)](papers/sections/nine.tex) では両方向の線形関係を用いる。[命題 5.9](papers/sections/eleven.tex) は (7,11) でも制限の余核次元が五以下の配置を扱う。
- **B　$M_2$ の境界の基礎結果**　[周期の正規形](papers/sections/period.tex)・[幾何的な三例](papers/sections/examples.tex)。一関係をもつ退化を調べ、Schoen の同一の射影的小解消から幅 26, 32, 2198 の三つの境界を得た。楕円曲線と Abel–Jacobi 像は共通。[定理 6.12–6.14](papers/sections/rankglobal.tex) では三つの境界の十分近くで、双正則同型と偏極付き整 Hodge 同型は同値であり、同じ円板の $z$ と $\pm z$ に限る。さらに [系 6.17・命題 6.18](papers/sections/fourpoints.tex) では、すべての境界が §6 の $q=z^2$ 型なら、幅 2198 の端を含む有理曲線には少なくとも五つの欠損点が必要となる。[定理 6.19](papers/sections/five.tex) により三例を含む五点の場合、モノドロミー表現は忠実でなく、中央の Higgs 写像の零点は重複度込みで二つとなる。[命題 6.20・系 6.21](papers/sections/five.tex) では幅 2198 の端を頂点とする分割の五辺のうち、少なくとも一辺で消滅方向の直交が起こることを示した。共通辺だけで直交するなら、その二方向は Lagrange 平面を張る。[定理 6.22–系 6.24](papers/sections/normalization.tex) では、三例の芽を含む五点の場合、底が無標識の周期像の正規化となり、一つの芽を共有する五点での延長が同型を除いて一意になる。[補題 6.25–定理 6.27](papers/sections/nested.tex) では、一般ファイバーが $M_3$ の族の判別式 14 直線のうち 11 本で一節点を小解消し、異なる幅の $M_2$ の退化を得た。追加十例では局所的な無標識周期が単射で、元の三例と合わせ十三例を双有理型同値まで分離する。$35\le N\le103$ では十三例を $N-2$ 本ずつの収縮を介して一つの既約族に収容できる。五点での実現も元の三例の滑らかな変形同値も未解決。
- **C　$S^3\times S^3$ 上の標準束自明な ∂∂̄ 構造**　[§7](papers/sections/rigid.tex)・[解消上の障害](papers/sections/obstruction.tex)。特異な正規 canonical で双対化層自明な中心からの平滑化なら、任意の解消で非零の de Rham 完全な正則二形式が生じる。Frölicher スペクトル系列が $E_1$ 退化する解消や pluriclosed 計量をもつ解消は許されない。[定理 7.11–7.12](papers/sections/rigidmore.tex) は特異曲線の横断 ADE 格子から第三 Betti 数を評価し、特異集合の各連結成分に全正則ベクトル場の共通零点が必要なことを示す。[定理 7.14・命題 7.16](papers/sections/badpoints.tex) と [定理 7.17・系 7.18](papers/sections/plane.tex) では横断型が変わる点にも拡張した。例えば特異集合の一次元連結成分に沿って局所直積の破れる点が有限個で、各点で $xy=f(z,w)$、その被約平面曲線が正規交叉でない点では全空間が滑らかなら、$b_3\ge4$ となる。[定理 7.19–7.23](papers/sections/genuszero.tex) では全空間が特異な場合を調べた。特に $xy=z^2(z-w^k)^s$、$s=1,2$、$k\ge2$ の一点だけで $b_3\ge4$ を得る。[定理 7.25・系 7.26](papers/sections/powers.tex) では $xy=g^n$ で根が各段階で一様に等分されるときの局所種数を求めた。被約な $g=0$ が特異なら通常二重点も含めて同じ障害を得る。等分されない場合の十分条件と限界は命題 7.27・例 7.28 とその直後を参照。[定理 7.29](papers/sections/triple.tex) は $xy=z^3(z-w^k)$ の $2\le k\le4$ を分裂指数によらず排除する（[三次接触](papers/sections/triple-scale.tex)・[四次接触](papers/sections/triple-four.tex)）。[定理 7.30–7.32](papers/sections/horizontal.tex) では水平持ち上げの極と絶対三形式の二乗可積分性を比較し、横断周期初項の有理型延長と第三 Betti 数二での完全性を示した。水平持ち上げが単純極なら全特異曲線の正規化は有理となる。系 7.33 でこのとき各連結成分の最小指数の枝の極は $xy=f$ 型には来ない。定理 7.19 の複合 Du Val 型への拡張により、最小指数が一以下ならその極は複合 Du Val 型でもない。存在問題は残る。

**A の既約性への帰結**　A の定理 5.8 は、最大公約数を固定して上の条件を満たす全収縮先を同時に含む固有平坦族を構成する。互いに素な 90 組には当初の二直線と直線・二次曲線が含まれ、幅は全部で 78 種類ある。滑らかなファイバーはすべて $M_{103}$ で、標準束の自明性、∂∂̄ 補題、三次の偏極を保つ。底は 102 次元の Hausdorff な既約複素多様体であり、節点のあるファイバーも含め全点で半普遍である。異なる底点が同型なファイバーをもつ可能性は残る。

## 再現

標準の TeX Live または MacTeX に LuaTeX-ja、原ノ味フォント、BibTeX、latexmk が必要。検算は Python 3 と NumPy 2.3.5、SymPy 1.14.0 で確認した。リポジトリ直下で実行する。

```sh
latexmk -norc -r "$PWD/.latexmkrc"
python3 scripts/period_cones.py
python3 scripts/check.py
python3 scripts/triple_scale.py
python3 scripts/chains.py
python3 scripts/incidence.py
python3 scripts/septic.py
python3 scripts/eight.py
python3 scripts/nine.py
python3 scripts/eleven.py
python3 scripts/quintics.py
python3 scripts/mirror.py
python3 scripts/ci_lines.py
python3 scripts/common_ci.py
python3 scripts/curve_exchange.py
python3 scripts/small_resolutions.py
python3 scripts/cubic_types.py
OPENBLAS_NUM_THREADS=1 python3 scripts/moduli.py
python3 scripts/periods.py
python3 scripts/elliptic.py
python3 scripts/specialization.py
python3 scripts/cubic.py
python3 scripts/cyclotomic_sections.py
python3 scripts/multipliers.py
python3 scripts/order.py
python3 scripts/ajflops.py
python3 scripts/conics.py
python3 scripts/firstjet.py
mkdir -p build
python3 scripts/clebsch.py
python3 scripts/logarithms.py --short-input build/short.txt
g++ -std=c++17 -O3 scripts/short.cpp -o build/short
build/short < build/short.txt
python3 scripts/phase.py
python3 scripts/negative.py
python3 scripts/yukawa.py
python3 scripts/mixed.py
python3 scripts/double_insertion.py
python3 scripts/phase_full.py
g++ -std=c++17 -O3 -march=native -fopenmp scripts/ternary.cpp -o build/ternary
OMP_NUM_THREADS=5 python3 scripts/overlap.py build/ternary build/sums.txt
g++ -std=c++17 -O3 scripts/support.cpp -o build/support
python3 scripts/support.py build/support
g++ -std=c++17 -O3 -march=native scripts/light.cpp -o build/light
OPENBLAS_NUM_THREADS=1 python3 scripts/fibres.py build/light
g++ -std=c++17 -O3 -march=native -fopenmp scripts/six.cpp -o build/six
OMP_NUM_THREADS=5 build/six < build/sums.txt
g++ -std=c++17 -O3 -march=native -fopenmp -DSEVEN scripts/six.cpp -o build/seven
OMP_NUM_THREADS=6 build/seven < build/sums.txt > build/hits.txt
python3 scripts/circulation.py build/hits.txt
python3 scripts/five.py
python3 scripts/toric.py > build/inverses.txt
g++ -std=c++17 -O3 -march=native -fopenmp scripts/intervals.cpp -o build/intervals
OMP_NUM_THREADS=7 build/intervals < build/inverses.txt
```

七元部分和は出力先の変更以外は上記の引数で実行する。六元は全1,267,339,920通りで重複なし、七元は全17,199,613,200通りで4件の重複がある。七元は数分以上を要し、スレッド数を減らすとメモリを節約できる。閉路の格子と指標のみの検算は `python3 scripts/circulation.py` でよい。

トーリックな列挙には符号なし128ビット整数を使える GCC / Clang が必要。GCC 14.2.0 で検算した。OpenMP がなければ `-fopenmp` を省ける。上の既定値ではメモリ数 GB を使う。第9行のみの全数検算は `build/intervals 9 9 0 < build/inverses.txt`。三引数は開始行・最終行・各行の上限で、0 は無制限。既定の上限は1–21行が各 $2^{24}$、22–59行が各 $2^{20}$。出力の `full` は全数、`prefix` は打ち切りを表す。各行で full または prefix の後の六列は、順序付き Hodge 数の組を、全体、多項式変形で尽くす側、両側で尽くす場合、一般の五次の特異集合が有限な側、両側で有限な場合、曲線に沿って特異な側で数えたもの。各列は該当する代表がある組の個数で、同じ組が複数列に現れる。第9行は `9 2528305 full 2562 2550 2523 1095 0 2520`、合計は `combined 179633819 2835 2816 2795 2036 1687 2761`、格子同型類の下界は `inequivalent >= 33058031`。

上記の latexmk コマンドは主稿と独立稿をすべて組版する。VS Code ではリポジトリをフォルダとして開き、LaTeX Workshop で各原稿を組版する。PDF と SyncTeX は `build/` に生成される。生成物は追跡しない。

| コード | 検算の範囲 |
| --- | --- |
| [triple_scale.py](scripts/triple_scale.py) | 定理 7.29 の四次接触。十個の係数のイデアルを有理数上で計算し、非零定数の消滅を検算。SymPy が必要 |
| [check.py](scripts/check.py) | 印付き判別式、接錐と Hessian、四次式の判別式、二例の幅、周期微分式、二を法とする二次形式の置換、四つの局所モノドロミーの法 8 での積、四点・五点での面積不等式と法 4 の指標、共通辺だけで直交するときの行列と交点数、§7 の四次式の恒等式と判別式の十四例、三重の枝の指数比 |
| [chains.py](scripts/chains.py) | 96 個の鎖の有限体上の階数条件と 144 組への到達。標数零への持ち上げと滑らかさは §5 の証明による |
| [incidence.py](scripts/incidence.py) | 系 5.2 の二次式の束、三次式による四次式の生成、次数 (7,9) の射影直線上の階数の下界 |
| [septic.py](scripts/septic.py) | (7,10) での七次式の生成と二元形式の一次・二次の関係を避ける射影部分空間。二を法とする係数行列の階数を計算 |
| [eight.py](scripts/eight.py) | (8,8) での線形関係と二次式の制限の余核。行列束の開条件と階数軌跡の余次元の検証 |
| [nine.py](scripts/nine.py) | (8,9) の双方向の階数評価。射影平面での全射性、階数二の点での一次変分、逆方向の核の指定 |
| [eleven.py](scripts/eleven.py) | (7,11) の平面切片の評価と一次変分、階数二の点の接錐と法方向、直線の一次近傍、外積写像と行列束 |
| [quintics.py](scripts/quintics.py) | 分解束の全候補と交点形式の判別式、平面を含む三型の節点数・Hodge 数を命題 5.12–5.13 の表と照合し、十八型で N=103 となることを確認 |
| [curve_exchange.py](scripts/curve_exchange.py) | [曲線の交換](papers/curve-exchange.tex) の命題 4.1 の二枝と和の一次変形の行列を有理数上で検算し、全 $103\le N\le401$ の本数を確認。標準ライブラリのみ。一般性、周期の評価、マッチングの存在は原稿の証明による |
| [period_cones.py](scripts/period_cones.py) | 別稿 §5。一般の五次の直線・二次曲線の最高 Chern 数と鏡五次の周期展開を別々に有理数で計算し、湯川結合の次数二までと逆変換を比較。Python 3.8 以上の標準ライブラリのみ |
| [mirror.py](scripts/mirror.py) | 命題 5.15 の指数行列式と座標境界、法 7 で二直線の非交差性・五次式の消滅・制限のヤコビ行列式。標数零への移行はエタール性による |
| [ci_lines.py](scripts/ci_lines.py) | 系 5.25–命題 5.28 の数値。Python 3.8 以上の標準ライブラリだけで Hilbert 級数・Grassmann 多様体とブローアップした旗多様体の積分を直接展開し、閉公式・本数・範囲を照合。局所長や一般性の証明は主稿による |
| [cubic_types.py](scripts/cubic_types.py) | 定理 5.45 の整数三重積の全同値。Python 3.8 以上、標準ライブラリと small_resolutions.py、最適化なし |
| [small_resolutions.py](scripts/small_resolutions.py) | 定理 5.44 の整数同値と安定化群。python3 scripts/small_resolutions.py をルートで実行。Python 3.8 以上、標準ライブラリ、最適化なし |
| [common_ci.py](scripts/common_ci.py) | 補題 5.32・5.33 の固定点和を二組の重みで有理数計算し、定理 5.35 と系 5.37 の整数条件を列挙。定理 5.42・系 5.43 の符号領域、法 17, 19 の零点数と有理基底変換六つの恒等式を検算。Python 3.8 以上、標準ライブラリ。assert を有効にする |
| [toric.py](scripts/toric.py)・[入力](scripts/toric-seeds.txt) | 59個の指数行列と境界の生成格子を整数上で、二直線の条件を有限体上で確認。下端での孤立性、命題 5.23 の三つの最大値を検算し、逆行列を出力 |
| [intervals.cpp](scripts/intervals.cpp) | 格子点の極を二度取って列挙、Hodge 数と補正項、格子不変量、特異集合の有限性を集計。系 5.21 と命題 5.22–5.23 |
| [elliptic.py](scripts/elliptic.py) | 補題 6.75–定理 6.78。八点の共面条件、二十面の関係、二つの幅多項式、幅245の対数係数とノルム、定理 6.89 の27直線・幅・モノドロミー指数、系 8.8・命題 8.9 の351小行列式と単元九組、定理 8.17 の基底交換、定理 8.22 の二切断の関係と幅、系 8.26 の512通りの符号と $n=60$ の分岐点の分離。定理 8.28–8.31 の二通りの交点計算と245剰余、相対三鎖の位数、系 8.37 の傾きと三次の和、系 8.40 の局所平方長・全256通りの範囲・フロップ後の四次式・下界。schoen.py を読み込む |
| [specialization.py](scripts/specialization.py) | 補題 6.82 の二つの交点、切断の乗法座標と公比を整数平方根と有理数で囲う。標準ライブラリのみ |
| [cubic.py](scripts/cubic.py)・[入力](scripts/cubic.txt) | 補題 6.95。次数十一の切断と一次変形、階数55と三次係数691（法991）。分解前の五次式にも直接代入する |
| [cyclotomic_sections.py](scripts/cyclotomic_sections.py) | 定理 6.99 の別の八点。共面条件・交点座標・単数の多項式を第十五円分体で検算 |
| [multipliers.py](scripts/multipliers.py) | ノート §4。四つの可約ファイバーでの乗数の対数行列を有理区間で検算。specialization.py を読み込む |
| [double_insertion.py](scripts/double_insertion.py) | [研究ノートの七方向の候補値](research/DOUBLE-INSERTION.md) とイデアルの積315通り。解析的な比較は未証明 |
| [schoen.py](scripts/schoen.py) | 主稿 §6 の三配置での整数小行列式、関係、幅。定理 6.26–6.27 の 27 本に対する直線の重複度と 11 通りの除去での全最大小行列式、第二の関係の三鎖係数、三配置の和集合、ノート §4 の補間行列式。moduli.py が読み込んで実行する |
| [moduli.py](scripts/moduli.py) | 定理 6.33 の単独例は有理数と整数で検算。二列交換 1,393,800 通り、相異なる幅 38,390 通り。奇数幅の各代表で逆行列の分子候補を整数行列積で認証し、101 本の関係式、剰余の全到達、定理 6.38 の整数部分和を検算。Python 3.10 以上で assert を有効にして実行 |
| [order.py](scripts/order.py) | 補題 6.36 の周期級数の末尾を有理数で挟み、100万以下の位数を排除。非捩れ性自体は未確認 |
| [ajflops.py](scripts/ajflops.py) | 幅 155825 の定数項、124,360,647 種類の部分和、曲線の二組、Wang の剰余と別の304本との比較。定理 6.45 の一意な選択と系 6.46 の最小項数。全奇数幅の整数成分と三基底は moduli.py |
| [conics.py](scripts/conics.py) | 命題 6.47 の共通二次曲線 1,250 組と行格子の指数を有理数・整数で検算 |
| [firstjet.py](scripts/firstjet.py) | 定理 6.48・系 6.49 の対称性だけを使った階数・下界と四項関係の予備評価 |
| [logarithms.py](scripts/logarithms.py) | 命題 6.50、補題 6.53、定理 6.55・6.57 の五評価、16行のラベル、負符号の九項、列格子と下界。正符号の検算表も生成 |
| [clebsch.py](scripts/clebsch.py) | 定理 6.51 の三直線の相殺、斉次初項の対数平均の集計、留数を含む二尺度の比較 |
| [short.cpp](scripts/short.cpp) ・ [phase.py](scripts/phase.py) | 定理 6.55 の正符号八項以下を全列挙し、命題 6.54 の整数閉路と四つの積の剰余、十二項の積を検算。C++17 が必要 |
| [negative.py](scripts/negative.py) | 定理 6.56 の304本の階数、六素数の台、分離不等式 $78<80$ |
| [yukawa.py](scripts/yukawa.py) | 定理 6.58・6.61 の補正列、五次円分体での三次式、27で割った剰余、長さ十以下の単純閉路、三を法とする行空間の台と独立な部分列の下界 |
| [overlap.py](scripts/overlap.py) ・ [ternary.cpp](scripts/ternary.cpp) | 命題 6.63–定理 6.65 の三つの列基底、合同式の三例、21行の階数、81通りの重み分布と二つの下界。後続の部分和入力を生成 |
| [mixed.py](scripts/mixed.py) | 式 (6.65)–(6.70) の管積分の係数、次数10の辺と次数15の閉路、共通係数と三例の剰余 |
| [phase_full.py](scripts/phase_full.py) | 系 6.67 の一般形。全2,500三角形の境界から作る基底、六つの小行列式、反正則対合と指標の一致 |
| [fibres.py](scripts/fibres.py) ・ [light.cpp](scripts/light.cpp) | 定理 6.70 の補助情報付き部分和と補助係数18通りの上界。二進計算、双対不等式と最大クリーク、三元の重み26以下を検算 |
| [support.py](scripts/support.py) ・ [support.cpp](scripts/support.cpp) ・ [six.cpp](scripts/six.cpp) | 命題 6.68 の整数格子と残り三例の照合、定理 6.69 の六元・七元部分和 |
| [circulation.py](scripts/circulation.py) | 命題 6.66・系 6.67 の整数閉路の指数と指標、定理 6.69 の七元部分和で残る四対の再検査 |
| [periods.py](scripts/periods.py) | 命題 6.13 の整数基底の交叉数と留数周期比の有理区間評価。実部の等式には複素共役も用いる。定理 6.26 の第二の関係の Abel–Jacobi 像の虚部の比と二倍の非消滅 |
| [five.py](scripts/five.py) | 定理 6.19–系 6.21 の辺長、トレースの不等式、法 11 の貼り合わせ、二つの積の直交補上の条件と交点数の整性。分割と交点数の論証は本文にある |

解析的収縮、周期の一様評価、既約族の貼り合わせ、平滑化の障害は本文で論証した。計算の再現と論証の点検を行った研究草稿で、形式証明、第三者査読、新規性の確定は未実施である。
