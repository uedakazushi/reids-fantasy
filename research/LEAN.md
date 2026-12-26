# 標準束が正則に自明な球面の積を Lean で検証する計画

2026-12-26 / v1　[研究方針](PLAN.md)・[文献判定](NOTES.md#標準束自明な一個の積についての文献判定)・[別稿](../papers/volume-sphere.tex)・[整数計算](../scripts/volume_decagon.py)

## 目標を固定する

最初に証明するのは、標準の滑らかな $S^3\times S^3$ に至る所消えない正則三形式をもつ複素構造が**一つ**存在すること。別稿定理 1.1 の存在部分に限る。$a(X)=1$、双有理型による区別、倉西環、正則接触形式、任意の捩れ群、$\partial\bar\partial$ 補題は最初の証明に含めない。

- 標準積を実四次元 Euclid 空間の単位球面の二つのコピーの直積とし、積の滑らかなアトラスを固定する。複素モデルは `EuclideanSpace ℂ (Fin 3)` とする。構成した $X$ の複素解析アトラス、正則体積形式、実アトラスと標準積の間の `Diffeomorph` を一緒に与える。最後にアトラスと形式を標準積上へ移す。実モデル $\mathbb R^3\times\mathbb R^3$ と $\mathbb R^6$ は連続線形同値で取り替える。恒等写像による滑らかな両立性まで要求する。
- [MO 438252 の Lean 問題文](https://github.com/lefttosolve2/open-math-agents/blob/b3ed6a6c34e79948845d7f88a96a6ab699121aec/statements/mo-438252.lean) は単連結、コンパクト、複素次元三、標準束自明、**有理係数**の $b_2=0,b_3=2$ を要求する。末尾は未証明。[公開状況](https://lefttosolve.com/p/mo-438252) も参照。この型は独立の中間成果に使う。任意の宇宙レベルへの移送や係数の有理化は必要になった段階で行い、積への微分同相の証明を遅らせない。別稿定理 1.4 の $r>1$ も同じ Betti 数をもつので目標を置き換えられない。
- [Correia の別問題の定義](https://github.com/Toolbloxindex/solved-problems/blob/v0.0.202612030013/results/mo-230655/statement.lean) と[解説](https://www.tomdco.com/research/v0.0.202612030006/mo-230655) に合わせ、座標の像に零を取らない正則関数 $a_i$ を置く。$g_{ji}=\phi_j\circ\phi_i^{-1}$ の定義域全体で
  $a_i(z)=a_j(g_{ji}(z))\det_{\mathbb C}Dg_{ji}(z)$
  を要求する。チャートごとの三行列式と $a_i$ の積で各接空間上の `ContinuousAlternatingMap` を作り、連鎖律で選択の独立性を示す。これを一度だけ `OMA.S_mo_438252.HasTrivialCanonicalBundle` の `extChartAt` と `mfderiv` に接続する。両者でモデルのノルムが違い、前者の次元は可変。アトラスも解析的正則性 `ω` で作り、実構造への制限で `∞` に下げる。

**検証状態**　以下は実装計画。既存コードの定義・宣言と依存版をソースで照合し、有限恒等式を Python 3 と SymPy で検算した。Lean のローカルビルド・依存先の公理監査・新規 Lean 定理の検証は未実施。十角形を使う短縮案も未形式化であり、別稿の証明が依存する結果にはしない。

## 最初に既存ライブラリを試す

基準は [sphere-six-complex の固定版](https://github.com/deancureton/sphere-six-complex/tree/b783b990d46c5f5ce02a4ecbbb2c02408b452cde) の [lakefile](https://github.com/deancureton/sphere-six-complex/blob/b783b990d46c5f5ce02a4ecbbb2c02408b452cde/lakefile.toml)。Lean `v4.35.0-rc3`、mathlib `6b7abb3c7686292736be2955bd3eb9ebf63b456a`、DifferentialGeometry `67e3631e3b8f532a31ac2375b2d50a4369044eec`、[SmoothSixSphere](https://github.com/deancureton/lean-proofs/tree/613af5fc94f43562c18d4e9ae8936beebaaf1b29/Wikipedia) `613af5fc94f43562c18d4e9ae8936beebaaf1b29`。まずこの組で作業し、`vendor/VanKampen` を含む相対依存の解決を試す。上流を参照し、個別モジュールを import する。ソースを丸ごと複製しない。取り込む際は各リポジトリのライセンス・著作権表示を確認する。

| 作業 | 先に試すモジュールまたは宣言 | この問題で補う箇所 |
| --- | --- | --- |
| 問題文と移送 | `ChallengeDefs.lean` の `SmoothlyCompatible`、`ForMathlib.Geometry.Manifold.AtlasTransport` の `isManifold_transportChartedSpace`、`linearRechart_chartAt` | 積モデル、三形式の移送、複素解析アトラス |
| 正則な商と貼り合わせ | `ForMathlib.Geometry.Manifold.Gluing` の `Atlas`、`ClosedRelation`、`Compatibility`、`Quotient` の `Manifold`、`Topology`、`DeckFundamentalGroup` | 各作用の自由性・固有性、貼り合わせのグラフの閉性、形式の降下 |
| 解析 | `ForMathlib.Analysis.Complex.AnalyticSquareRoot` の `exists_analyticOnNhd_sq_eq`、mathlib の `DifferentiableOn.isExactOn_ball`、Cayley 変換 | 上半平面での二回の原始関数、尖点での有界性 |
| 基本群とホモロジー | `VanKampen`、`ForMathlib.AlgebraicTopology.SingularHomology.MayerVietoris` の `ExactSequence`、`MapNaturality` | 基点と向き、六つのループと第七の周回の具体的な語 |
| トーラスと境界 | `SphereSixComplex.Prerequisites.Topology` 以下の `Torus.FourTorusHomology`、`MappingTorus.WangSequence`、`FixedLoopSweep`、`BouquetEulerCharacteristic` | $H_2(T^4)$ の外積との自然な同定、積トーラス、メリディアンの差。ランクだけの定理では不足 |
| 滑らかな手術 | 同じ `Topology` 以下の `Manifold.PoincareDuality`、`PoincareUniversalCoefficients`、`Sphere.Recognition` と下記の `Wikipedia` 各モジュール | 一つの原始球面の切除と逆手術。既存の球面判定の入力は手術後に作る |

**最初の互換性試験**　別の Lean プロジェクト [jacobian-challenge](https://github.com/mrdouglasny/jacobian-challenge/tree/8ce1ec28aed1c78b3b39d0bae26e2858c82f5143/Jacobians/RiemannSurface) の `GenusZeroBackward`、`GenusZeroForward`、`DegreeOneGenusZero` に `genus_eq_zero_of_simplyConnectedSpace`、`exists_degreeOne_of_genus_zero`、`degreeOne_equiv_projectiveLine` がある。最後は該当する因子の条件まで渡す。コンパクト化した底を $\mathbf P^1$ と同定するため、この三つの依存範囲のみを調べる。Lean `v4.30.0` なのでそのまま統合できるとは限らない。まず共通版での import と `#check`、`#print axioms` を試し、移植負担が大きければ末尾の代替経路を評価する。使用する個々の定理について監査し、同プロジェクトの他の定理の検証報告を流用しない。

## 解析側の短縮案

別稿 §§2–6 の $r=1$ の証明で必要なのは六点での周期、拡大の正則性、二方向のメリディアンである。K3 の分類、Hodge 理論、一般の層コホモロジーを形式化する部分を次の具体模型で省く。独立稿 [§11](../papers/sections/contact-sphere.tex) の**幅一のチャート**を五回使う。接触例を直接採用すると実境界を越す周期の横断性とその符号が別に必要になる。

### 1　標識付きの底と重さ三の形式

上半平面の理想十角形の頂点を順に
$\infty,-2,-1,-1/2,0,1/2,1,3/2,2,3$
とし、隣接点を双曲測地線で結ぶ。列ベクトルと左作用を用いる。

$$
(v_1,\ldots,v_6)=((-2,1),(-1,2),(1,2),(3,2),(3,1),(1,0)),\quad
n=(1,1,1,1,1,19),\quad
A_i x=x+n_i\det(v_i,x)v_i .
$$

最初の五つの $v_i$ の表す頂点で右の辺を左へ移す。残りの頂点は一軌道で、$A_1\cdots A_5=\left(\begin{smallmatrix}1&-19\\0&1\end{smallmatrix}\right)$。六つの端を埋めると頂点6、辺5、面1で、辺の像は木になる。**証明課題**は辺の両側の座標、端の帯と一本の円周、自由で固有不連続な作用と基本領域、正向きの周回と積の順序。行列の積が単位であるだけではこれらは出ない。一般の多角形定理の代わりに五対の半円領域の交わりを調べ、貼った曲面で直接解析接続する方法も使える。

コンパクト化の双正則座標 $T$ を取り、尖点値 $a_i$ を全て有限とする。$t\in\mathbb H$ として

$$
 f(t)^2=\frac{T'(t)^3}{\prod_{i=1}^6(T(t)-a_i)} .
$$

$T$ の一位の極では分子・分母の極の次数はともに六で相殺する。他の内点でも右辺は正則単元。尖点を無限遠に移した枠で $q=\exp(2\pi i t/n_i)$ とすると $T-a_i$ は $q$ の単元倍で、右辺の位数は二。従って上半平面での平方根は各尖点で一次に消え、正の冪単持ち上げで符号の指標は生成元ごとに自明になる。これを示して $f(Mt)=(ct+d)^3 f(t)$ を得る。

### 2　二つの原始関数と整数拡大

$dF=f(t)(t,1)^{\mathsf t}dt$ と $dh=\det(F,dF)$ を順に積分する。各尖点の枠で $F$ は定ベクトルと $O(q(1+|\log q|))$ の和。特に $F(A_i t)=A_i F(t)+k_i v_i$ で、極限 $F^{(i)}$ は $n_i\det(v_i,F^{(i)})=-k_i$ を満たす。$h$ の変化は微分してから同じ極限で定数を決めると

$$
 h(A_i t)-h(t)=\det(k_i v_i,A_iF(t))+k_i^2/n_i .
$$

実際、微分で残る項は $d\det(k_i v_i,A_i F)$ である。尖点で $A_i F^{(i)}=F^{(i)}-k_i v_i$ となり、$h$ の一周の差は零に収束する。これが定数項の符号を決める。

$F$ の積分定数で $k_1=k_6=0$ とし、$w_i=A_1\cdots A_{i-1}v_i$ とおく。周回の積から

$$
 \sum_i k_i w_i=0,\qquad
 \sum_i k_i^2/n_i+\sum_{i<j}k_i k_j\det(w_i,w_j)=0 .
$$

第一式の解は $k=(0,A,2A+3B,A+7B,4B,0)$ で、第二式は $-2(A^2-AB+5B^2)=0$。整数拡大では各平行移動が $n_i\mathbb Z v_i$ に入るものを扱うので、$\det(v_1,v_6)=-1$ から整数上でもこの規格化ができる。$A=B=0$ なら $(F_1-tF_2)^3 f$（ここで添字は成分）は一価で各尖点で零になり、コンパクト性から恒等的に零。$F_1-tF_2$ の微分は $-F_2dt$ なので $dF\ne0$ に反する。従って $B\ne0$、$\tau=-A/B$ は非実である。ここで $h$ を使う目的は符号数や二重積分を使わずにこの非実性を証明することである。

$k=A k^1+B k^2$、$C_i^j=k_i^j v_i$、$L_t(x)=x_1-tx_2$ と書く。$(z,w)$ の周期を $(0,L_t(\mathbb Z^2))$、$e_1=(1,0)$、$e_2=(\tau,-L_t(F/B))$ とし、$M=A_i$ の作用を
$(z,w)\mapsto(z,(ct+d)^{-1}w+L_{Mt}(C_i^1)z)$
とする。$L_{Mt}(Mx)=L_t(x)/(ct+d)$ より二つの周期のずれは $C_i^1,C_i^2$ に対応し、$f(t)dt\wedge dz\wedge dw$ は不変。必要なら第二基底元と第二列の符号を同時に変える。各端で $(I-M)x=C_i^1,(I-M)y=C_i^2$ の整数解を取り、不変な持ち上げに替えて $w-L_t(x)z$ を使う。$-L_t(F/B+\tau x-y)$ が一価正則に延びることは、尖点枠で括弧内の極限が固定直線に入り残部が対数を掛けても零に収束することから示す。

### 3　充填と貼り替え

幅一は $x_k y_k=q$ の鎖の商、幅19は別稿 §4 の二種類のチャートと巡回商を使う。$f\,dt$ は各尖点の枠で $dq$ の正則単元倍なので、局所の対数体積形式の係数は中心でも零にならない。$q=xy$ で $dq\wedge dx/x=-dx\wedge dy$ をまず示し、重なりの行列式、作用の自由性、商の Hausdorff 性、閉円板の逆像のコンパクト性を個別に証明する。幅19では二つの切断の差 $e_1+jv_6$ を記録する。滑らかな点 $o$ の貼り替えは第二の持ち上げの巻き数を一にする。平行移動が体積を保つことと基本群で第二方向を消すことを同じチャートから証明する。

## 整数位相を小さい行列で検証する

[volume_decagon.py](../scripts/volume_decagon.py) は `python3 scripts/volume_decagon.py` で実行する。必要なのは Python 3 と SymPy。最初の Lean ファイルでは出力された整数逆行列を証人にし、左右の積を `fin_cases`、`norm_num`、二次式を `ring` で確認する。外部計算を公理にせず、行列式の大展開や一般の Smith 標準形の実装を避ける。

$B=\mathbb Z^2\oplus\mathbb Z^2$ の後ろ二成分の基底を $e_1,e_2$ とする。$v_i=(p_i,q_i)$ を前半に入れ、
$d_i=(-q_i,p_i,k_i^1,k_i^2)$、$B_i=I+n_i v_i d_i$ とする。$k_6^1=k_6^2=0$。周回を右から先にたどり、ファイバーを運ぶ行列が $B_i$ となる向きでグラフに印を付ける。被覆変換と持ち上げた道の帰還写像が逆になる場合は生成ループを逆向きに取る。第七端の周回は積またはその逆を使う。

1. 七つの端を除いた部分 $P$ は切断をもち、底は六円のブーケに収縮する。各端のメリディアンで底の群を消し、$B_i-I$ の像で前半を、二つの切断の差と $o$ の貼り替えで後半を消して単連結性を得る。別稿 §6 と同様に $H_2(X,P)=\mathbb Z^8\to H_1(P)=\mathbb Z^8$ が同型なら $H_2(P)\to H_2(X)$ は全射。相対群は二重曲線を除く操作が次数二に影響しないことと、八成分の横断円板で計算する。除去には実余次元四の管状近傍と切除を使う。
2. グラフの辺を切った Mayer–Vietoris 完全列で $H_2(P)$ のファイバー部分を除いた群を $\ker[B_i-I]_{i=1}^6\subset B^6$ と同定する。六端の積トーラスから各成分の $\ker d_i$ が消える。各 $d_i$ は原始なので、残りは $D=(n_i v_i)_i:\mathbb Z^6\to\mathbb Z^2$ の核。第七端の積トーラスは各辺に到達するまでの輸送を含む行 $R_i=d_iB_{i+1}\cdots B_6$ で与えられる。巻き数による差はファイバー部分に入る。以下の整数等式から $\ker D=\operatorname{im}R$ が従う。

$$
 S=\begin{pmatrix}-2&-3\\2&4\\-1&-2\\0&0\\0&0\\0&0\end{pmatrix},\qquad
 DR=0,\quad DS=I_2,\quad \det[\,R\ S\,]=1.
$$

3. ファイバー部分は $\bigwedge^2 B$ の余不変群から来る。前半の標準面積元を $\omega$ とする。$i\le5$ で $d_i(x)=1$、$d_i(e_a+y)=0$ となる前半の $x,y$ をとり、$x\wedge(e_a+y)$ の変化から $v_i\wedge e_a-k_i^a\omega=0$。$a=1$ の最初の三関係の列 $(-k_i^1,p_i,q_i)^{\mathsf t}$ の行列式は一。従って $\omega$ と前半の $e_1$ との積が消え、$v_1,v_2,v_3$ が前半を張るので $a=2$ の混合項も消える。最後に幅19の両メリディアンと $e_2$ の積の差で $(e_1+jv_6)\wedge e_2$ が消える。以上の積トーラスが充填側で境界になること、差がこの外積を与えることは行列の計算とは別に証明する。
4. 滑らかなトーラスと各局所充填の Euler 数が零であることを、既存の写像トーラス・ブーケの計算、中心への収縮または被覆の加法性で示す。単連結性、整数 $H_2=0$、$\chi=0$ から双対性と普遍係数定理で $H_3=\mathbb Z^2$。この段階で最小 Betti 数の目標が得られる。

## 微分同相への最後の手術

一般の六次元分類は使わず、原始的な三次元球面一本を手術する。以下の名前は上記固定版の [HopfProblem](https://github.com/deancureton/lean-proofs/tree/613af5fc94f43562c18d4e9ae8936beebaaf1b29/Wikipedia/HopfProblem)、[NoExoticSixSphere](https://github.com/deancureton/lean-proofs/tree/613af5fc94f43562c18d4e9ae8936beebaaf1b29/Wikipedia/NoExoticSixSphere)、[SmoothSixDPoincare](https://github.com/deancureton/lean-proofs/tree/613af5fc94f43562c18d4e9ae8936beebaaf1b29/Wikipedia/SmoothSixDPoincare) 内にある。以下の組み合わせは未実装。

1. $H_2=0$ と単連結性から $\pi_2=0$。`ThirdHurewicz.hurewiczLinearEquiv` で原始三次類を球面で表す。Euclid 空間への埋め込みと管状レトラクションを用意し、`TripleParameters.exists_embedded_sphere_representative` と `SphereThreeProjection.nonempty_smoothFrame` で埋め込みと法枠を得る。後者には法空間への滑らかな階数三の射影族を渡す。全多様体の枠付き埋め込みを仮定しない。
2. `FramedSurgery.nonempty_smoothBoundaryData`、`FramedSurgery.boundaryPair`、`DegreeCollapseSurgeryPairHomology` と `DegreeCollapseSurgeryPairConnectivity` を使い、$S^3\times D^3$ を $D^4\times S^2$ に替えて $Y$ を得る。共通部分を $P'$ とすると $H_3(P')\hookrightarrow H_3(X)$ の像は手術球面との交叉の核。交叉は単模でその類が原始だから核はその類が生成し、$H_2(P')=0$。$H_3(P')$ の生成元は境界の平行な球面であり、$Y$ で消える。こうして単連結な整数ホモロジー六次元球面を得る。
3. 交叉写像の同定が高価な場合は次の短縮もある。旧側の対の列で $H_3(P')=\ker(\mathbb Z^2\to\mathbb Z)$、$H_2(P')$ は余核。前者には原始的な平行球面が入る。新側の列で $H_3(Y)$ はその球面で割った群、$H_2(Y)=H_2(P')$。もし上の写像が零なら $b_3(Y)=b_2(Y)=1$ で $\chi(Y)=3$ となるが、手術で $\chi(Y)=2$。従って写像は非零、$H_3(Y)=0$、$H_2(Y)$ は有限である。双対性と普遍係数定理で $H_2(Y)$ の捩れも零。どちらの経路でも境界からの球面類を正しく同定する必要がある。
4. `SphereSixComplex.SmoothSixSphere.nonempty_diffeomorph` を $Y$ に使う。`SurgeryBoundaryPair.reverse` の二次元球面を標準 $S^2\subset S^6$ に移すには、零ホモトピーと `TwoSpherePerturbation.exists_native_isotopy_of_two_sphere_homotopy` を使う。`OrthogonalSecondHomotopy.rankFour_nullhomotopic` は法枠の差を定数まで縮める。**残る接続箇所**は法枠のホモトピーから滑らかな管状近傍の同値への移行、カラーでの貼り合わせ、定数の枠変更の延長。標準分解 $S^6=(S^2\times D^4)\cup(D^3\times S^3)$ に逆手術を施すと $D^3\times S^3$ の二重化になり、標準の積を得る。境界の同一視を省いたホモロジー比較だけでは終えない。

## 実装順と終了条件

最初の作業単位は `Statement.lean`（型と定義）、`Decagon/Integral.lean`（整数恒等式）、`Imports.lean`（既存定理の型と公理の監査）の三つ。これは作成予定のファイル名である。数学側の対応を確認するまでは一般のファイバー束や分類のライブラリを新設しない。

1. `lean/` で上流の固定版を解決し、最小 import のみのビルドを行う。問題文は mathlib のみに依存させる。体積形式の座標版から接空間版への変換を恒等チャートと非自明な線形変換で試す。並行して整数証明書と手術の正確列の型を確認する。
2. 三つの難所を小さく試す。底の種数零から座標を得ること、幅19で二つの積トーラスの差を表すこと、標準 $S^6$ に標準逆手術を施すこと。この段階で依存版の衝突や不足する補題を確定する。
3. 底の一意化が最大の負担なら [Schütt–Top 命題1.1](https://arxiv.org/pdf/math/0510063) の具体的多項式から $j$ を作り、`SphereSixComplex.Prerequisites.Periods.Uniformization.ModularJ` 以下の分岐・尖点計算を移す道を比較する。この場合も分岐被覆と六周回の標識付き同定が必要。[Fukae 表 No.112](https://arxiv.org/pdf/math/0205062) の候補行と幅の一致で代用しない。二案を同時に実装しない。
4. 十角形から正則体積形式をもつコンパクト三次元多様体まで、標識から整数位相まで、微分同相の認識までの三部分を独立にビルドする。途中で未解決の入力を構造体のフィールドや定理の仮定として公開する。仮定を全て構成できた時だけ存在定理とする。
5. 固定した `lean-toolchain` と `lake-manifest.json` で `lake exe cache get`、`lake build`、最終定理の `#print axioms` を確認する。[上流の検証方法](https://github.com/deancureton/sphere-six-complex/blob/b783b990d46c5f5ce02a4ecbbb2c02408b452cde/docs/Verification.md) に従い、証明の依存全体を監査する。許すのは `propext`、`Classical.choice`、`Quot.sound` のみ。`sorryAx`、独自公理、`native_decide`、解答側から未証明の問題文への依存を除き、固定した問題文と最終定理の型も別に照合する。Lean の実行結果と、使用した参考実装の著者による検証報告は分けて記す。
