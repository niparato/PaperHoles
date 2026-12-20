# PH4_0021｜反例 A の極限と式 (19) の検証

## 1. すべての正の次元比で式 (19) が破れる

**対象**　Bonnaire, Urfin, Biroli, Mézard（NeurIPS 2025）の Theorem 3.1。 [PH4_0021](https://github.com/niparato/PaperHoles/blob/main/cases/PH4_0021.md) の 2026 年 12 月 20 日の検証と同じ反例 A を使う。$P=p/d,\ N=n/d$ は極限での比、$q$ は $p^{-1}\operatorname{Tr}(U+wI)^{-1}$ の極限を表す。

> **結論**　任意の固定した $0<P,N<\infty$ と $w>0$ に対し、$z=-w$ で実際の行列の Stieltjes 変換 $q$ は論文の連立系の正の解 $q_0$ より小さい。逆数の差は $1/q-1/q_0>7/16$ を満たす。特に $z=-1$ だけで全域を覆い、$q_0-q>7/5310$ となる。

**境界の意味**　$P=64$ のとき $N=64640/1917$ は、$q(-1)\le 8/71$ と符号だけで得た必要条件の等号点である。実際の極限を求めると、この点でも両者の区間は分離する。

### 有理数で囲んだ極限値（$z=-1$）

| $P$ | $N$ | 式 (11) からの $q$ | 式 (15)–(19) の $q_0$ |
|---:|---:|---:|---:|
| 1 | 1 | [0.0633553072, 0.0633553073] | [0.0726829453, 0.0726829454] |
| 64 | 8 | [0.1056169042, 0.1056169043] | [0.1186322420, 0.1186322421] |
| 64 | $64640/1917$ | [0.0978989859, 0.0978989860] | [0.1128737568, 0.1128737569] |
| 64 | 64 | [0.0936444707, 0.0936444708] | [0.1113915263, 0.1113915264] |

検証の対象は明記された分布クラスに対するスペクトル方程式である。標準ガウス入力での実験や実データの記憶時間に関する観測には、この反例から直接の結論を出せない。

## 2. 原論文の仮定と二つの境界

### 反例 A と仮定の照合

$d\to\infty$ に伴い $p/d\to P,\ n/d\to N$ とする。一例は $p=\lfloor Pd\rfloor,\ n=\lfloor Nd\rfloor$ である。第一層 $W\in\mathbb R^{p\times d}$ は独立標準ガウス成分を持ち、学習中固定する。第二層は $A(0)=0$。標本は独立に $x=\sqrt{S}G$ とし、$G,\xi\sim\mathcal N(0,I_d)$、$S$ は確率 $2/3,1/3$ でそれぞれ $1/2,2$ を取る。全標本の $S,G$、$W$、拡散ノイズは互いに独立とする。$t=(\log 2)/2$ なので $\theta=e^{-2t}=\Delta=1/2$。式 (11) の行列を以下の形で使う。

$$
U=\frac1n\sum_{\nu=1}^n\mathbb E_\xi[\phi_\nu\phi_\nu^\top],\qquad
\phi_\nu=\sigma\!\left(\frac{W(\sqrt\theta\,x_\nu+\sqrt\Delta\,\xi)}{\sqrt d}\right).
$$

$\mathbb E G=0,\ \mathbb E S=1$ より平均は 0、$\Sigma=I_d$、$\operatorname{Tr}\Sigma/d=1$、$\rho_\Sigma=\delta_1$。任意の単位ベクトル $e$ で $\Pr(|e^\top x|\ge l)\le 2\exp(-l^2/4)$（$l\ge0$）。[掲載版 p.7](https://proceedings.neurips.cc/paper_files/paper/2025/file/ceb7f3cc876a6dcb15130a645b5a4507-Paper-Conference.pdf#page=7) の (i)–(iv) と [arXiv v2 p.22](https://arxiv.org/pdf/2505.17638v2#page=22) の式 (60) 及び共分散条件を $C=4,K=2$ で満たす。$\delta_1$ は図 4 でも使われる。図 4 の中央図とは比較点の次元比と共分散が一致する。時刻と活性化関数は異なる。

$\sigma(y)=y^3+y^2-1=3\mathrm{He}_1+\mathrm{He}_2+\mathrm{He}_3$ は標準ガウス平均 0。相関 $l$ の標準ガウス対に作用させた出力の積の期待値は $9l+2l^2+6l^3$。$\Gamma_t=\sigma_x=1$ なので式 (12)–(14) で $a_t=3$、$a=e^{-2t}a_t^2=9/2,\ b=b_t^2=9/2,\ v=v_t^2=5/4,\ c_0=s_t^2=27/4$ となる。実際、$v=2\theta^2+6\theta^3$、$c_0=17-a-b-v$。

### 符号と上界だけで確定する領域

$\gamma=P/N,\ D_0=1+\gamma(ar+vq)$ と置く。式 (19) の左辺を $P$ で割った量を

$$
\mathcal E(q,r,s)=w+c_0+\frac v{D_0}+\frac{1-P}{Pq}-\frac{s}{Pq^2}
$$

とする。$U\succeq0$ より $q>0,\ r,s\ge0$。第 3 節で示す $q\le1/(w+63/8)$（$w=1$ なら $8/71$） と $q/(1+\gamma vq)$ の単調性から、$\mathcal E=0$ なら $k=63+8w$ に対し

$$
1-\frac1P\le(w+c_0)q+\frac{vq}{1+\gamma vq}\le1-\frac9k+\frac{10N}{kN+10P}.
$$

$w=1$ では右端が $62/71+10N/(71N+10P)$ になる。左端から右端を引くと分母は $kP(kN+10P)>0$、分子は $10P(9P-k)-k(P+k)N$。従って $w=1$ で必要条件が破れる領域は厳密に

$$
P>\frac{71}{9},\qquad 0<N<\frac{10P(9P-71)}{71(P+71)}.
$$

$P=64$ で上端は $64640/1917=33.719353\ldots$、$N=8$ で左端と右端の差は $30815/686144$。等号点はこの厳密不等式には入らない。一般の上端 $10P(9P-k)/(k(P+k))$ は正の範囲で $k$ に関して狭義減少する。$w>0$ の和集合は $P>7,\ 0<N<10P(P-7)/(7(P+63))$。$P=64$ で上端は $36480/889=41.034870\ldots$。$w=0$ の逆行列は使わない。

## 3. 式 (11) の列ごとの分解

### ノイズ平均と条件付き共分散

$T=WW^\top/d,\ J=\operatorname{diag}(T_{11},\ldots,T_{pp})$、$T^{\circ j}$ を成分ごとのべきとする。標本ごとに $g=S/2,\ h=g+\Delta$ と置く。$W,g$ の下で独立な $\eta=\sqrt g\,WG/\sqrt d$ と $\zeta=\sqrt\Delta\, W\xi/\sqrt d$ の共分散はそれぞれ $gT,\Delta T$。$m=\mathbb E_\xi\sigma(\eta+\zeta)$、$y=m-\mathbb E[m\mid W,g]$ とすると

$$
m_i=\eta_i^3+\eta_i^2+3\Delta T_{ii}\eta_i+\Delta T_{ii}-1,\qquad
\mathbb E[m_i\mid W,g]=hT_{ii}-1 .
$$

$K_\nu=\operatorname{Cov}_\xi(\sigma(\eta_\nu+\zeta))$、$K=n^{-1}\sum_\nu K_\nu$ とすると、式 (11) は $U=K+n^{-1}\sum_\nu m_\nu m_\nu^\top$。条件付き平均の列は $\mathbf 1$ と $(T_{ii})_i$ の張る空間にある。列をまとめた行列を $M,Y$ と書く。$MM^\top-YY^\top=(M-Y)M^\top+Y(M-Y)^\top$ の階数は高々 4 である。

分散 $hT_{ii},hT_{jj}$、共分散 $lT_{ij}$ のガウス対に $\sigma$ を作用させる。Wick 展開で、出力共分散の行列は

$$
L(l,h)=9lh^2 JTJ+2l^2 T^{\circ2}+6l^3 T^{\circ3}.
$$

この式の一次項では、両側の三次式の間で 1 組を対にし、残りを各側で対にする。二次項は 2 通り、三次項は 6 通りの全交差の対の数から出る。同じ $\eta$ に独立なノイズを二度加えると $\operatorname{Cov}(y\mid W,g)=L(g,h)$。全共分散公式から $\mathbb E[K_\nu\mid W,g]=L(h,h)-L(g,h)$ である。

### 誤差を消せる行列ノルム

$\|M\|_*=\|M\|_F/\sqrt p$ とする。確率が 1 に近づく事象で $\|T\|_{\rm op}\le C_P$、$\max_i|T_{ii}-1|+\max_{i\ne j}|T_{ij}|=o(1)$。前者は両単位球面の $1/4$ ネット（各サイズ高々 $9^p,9^d$）と固定方向のガウス尾から従う。後者は各行と二行の和差の長さに $\chi^2$ 集中と合併界を使う。$\|T\|_*\le C_P$ より $JTJ-T$、$T^{\circ j}-I$（$j=2,3$）の $\|\cdot\|_*$ は $o(1)$。後者の非対角部は $\max_{i\ne j}|T_{ij}|^{j-1}\|T\|_*$ 以下である。

$K_\nu$ の各成分は $T_{ij}$ を因子に持つ。実際、$A_i=3\eta_i^2+2\eta_i+3\Delta T_{ii},\ B_i=3\eta_i+1$ と置くと

$$
(K_\nu)_{ij}=\Delta T_{ij} A_i A_j+2\Delta^2 T_{ij}^2 B_i B_j+6\Delta^3 T_{ij}^3 .
$$

この事象上では固定次数の条件付きモーメントは一様有界であり、標本独立性から $\mathbb E[\|K-\mathbb E[K\mid W]\|_*^2\mid W]\le C\|T\|_*^2/n$。よって $K$ は $\|\cdot\|_*$ で $\beta T+cI$ に確率収束する。ただし

$$
\beta=9\Delta\mathbb E h^2=\frac{81}{16},\qquad
c=\mathbb E[2(h^2-g^2)+6(h^3-g^3)]=\frac{63}{8}.
$$

従って $U$ を $U_*=\beta T+cI+n^{-1}\sum_\nu y_\nu y_\nu^\top$ に替えられる。詳しくは $F=I,T$ に対する $p^{-1}\operatorname{Tr}F(U+wI)^{-1}$ の誤差が確率的に 0 へ行く。階数 4 の変更には上界 $8\|F\|_{\rm op}/(pw)$、次の置換にはレゾルベント恒等式から $\|F\|_{\rm op}\|K-\beta T-cI\|_*/w^2$ を使う。各段階で行列は半正定値。特に $U_*\succeq cI$ が第 2 節の上界を与える。

## 4. 標本を一つ除いた逆行列による評価

### 二成分を区別した係数

$\langle M\rangle=p^{-1}\operatorname{Tr}M,\ R=(U_*+wI)^{-1},\ q_d=\langle R\rangle,\ u_d=\langle TR\rangle$ とする。以降 $\simeq$ は差が確率収束で 0 となることを表す。第 3 節の共分散は $\|\cdot\|_*$ で $a_iT+v_i I$ に近い。$a_i=9g_i h_i^2,\ v_i=2g_i^2+6g_i^3$ から次の表を得る。

$$
\begin{array}{c|ccccc}
i & \pi_i & g_i & h_i & a_i & v_i\\ \hline
1 & 2/3 & 1/4 & 3/4 & 81/64 & 7/32\\
2 & 1/3 & 1 & 3/2 & 81/4 & 8
\end{array}
$$

$D_i(q,u)=1+\gamma(a_i u+v_iq)$ とし、次の二つの関数を用いる。

$$
V(q,u)=w+c+\sum_i\frac{\pi_i v_i}{D_i(q,u)},\qquad
B(q,u)=\beta+\sum_i\frac{\pi_i a_i}{D_i(q,u)} .
$$

### 列の内部の独立性は使わない

$R_\nu$ を $U_*$ から $y_\nu y_\nu^\top/n$ のみ除いた逆行列（シフト $wI$ を含む）とする。$F$ は $W$ が定まると固定され、作用素ノルムが有界な対称行列とする。$R(U_*+wI)=I$ と階数 1 の逆行列公式から厳密に

$$
\langle F\rangle=(w+c)\langle FR\rangle+\beta\langle FRT\rangle+
\frac1n\sum_\nu
\frac{p^{-1}y_\nu^\top R_\nu F y_\nu}{1+n^{-1}y_\nu^\top R_\nu y_\nu}.
$$

$W$、成分ラベル、他の列をまとめて $\mathcal F_\nu$ と書く。これらで条件付けると $M=R_\nu F$ または $R_\nu$ は固定される。$G_\nu$ に関するガウスの Poincaré 不等式により

$$
\operatorname{Var}(p^{-1} y_\nu^\top M y_\nu\mid\mathcal F_\nu)
\le \frac C{p^2}\mathbb E[(1+\|\eta_\nu\|_\infty^2)^2\|y_\nu\|^2\mid W,g_\nu]
=O\left(\frac{(1+\log p)^2}{p}\right).
$$

実際、$y_\nu$ のヤコビ行列は $\operatorname{diag}(A_i)\sqrt{g_\nu}W/\sqrt d$ であり、第 3 節の事象上で評価できる。各座標のガウス尾と合併界により $\mathbb E\|\eta_\nu\|_\infty^8=O((1+\log p)^4)$、また $\mathbb E\|y_\nu\|^4=O(p^2)$ なので Cauchy–Schwarz で従う。ここでの Poincaré 不等式は多変量 Hermite 展開で、次数 $j\ge1$ の分散寄与が勾配の二乗平均では $j$ 倍になることからも従う。

従って各二次形式を $\langle M(a_iT+v_iI)\rangle$ で置換した平均絶対誤差は確率的に消える。共分散の近似には $\|\cdot\|_*$ の Cauchy–Schwarz を使い、$R_\nu$ から $R$ への変更は階数 1 で $O(1/p)$。分母はどちらも 1 以上で、置換後の分子は有界である。列間の誤差の独立性は不要で、条件付き絶対誤差の平均に Markov の不等式を使えばよい。ラベルの割合の大数則と $p/n\to\gamma$ により

$$
\langle F\rangle\simeq V_d\langle FR\rangle+B_d\langle FRT\rangle,\qquad
(V_d,B_d)=(V(q_d,u_d),B(q_d,u_d)).
\tag{A}
$$

## 5. ガウス行列の効果と極限の一意性

### ランダムな係数を扱う手順

式 (A) で $F=I$ とすると $1\simeq V_d q_d+B_d u_d$。さらに $F_{l,m}=(lI+mT)^{-1}$ を取る。$(l,m)$ は $(V_d,B_d)$ の全範囲を含む、正の下限を持つ固定コンパクト長方形を動く。式 (A) はこの族で一様に成立する。実際、$\|T\|_{\rm op}\le C_P$ の上で、逆行列恒等式から $F_{l,m}$ はパラメータに関して一様 Lipschitz であり、式 (A) の両辺も同様である。固定した有限ネット上で確率収束させ、その後に網幅を 0 にすればよい。

これにより $(l,m)=(V_d,B_d)$ の代入が正当化される。$T$ と $F_{l,m}$ は可換であり、トレースの巡回性から右辺は $q_d$ に等しい。従って

$$
q_d\simeq \langle(V_d I+B_d T)^{-1}\rangle .
$$

### 今度は第一層の列を一つ除く

まず $l,m$ を固定し、$Q=(lI+mT)^{-1},\ M=\langle Q\rangle,\ L=\langle TQ\rangle$ とする。$W$ の列を $w_j$ とし、$T$ から $w_jw_j^\top/d$ を引いたときの逆行列を $Q_j$ とする。$z_j=p^{-1}w_j^\top Q_j w_j$ と書けば

$$
L=\frac1d\sum_{j=1}^d\frac{z_j}{1+(p/d)m z_j}
\simeq \frac{M}{1+PmM}.
$$

$w_j$ と $Q_j$ は独立で、条件付き平均は $\langle Q_j\rangle$、分散は $2\operatorname{Tr}(Q_j^2)/p^2\le2/(pl^2)$。平均と $M$ の差は $O(1/p)$ であり、分数は非負引数上で 1-Lipschitz。ここでも有限ネットにより同じ長方形で一様化できる。$1=lM+mL$ は恒等式なので、代入後は $B_d\ge\beta>0$ から $u_d\simeq L$。従って極限の方程式は

$$
1=qV(q,u)+uB(q,u),\qquad
u=\frac{q}{1+PqB(q,u)} .
\tag{B}
$$

### 解の存在と一意性

$q>0$ を固定する。$u/q+PuB(q,u)$ は $u=0$ で 0、$u=q$ で 1 を超え、$u$ に関して狭義増加する。$u/D_i$ が狭義増加するためである。よって第 2 式を満たす $u(q)$ は一意で $0<u(q)<q$。同じ左辺は $u>0$ を固定すると $q$ について狭義減少するので、$u(q)$ は連続かつ狭義増加する。

$f(y)=y/(1+\gamma y)$ として $H(q,u)=qV+uB=(w+c)q+\beta u+\sum_i\pi_i f(a_i u+v_i q)$ と書ける。$H(q,u(q))$ は 0 から無限大へ連続かつ狭義増加し、増分は少なくとも $(w+c)\Delta q$。これが (B) の正の解の一意性を示す。

$q_d,u_d$ は高確率で固定コンパクト集合に入り、連続な (B) の残差は確率的に消える。$q=0$ なら第 2 式で $u=0$ となり第 1 式に反する。一意解から任意の正距離だけ離れたコンパクト集合上では残差のノルムに正の下限がある。よって実際の二つのトレースは (B) の解に確率収束する。上界 $1/w,\langle T\rangle/w$ と後者の二次モーメント有界性から期待値も同じ極限を持つ。

## 6. 式 (19) の残差と変換そのものの差

### 実際のトレースを代入した場合

[掲載版 p.9](https://proceedings.neurips.cc/paper_files/paper/2025/file/ceb7f3cc876a6dcb15130a645b5a4507-Paper-Conference.pdf#page=9) と [arXiv v2 の定理](https://arxiv.org/pdf/2505.17638v2#page=8) では $r,s$ のトレースの係数が $1/p$ であり、$\Sigma=I$ なら両者は $d\langle T(U+wI)^{-1}\rangle$。これらは $d$ とともに発散する。以下では $W/\sqrt d$ に合わせて両者をさらに $d$ で割る解釈も検証し、極限を $r=s=u$ とする。$\mathcal E$ は $r,s$ に関して減少するので、印刷通りの代入は残差をさらに小さくする。

式 (B) より $(1-u/q)/P=uB$。従って $\mathcal E$ の式で $B$ に由来する項が消え、

$$
-\mathcal E(q,u,u)=V(q,u)-w-c_0-\frac{v}{D_0}
=\frac98+\frac7{48D_1}+\frac8{3D_2}-\frac5{4D_0}.
$$

ここで $D_0=1+\gamma(au+vq)$。係数を比較すると $D_1\le D_0$、$D_2\le(32/5)D_0$。ゆえに

$$
-\mathcal E(q,u,u)\ge\frac98-\frac{11}{16D_0}>\frac7{16}
$$

となる。最後は $D_0>1$ による。これは $P$ で割った式 (19) の左辺についての評価である。

### 補助変数を自由に解き直しても残る差

論文の $\delta_1$ の式 (17),(18) は $r=s=r_0(q)$ と $r/q+Pr(b+a/D_0)=1$ を与える。ここでは $D_0=1+\gamma(ar+vq)$。式 (19) も併せると $H_0(q,r)=(w+c_0)q+br+f(ar+vq)=1$。第 5 節と同様に正の解は一意で、その $q$ を $q_0$ とする。

実際の解 $(q,u)$ で $r_0(q)\ge u$ なら $\mathcal E$ の単調性から

$$
H_0(q,r_0(q))-1=q\mathcal E(q,r_0(q),r_0(q))<-7q/16 .
$$

$r_0(q)<u$ なら $H_0(q,r_0(q))<H_0(q,u)$。そこで次の多項式評価を使う。

$x=u/q,\ y=\gamma q,\ L_i=a_ix+v_i,\ L_0=ax+v$ とする。$[H(q,u)-H_0(q,u)]/q-7/16$ に $\prod_{i=0}^2(1+yL_i)$ を掛ける。$y^0,y^1,y^2$ の係数は順に

$$
\frac94+\frac{117x}{32},\quad
\frac{1538-4059x-22923x^2}{1024},\quad
\frac{33858+248571x+525528x^2+282123x^3}{4096}.
$$

$y^3$ の係数は $(11+9x)L_0L_1L_2/16>0$。各次数の係数を比較すると、多項式全体は $(1+x)(2-23xy+68x^2y^2)$ 以上で、$23^2<4\cdot2\cdot68$ より正。従ってどちらの場合も $\Phi(q)=H_0(q,r_0(q))<1-7q/16$ である。

$\Phi$ は狭義増加なので $q<q_0$。さらに $r_0(q)/q$ は減少する。ここだけ $x=r_0(q)/q$ と置き直すと、 $x+Pbxq+Paxq/(1+\gamma q(ax+v))$ は値が 1 で、各変数に関して増加する。従って $\Phi(q)/q=w+c_0+bx+(ax+v)/(1+\gamma q(ax+v))$ も減少する。以上より

$$
\frac1{q_0}=\frac{\Phi(q_0)}{q_0}\le\frac{\Phi(q)}q<\frac1q-\frac7{16}.
$$

$r_0(q_0)\le q_0$ と $f(y)\le y$ より $1\le(w+c_0+b+a+v)q_0=(w+17)q_0$。従って $w=1$ なら $q_0-q>(7/16)q_0^2/(1+7q_0/16)\ge7/5310$ を得る。

## 7. 連続な固有値密度に限定しても残る反例

### 「密度」を通常の連続関数と読む場合

原論文は図 4 と arXiv v2 p.26 で点質量を明示的に扱う。ここではさらに $w=1$ とし、$\varepsilon=10^{-6}$ を固定して、全次元比に共通する連続密度の例を与える。$\Sigma_\varepsilon$ の固有値を密度

$$
\rho_\varepsilon(\lambda)=\frac1\varepsilon
\left(1-\frac{|\lambda-1|}{\varepsilon}\right)_+
$$

の分位点 $(j-1/2)/d$ に対応する値とし、対角行列にする。対称性で $\operatorname{Tr}\Sigma_\varepsilon/d=1$ が各次元で成立し、経験分布はこの密度に弱収束する。$x_\varepsilon=\sqrt S\,\Sigma_\varepsilon^{1/2} G$ では尾の条件に $C=4(1+\varepsilon)$、共分散条件に $K=2$ を取れる。式 (12)–(14) の係数も変わらない。

### 論文の方程式の側

式 (17),(18) の任意の正の解で $s=\int l(\lambda)\,d\rho_\varepsilon,\ r=\int\lambda l(\lambda)\,d\rho_\varepsilon$、$l(\lambda)=q/[1+Pq(b+\lambda a/D_0)]$ と書く。$D_0=1+\gamma(ar+vq)$ を固定すれば $\lambda l(\lambda)$ は凹関数で、平均 1 なので $r\le l(1)$。従って $r/q+Pr(b+a/D_0)\le1$、すなわち $r\le r_0(q)$。また $s-r\le\varepsilon s\le\varepsilon q$。

分母の恒等式を積分すれば $1=s/q+Pbs+Par/D_0$。式 (19) と合わせると

$$
1=(1+c_0)q+bs+f(ar+vq)\le \Phi(q)+b\varepsilon q .
$$

$\Phi$ の増分は少なくとも引数の増分であり、$q\le1$（同じ等式から従う）。従って論文側のすべての正の解で $q\ge q_0-b\varepsilon$ である。

### 実際の行列の側

同じ $W,S,G,\xi$ で二つの入力を結合する。特徴の各行を、標本番号の一様分布とノイズ分布の積に関する $L^2$ の元とみなし、これを行とする作用素を $X_\varepsilon,X$ とする。式 (11) は $U=XX^\top$。$R_X=(I+XX^\top)^{-1}$ とすれば $\|R_X X\|_{\rm op}\le1/2$。二つのグラム行列の差を二項に分けて逆行列恒等式を適用すれば

$$
|\langle R_{X_\varepsilon}-R_X\rangle|\le
p^{-1/2}\|X_\varepsilon-X\|_{\rm HS}.
$$

$\max_i T_{ii}\le2$ の上で $W,g$ を固定する。各座標の活性化前の入力 $Y_\varepsilon,Y$ は条件付きガウスで、各分散は 4 以下、差の分散は $2\varepsilon^2$ 以下（$\|\Sigma_\varepsilon^{1/2}-I\|_{\rm op}\le\varepsilon$）。よって $L^6$ ノルムは各 4 以下、差は $3\varepsilon$ 以下である。三次式の差の因数分解と Hölder の不等式から $\|\sigma(Y_\varepsilon)-\sigma(Y)\|_2\le3\varepsilon(3\cdot4^2+2\cdot4)=168\varepsilon$。

二乗差を座標とノイズで平均した量は $W$ の下で標本ごとに独立、二次モーメントも一様有界である。標本平均に Chebyshev の不等式を使うと、実際の変換は高々 $q+168\varepsilon+o_{\mathbb P}(1)$（ここで $q$ は等方例の極限）。$(168+b)\varepsilon<7/5310$ ゆえ、論文側のすべての正の解と分離する。この議論は摂動後の極限の存在を仮定しない。

## 8. 証明の射程と再現手順

### どの仮定が効いているか

同じ標本の座標はスケール $S$ を共有する。$\|x\|^2/d-S\to0$ が確率収束で成立し、$S$ の分散は $1/2$ である。このため $W_i^\top x/\sqrt d$ の分散は $S$ を条件とすると二つの値に分かれ、無条件で標準ガウスに置き換えると高次モーメントが変わる。例えば式 (11) の対角の条件付き期待値の極限は

$$
\mathbb E[15h^3+3h^2-2h+1]=\frac{751}{32},\qquad
\mathbb E[\sigma(Z)^2]=17\quad(Z\sim\mathcal N(0,1)).
$$

期待トレースの差だけでは、ごく少数の大きな固有値が原因の可能性が残る。第 3 節では条件付き平均から来る低階数部分を分離し、第 4–6 節では有界な逆行列のトレース自体を比較した。これが全域への拡張に必要な点である。

掲載版の結論部には混合分布への拡張を今後の課題とする記述もある。入力自体をガウスに限定した読み方では反例 A は対象外となる。しかし本文の仮定と付録 C.3 の列挙項目には、座標独立性、ノルム集中、ガウス等価性を別途仮定する条件はない。Theorem 3.2 の大比率近似を本検証に使っていない。

### 再現

同梱の **verify_ph4_0021.py** は Python 3.10 以降で動く。既存の検算コードを読み込まない。既定の検算は標準ライブラリだけで実行できる。

~~~sh
python verify_ph4_0021.py --csv PH4_0021_intervals.csv
python verify_ph4_0021.py --P 64 --N 64640/1917 --w 1 --digits 12
python verify_ph4_0021.py --finite --plot PH4_0021_regions.png
~~~

Wick の再帰式、分母を払った恒等式、係数の下界、二分法の符号判定は有理数で計算する。第 6 節の多項式は次数が $x$ で高々 4、$y$ で高々 3 なので、5 点と 4 点の直積上の厳密値から全係数を復元できる。根の区間は両端を外向きに丸めた。確率収束の証明は第 3–5 節にある。

さらにオプション `--resultants` で SymPy による消去計算もできる。既定の 9 組について、各区間に対応する終結式の実根が一つずつあることを確認した。

図と有限次元の照合には NumPy、Matplotlib、日本語フォントを使う。有限次元の照合では乱数種を 20261220 とし、$(d,p,n)=(9,7,11)$ を用いた。各変数に 4 点を使う二変数の Gauss–Hermite 積分と第 3 節の式を比較する。被積分関数は各変数について高々 6 次であり、丸めを除けば積分は厳密である。今回の実行での最大絶対誤差は約 $5.7\times10^{-14}$ だった。続く 4 回ずつの標本実験は補助的な検算である。

[output.txt](output.txt) は `python verify_ph4_0021.py --resultants --finite` の実行記録である。同じフォルダの crosscheck_equations.py と crosscheck_matrix.py は、この台本とは別に書いた検算で、出力は [crosscheck_output.txt](crosscheck_output.txt) にある。

### 照合した出典

[NeurIPS 2025 掲載版](https://proceedings.neurips.cc/paper_files/paper/2025/file/ceb7f3cc876a6dcb15130a645b5a4507-Paper-Conference.pdf) の pp.7–9、式 (7)–(19)、図 4 と結論部。[arXiv:2505.17638v2](https://arxiv.org/pdf/2505.17638v2)（2025-10-28）の pp.7–8、20–23、26、特に式 (43)–(48)、(60)、(62)–(67)、(96)–(100)。掲載版と v2 は同じ式 (19) を掲げている。
