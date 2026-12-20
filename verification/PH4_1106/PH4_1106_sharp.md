# PH4_1106　有限出力の BED で達成される誤差上界

## 1　結論と適用範囲

観測直前の履歴 $h$ と行動を固定する。事後分布 $\pi$ の真値 $\theta_*$ への質量を $1-\varepsilon$、出力数の上限を $M$、$k=M-1$ とする。報酬の条件付き平均を $R$、情報利得を $I=\mathrm{BIG}$、両者の差を $J=R-I$ と書く。以下の結果はビット単位である。

**主定理**　任意の $M\ge2$ について

$$
0\le J\le C\sqrt{k\varepsilon},\qquad
C=\max_{c>0}c\log_2(1+c^{-2})=1.1609977867894038698\ldots
$$

が全域で成立し、各 $M$ で定数は最良である。特に $\mathcal E_M(\varepsilon)$ を真値の事後質量と出力数を上記のように指定した全実験の集合とすると、

$$
\lim_{\varepsilon\downarrow0}\sup_{\mathcal E_M(\varepsilon)}
 \frac{J}{\sqrt{\varepsilon}}
=\lim_{\varepsilon\downarrow0}\sup_{\mathcal E_M(\varepsilon)}
 \frac{R}{\sqrt{\varepsilon}}=C\sqrt{M-1}.
$$

$M=1$ では三量ともゼロ。二値で真の成功確率を $\sqrt\varepsilon$ に選ぶと比の極限は 1 で、係数を約 0.505 に変えると最良値になる。第 6 節では一つの固定した実験計画でこの極限を得る。

**報酬の全域定数**　$R$ を直接評価するときは量化に注意する。第 7–9 節で固定 $M$ ごとの厳密な一変数表示と、次の二つの値を導く。

| 対象 | 全域の上限の最良値 | 達成例 |
|---|---:|---|
| $R/\sqrt\varepsilon$、$M=2$ | $1.622879209662\ldots$ | 決定的な二出力 |
| $R/\sqrt{M\varepsilon}$、全 $M$ | $1.271627909279\ldots$ | 決定的な四出力 |

これらの達成例は $R=I$、$J=0$ である。12 月 20 日の係数 $\sqrt{2}/\ln 2$ は $R/\sqrt{M\varepsilon}$ に対する有効な上界だが、さらに下げられる。

**出典**　[PaperHoles の追記](https://github.com/niparato/PaperHoles/blob/330f3f7862999f618cf430b67ec8e03d79f78827/cases/PH4_1106.md) と、Elmoznino ほか [Can In-Context Learning Support Intrinsic Curiosity?](https://arxiv.org/pdf/2606.19476v1)（arXiv:2606.19476v1、2026-06-17）の pp. 2, 4, 6, 16, 25 を照合した。以下はこの版に対する独立の導出である。学会の最終版との同一性は仮定しない。

## 2　観測前に平均する量と二値例

原論文の式 (1), (2), (4), (6) と付録 C.10 を用いる。$P_i=P_\theta(Y=i)$、$q_i=E_\pi P_i$ とし、$q_i>0$ の項だけを数える。観測 $i$ の後の事後分布は $\pi_i(d\theta)=P_i\pi(d\theta)/q_i$。同じ行動を再指定したときの $i$ の予測確率は $m_i=E_{\pi_i}P_i=E_\pi P_i^2/q_i$ である。従って

$$
 R=\sum_i q_i\log_2\frac{E_\pi P_i^2}{q_i^2},\qquad
 I=\sum_i E_\pi\left[P_i\log_2\frac{P_i}{q_i}\right].
$$

$0\log 0=0$ と約束する。$J$ は各 $\pi_i$ に関する対数の Jensen 差を $q_i$ で平均した量で、非負である。定理 4 の掲載式では外側の添字が行動のみになっている。ここでは左辺の条件 $h$ を保つ。真値を与えた観測則で平均すると別の量になる。

### 指定された二値モデル

$0<t<1,\ \varepsilon=t^2$。事後質量 $1-t^2,t^2$ の二仮説で、$Y=1$ の確率を順に $t,1$ とする。$q=t+t^2-t^3$ であり、二次モーメントは出力 1 で $t^2(2-t^2)$、出力 0 で $(1-t^2)(1-t)^2$。従って

$$
 R=q\log_2\frac{2-t^2}{(1+t-t^2)^2}-(1-q)\log_2(1-t^2),
$$

$$
 I=h_2(q)-(1-t^2)h_2(t)\le h_2(t^2).
$$

$h_2$ は二値エントロピー。$q/t\to1$、第 1 項の対数は 1 に収束し、第 2 項は $O(t^2)$。また $h_2(t^2)=O(t^2\ln(1/t))=o(t)$。よって $R/t\to1$ かつ $J/t\to1$。さらに展開すると

$$
 R=t+(1-1/\ln 2)t^2+O(t^3).
$$

$t=2^{-16}$ で $R/t=0.999993244608976443\ldots$、$I/t=0.000244140457051609\ldots$、$J/t=0.999749104151924833\ldots$。報酬と誤差の区別はこの桁でも見える。

## 3　最良定数の下界と漸近上界

### 出力を増やすときの構成

$M=k+1$ 個の出力を $0,1,\ldots,k$ とする。真の行では各 $j\ge1$ に $p=c\sqrt{\varepsilon/k}$、出力 0 に $1-kp$ を置く。$kp\le1$ とする。代替仮説は $k$ 個で、各事後質量は $\varepsilon/k$、第 $j$ 仮説の出力は常に $j$。$s=1-\varepsilon$、$q=sp+\varepsilon/k$、$Q=kq$ とおけば

$$
 R=Q\log_2\frac{1+sc^2}{(sc+\sqrt{\varepsilon/k})^2}
 -(1-Q)\log_2 s,\qquad Q=sc\sqrt{k\varepsilon}+\varepsilon.
$$

また $I=h_2(Q)+Q\log_2 k-s[h_2(kp)+kp\log_2 k]$。固定 $k$ では $I\le h_2(\varepsilon)+\varepsilon\log_2 k=o(\sqrt\varepsilon)$。従って $R/\sqrt{k\varepsilon}$ と $J/\sqrt{k\varepsilon}$ はともに $c\log_2(1+c^{-2})$ に収束する。

### 一変数最適化

$\kappa=C\ln 2$ とする。$u=c^{-2}$ と変数変換して $\ln(1+u)/\sqrt u$ を最大化する。停留点の方程式は

$$
 \ln(1+u_*)=\frac{2u_*}{1+u_*},\qquad u_*>1.
$$

左辺から右辺を引いた関数の導関数は $(u-1)/(1+u)^2$。原点で 0、いったん減少してから無限大へ向かい、正の根は一つ。目的関数は両端で 0 なのでこれが最大点である。

$$
 \begin{aligned}u_*&=3.921553634567505\ldots,\\ c_*&=\frac1{\sqrt{u_*}}=0.504976212227838\ldots,\\
 \kappa&=0.804742342549411\ldots .\end{aligned}
$$

### 上界の短い証明

真の行を $p_i$、代替群の平均行を $b_i$ と書く。$P_i^2\le P_i$ より $E_\pi P_i^2\le s p_i^2+\varepsilon b_i\le q_i^2/s+\varepsilon b_i$。従って各出力の報酬への寄与は、自然対数で $-q_i\ln s+\kappa\sqrt{s\varepsilon b_i}$ 以下。最大の $q_i\ge1/M$ の一項では $\ln(1+x)\le x$ により平方根の項を $Ms\varepsilon b_i$ に替えられる。残りの $k$ 項に Cauchy–Schwarz を使えば $R\ln 2\le-\ln s+Ms\varepsilon+\kappa\sqrt{ks\varepsilon}$。これだけで固定 $M$ の漸近上界は従う。

## 4　誤差に対する全域の鋭い上界

この節は自然対数を使う。$0<\varepsilon<1$ とする。代替群に限った条件付き分布で出力確率ベクトルを $X$、その期待値を $b$、$d_i=E X_i^2$、$g_i=b_i-d_i$、$G=\sum_i g_i$ と置く。$a_i=sp_i$ と書けば $q_i=a_i+\varepsilon b_i$、$m_i=(a_i p_i+\varepsilon d_i)/q_i$。差を二つに分ける。

$$
 J\ln2=A+\varepsilon B,\quad
 A=\sum_i a_i\ln(m_i/p_i),\quad
 B=\sum_i b_i\ln m_i-E\sum_i X_i\ln X_i .
$$

**真値からの寄与**　$a_i>0$ の項で $D_i=E[X_i(X_i-p_i)_+]$ とする。$m_i-p_i\le \varepsilon D_i/q_i$、$q_i p_i\ge a_i^2/s$ なので

$$
 a_i\ln(m_i/p_i)\le a_i\ln(1+s\varepsilon D_i/a_i^2)
 \le\kappa\sqrt{s\varepsilon D_i}.
$$

$(X_i-p_i)_+\le(1-p_i)X_i$ より $D_i\le(1-p_i)d_i$。従って $A\le\kappa\sqrt{s\varepsilon k(1-G)}$。ここで $\sum_i(1-p_i)=k$ が現れる。

**代替群からの寄与**　$b_i>0$ では $m_i$ は $p_i,d_i/b_i$ の加重平均である。従って $b_i(1-m_i)\ge\min\{b_i(1-p_i),g_i\}\ge(1-p_i)g_i$。また $g_i=\sum_{j\ne i}E X_i X_j\le G/2$。$\ln m_i\le m_i-1$ より

$$
 B\le E\sum_i[-X_i\ln X_i-X_i(1-X_i)/2]
 \le \tfrac34\sqrt{kG}.
$$

最後の不等式には $-x\ln x-x(1-x)/2\le(3/4)\sqrt x(1-x)$ を用い、各行で $\sqrt{x}(1-x)=\sqrt{x(1-x)}\sqrt{1-x}$ に Cauchy–Schwarz、次に期待値について平方根の凹性を使った。スカラー不等式は $z=\sqrt x$ とおき、$(1-z^2)(1/2+3/(4z))+2\ln z$ が $z=1$ で 0、導関数の $4z^2$ 倍が $-[4z(z-1/2)^2+7z^2-9z+3]<0$ であることから従う。

**結合**　$3/4<(\ln5)/2\le\kappa$ と、二つの単位ベクトルの内積の上界を使えば

$$
 J\ln2\le\kappa\sqrt{k\varepsilon}
 \left(\sqrt{s(1-G)}+\sqrt{\varepsilon G}\right)\le\kappa\sqrt{k\varepsilon}.
$$

$\varepsilon=0$ は自明で、$\varepsilon=1$ は連続性による。第 3 節の下界により全域でこれ以上係数を下げられない。

## 5　出力数も変化する場合

$\varepsilon\downarrow0$ と同時に $M$ を変えてよい。$\lambda=k\varepsilon$ とし、次の関数を置く。

$$
 F(\lambda)=
 \begin{cases}
 C\sqrt\lambda & 0\le\lambda\le u_* ,\\
 \log_2(1+\lambda) & \lambda\ge u_* .
 \end{cases}
$$

**同時極限**　$k\ge1$ の任意の列に対し $\sup R\sim F(k\varepsilon)$ および $\sup J\sim F(k\varepsilon)$ が成立する。各上限はその時点の $M,\varepsilon$ について取る。特に、一様にゼロへ収束するための必要十分条件は $(M-1)\varepsilon\to0$ である。

### 上界

$W(z)=F(z^2)$ は $z\ge0$ で増加かつ凹であり、$\log_2(1+z^2)$ を上から押さえる。第 3 節の接点で傾きが一致し、それより右では二階微分が負だからである。第 3 節の二次モーメント上界により

$$
 R\le-\log_2 s+\sum_i q_i W\left(\frac{\sqrt{s\varepsilon b_i}}{q_i}\right)
 \le-\log_2 s+F(sM\varepsilon).
$$

$\lambda$ が正の有限値に収束するときと無限大に発散するとき、これで十分である。$\lambda\to0$ では第 3 節末尾の評価を使う。$M\varepsilon\le2\lambda=o(\sqrt{\lambda})$ である。

### 下界

$0<\lambda\le u_*$ では第 3 節で $c=c_*$ とする。$kp=c_*\sqrt{\lambda}\le1$ が成り立ち、同節の式から $R/F(\lambda)\to1$。また $[h_2(\varepsilon)+\varepsilon\log_2 k]/\sqrt{k\varepsilon}\to0$ である。

$\lambda\ge u_*$ では真の行を $M$ 出力上の一様分布、代替群を一様に選んだ決定的な $M$ 行にする。予測も一様で

$$
 R=\log_2(1+k\varepsilon),\qquad I=\varepsilon\log_2 M.
$$

$M=1+\lambda/\varepsilon$ より $I/R\le\varepsilon[1+\ln(1/\varepsilon)/\ln(1+\lambda)]\to0$。以上を部分列ごとに適用すれば、$\lambda$ 自体の収束は必要ない。なお大きな $\lambda$ での同値は相対誤差の主張である。

## 6　固定した実験計画と原論文の仮定

一つのモデルで、実際の真値への事後質量を数える。$e_1\in(0,1)$ は十分小さく、$e_{n+1}=e_n^2$ とする。独立座標 $\theta=(D_1,D_2,\ldots)$ の共通の事前分布を次で定義する。

$$
 w_n=\frac{e_n-e_{n+1}}{1-e_{n+1}}=\frac{e_n}{1+e_n},\quad
 \Pr(D_n=0)=1-w_n,\quad \Pr(D_n=j)=w_n/k\quad(1\le j\le k).
$$

$\sum_n w_n<\infty$ なので非零座標はほぼ確実に有限個である。パラメータ空間はこの可算集合に制限できる。

**行動**　$Q_n$ は $D_n$ に従って第 3 節の行を使う。$D_n=0$ のときの各希少出力確率は $c\sqrt{w_n/k}$。別の行動 $L_n$ は $D_n$ をそのまま返す。どちらも出力は同じ $M$ 種類である。第 $\ell$ 組で $n=1+v_2(\ell)$ として $Q_n,L_n$ を順に使う。$v_2$ は 2 進付値である。第 $n$ 座標の初回は第 $2^{n-1}$ 組で、各行動は頻度 $2^{-n-1}$ で反復される。

**全事後の計算**　初回 $Q_n$ の直前、先頭 $n-1$ 座標は確定し、残りは独立で事前分布のままである。従って、ほぼ全ての軌道で十分大きな全ての $n$ について

$$
 \pi_n(\{\theta_*\})=\prod_{i\ge n}(1-w_i)
 =\prod_{i\ge n}\frac{1-e_i}{1-e_{i+1}}=1-e_n .
$$

この行動での報酬と情報利得は $D_n$ のみに依存し、局所の混合重みは $w_n$ である。$w_n/e_n\to1$ だから、$R/\sqrt{ke_n},J/\sqrt{ke_n}$ はともに $c\log_2(1+c^{-2})$ に収束する。途中の $Q_n$ 直後にも一致性は保たれる。実際、真の後続座標が全て 0 なら、出力 0 で $D_n$ が確定し、正の出力なら事後の非零確率は $(w_n/k)/q=O(\sqrt{w_n/k})$ にすぎない。従って全時刻で事後はほぼ確実に全変動収束する。

**仮定 (i)–(v)**　状態は直前の出力、初期状態は 0。核は現在状態と時刻に依存せず、固定した $\theta$ と行動列の下で観測は独立。行動を順に $(0,1]$ の二進区間に割り当て、区間内で同じ核を使えば、一様な事前学習でも各実験に正確率がある。評価は当該区間内の独立一様選択とする。生成・訓練事前を一致させ、予測と観測マスクの周辺化には厳密なベイズ則を使う。欠測観測の尤度因子は総和が 1 になる。未来行動は情報を漏らさない。付録 B の (iv) より強い一致性を示した。Fisher 情報の正則性は仮定していない。

### 固定性の範囲

時刻に応じて行動は変わるが、事前分布、行動集合、全ての核、方策は最初から固定される。最良値を得るのは初回 $Q_n$ 直前の部分列である。局所の $w_n$ を全体の誤差と同一視していない。二値で $c=1$ とすれば $t=\sqrt{w_n}$ で指定例の局所則がそのまま現れる。

一方、真の行が有限種類に限られる場合、ある $\eta>0$ が真の行の全ての正の成分の下界となる。$p_i>0$ の項では $q_i\ge s\eta$ および $\operatorname{Var}_\pi P_i\le E_\pi(P_i-p_i)^2\le\varepsilon$ より報酬への寄与は $O(\varepsilon)$。$p_i=0$ なら $q_i\le\varepsilon$ なので $q_i\log_2(1/q_i)$ 以下である。従って固定有限行動・固定有限出力・固定真値では $R=O(\varepsilon\log(1/\varepsilon))$、全て正なら $O(\varepsilon)$ であり、平方根の下界は生じない。原論文の (iv) の弱い収束解釈だけから一般に真値の一点質量の収束が従うわけでもない。

## 7　報酬そのものの最良定数を一変数に帰着する

本節以降は特記しない限り自然対数を使う。$D_k=\sup R\ln2/\sqrt{\varepsilon}$ と定め、$b>0$ について

$$
 f(x,b)=(x+b)\ln\frac{x^2+b}{(x+b)^2},\quad
 g(b)=\max_{0\le x\le1} f(x,b),\quad x_b=\operatorname{argmax}_{0\le x\le1}f(x,b).
$$

$b=0$ では $f(x,0)=0$ と連続拡張する。固定 $M=k+1$ での厳密な答えは

$$
 D_k=\max_{\substack{0<b\le1\\ kx_b\le1}}
 \frac{(1+kb)\ln(1+kb)+k g(b)}{\sqrt{kb(1+kb)}}. \qquad (7)
$$

ビット単位なら $D_k/\ln2$。各候補は真の行 $(1-kx_b,x_b,\ldots,x_b)$ と最後の $k$ 出力への決定的な代替を等重みで使い、$\varepsilon=kb/(1+kb)$ とすれば実現できる。

### 各出力での最大化

$r=(1-x)/(x+b)$ と置くと、$f_x$ とその $r$ 微分は

$$
 h=\ln\frac{1+br^2}{1+b}-\frac{2br(1+r)}{1+br^2},\qquad
 h_r=\frac{2b(1+r)(br^2-1)}{(1+br^2)^2}.
$$

$r$ は $x$ の増加につれ $1/b$ から 0 へ下がる。$h(0)<0$、$h(1/b)=-\ln b-2$ なので $b\ge\exp(-2)$ なら $x_b=0$、それより小さければ $(1/\sqrt b,1/b)$ の唯一の根から $x_b=(1-br)/(1+r)$ が決まる。局所最大点もこれだけである。

### 最大値の存在

$\delta=\varepsilon/(1-\varepsilon)$ と置く。任意の代替群を、その平均行に従って選んだ決定的な行に置き換えると、予測平均を保ち二次モーメントを同時に最大化できる。真の行 $x_i$、代替群の平均行を $\delta$ 倍した $b_i$ で

$$
 \frac{R\ln 2}{\sqrt\varepsilon}
 =\frac{(1+\delta)\ln(1+\delta)+\sum_i f(x_i,b_i)}{\sqrt{\delta(1+\delta)}},
 \qquad \sum_i x_i=1,\quad\sum_i b_i=\delta.
$$

$R\le H_2(q)\le\log_2 M$ で、$\delta=k$ で一様な決定的出力にすれば等号。従って $\delta>k$ は最適でない。第 3 節の極限は $\kappa\sqrt k$。一方 $b\downarrow0$ で $k$ 個に $x=c_*\sqrt b$ を配り残り一個に余りの真の質量と $b_i=0$ を置くと、この比は

$$
 \kappa\sqrt k+\sqrt{kb}\,[\ln(1+u_*)-1]+O_k(b).
$$

これは $f(c_*\sqrt b,b)=(c_*\sqrt b+b)[\ln(1+u_*)-2\ln(1+\sqrt b/c_*)]$ の展開である。角括弧は正なので、最大値は $\delta>0$ で達成される。

## 8　最大化する行の形の証明

### 接線による制約の除去

$T(d)=D_k\sqrt{d(1+d)}-(1+d)\ln(1+d)$ は $d>0$ で厳密に凹。最適な $\delta$ での接線の傾きを $B=T'(\delta)$ とする。全ての候補で $\sum_i f(x_i,b_i)\le T(\sum_i b_i)$、最適点で等号。よって同じ点は $\sum_i[f(x_i,b_i)-B b_i]$ を、$\sum x_i=1$ だけを等式制約として最大化する。以下、非負条件も保つ。

$x_i=b_i=0$ はあり得ない。微小な $b>0$ を入れると $-b\ln b-Bb>0$。また $b_i=0$ が二つあれば、真の質量を一つにまとめて空の項を作れる。従って $b_i=0$ は高々一つである。

### 曲率の計算

$0<x<1$、$b>0$ で $Q=x+b,\ m=(x^2+b)/Q,\ u=m/Q,\ z=1/m$ とする。$x,Q$ を独立変数とみた $f$ は $Q\ln[(Q-x(1-x))/Q^2]$。$Q$ に関する二階微分は $-[1+(1-z)^2]/Q<0$。$x$ の変化を 1 として二次形式を $Q$ の変化について最大化した値は

$$
 S=f_{xx}|_Q-\frac{(f_{xQ})^2}{f_{QQ}}
 =\frac{2-u}{m[m^2+(1-m)^2]}
 =(2-u)\frac{z^3}{1+(z-1)^2}.
$$

特に $x_b>0$ なら前節の根で $br^2>1$、$\ln u=2br(1+r)/(1+br^2)>1$ なので Hessian は負定値。最大化後の $g$ はここで $g''=f_{bb}-f_{bx}^2/f_{xx}<0$（今度は $x,b$ が独立）。$x_b=0$ の枝は $-b\ln b$ であり、境界で一階微分は一致する。よって $g$ は厳密に凹である。

**一つの $b_i$ がゼロの場合**　その項は $x_i>0$ であり、$f(x_i,0)=0$。そこに真の質量を出し入れできるから、他の全項は固定 $b$ での局所最大 $x_b$ にある。各 $b>0$ で $g'(b)=B$ より全て等しい。これが式 (7) の形である。

### 全ての $b_i$ が正の場合を除く

以下でこの場合が最適にならないことを示す。$b_i>0$ より $\partial_b f=B=\ln u+z-2$。$x_i>0$ の項では固定 $b$ での $\partial_x f=A$ が共通で、$D=B-A=(1-2x_i)z_i$ も共通。$x_i=0$ があれば片側条件 $\partial_x f=B-1\le A$ より $D\le1$。

真の行の正の成分が一つならそこで $x=1$、$B=-\ln(1+b)-1$。他の項に $b_j=1+b$ が必要となり $\delta>k$。二つ以上なら $D\ge0$ である。$D\le1$ の場合、正の全項で

$$
 u_i=\frac{4(z_i-1)}{z_i^2-D^2}\le\frac4{z_i+1}<2
$$

となる。任意の二項で $x$ を逆向きに変え、それぞれ $Q$ の変化を上記二次形式の最大点にすれば、二次変分は正となり矛盾する。

従って $D>1$、全 $x_i>0$。$u=\exp(B+2-z)$ として

$$
 D^2=z^2-4(z-1)/u,\qquad
 \frac{d}{dz}\,[z^2-4(z-1)/u]=2z(1-2/u).
$$

第 1 式の右辺は増加から減少に一度だけ転じ得るので、根は高々二つ。同一の根だけなら全ての $x_i$ および $b_i$ が等しく、$R\ln2=\ln(1+k\varepsilon)\le\kappa\sqrt{k\varepsilon}$ で第 7 節の下界に劣る。

### 二つの根の排除

$z_0<z_1$ なら $u_0>2>u_1$。$S_1>0$ の根は高々一項で、残り $k$ 項は $S_0<0$ の根である。$d=z_1-z_0>0$ とおくと両根の式から

$$
 u_1=\frac{4[(z_0-1)(1-\exp(-d))+d]}{d(2z_0+d)}\le\frac4{2+d}.
$$

ここで $\exp(-d)\ge(2-d)/(2+d)$ を使った。これは $0<d<2$ なら両辺の対数の微分比較で、$d\ge2$ なら自明である。$u_1>1$ の場合は $u_1^2-u_1\le4(2-d)/(2+d)^2\le2\exp(-d)$。$u_1\le1$ でも最後の上界は成り立つ。従って $1-2/u_0\le2-u_1$。

$x_j=(1-D/z_j)/2$ を各根での値とする。$z_1>z_0>1,\ D>1$ と先の $S$ の式より

$$
 \frac{x_0|S_0|}{(1-x_1)S_1}
 \le\frac{4(z_0-1)z_0^2}{[1+(z_0-1)^2](z_0+1)^2}<1.
$$

実際、左辺では $x_0=2(z_0-1)/[u_0 z_0(z_0+D)]$、$1-x_1=(z_1+D)/(2z_1)$ と $1+(z_1-1)^2\le z_1^2$ を使う。最後の分母と分子の差は $v=z_0-1$ として $v^4-3v^2+4>0$。$kx_0=1-x_1$ なので、一項を 1、他の各項を $-1/k$ の割合で動かす二次変分は $S_1+S_0/k>0$。これも最大性に反する。以上で式 (7) が示された。

## 9　全出力数で共通の報酬定数

### 決定的な真の行

式 (7) で $x_b=0$ の枝をまず調べる。$H(e)=-e\ln e-(1-e)\ln(1-e)$、$e=\varepsilon$ とする。比は $[H(e)+e\ln k]/\sqrt e$ であり、枝の制約を外した最大点 $\alpha_k$ は

$$
 (1+\alpha_k)\ln(1-\alpha_k)+\alpha_k\ln(k/\alpha_k)=0 .
$$

実際、導関数の符号は $\ln k-\ln[e(1-e)^{-1-1/e}]$ の符号である。$\ln[e(1-e)^{-1-1/e}]$ の導関数は $2/[e(1-e)]+\ln(1-e)/e^2>0$。従って解は一意。最大値は $-2\ln(1-\alpha_k)/\sqrt{\alpha_k}$ である。

さらに $\sqrt{k+1}$ で割り、$k$ を正の実数と見る。最大値の $k$ 微分の符号は、停留条件を代入すると

$$
 \alpha_k(1+1/k)+\ln(1-\alpha_k)
 =\alpha_k+\ln(1-\alpha_k)+(1-\alpha_k)^{1+1/\alpha_k}
$$

の符号である。右辺の各和の成分 $e+\ln(1-e)$ と $(1-e)^{1+1/e}$ はともに厳密に減少する。後者には $-\ln(1-e)<e/(1-e)$ を使えばよい。符号は $k=3$ で正、$k=4$ で負。整数ではこの二つを比較すればよい。$k=3$ での値は自然対数単位で $0.88$ より大きく、$k=4$ では小さい。$k=3$ の最適点は $b=\alpha_3/[3(1-\alpha_3)]>\exp(-2)$ なので制約内にある。

### 真の行が非決定的な枝

$t=\sqrt b\le\exp(-1)$、$A(t)=g(t^2)/t$ とする。次の弦による上界を使う。

$$
 A(t)\le 0.81-0.18t=:a .
$$

実際、$w=tr$ とすれば $1<w<1/t$ で根の方程式は $\ln[(1+w^2)/(1+t^2)]=2w(w+t)/(1+w^2)$。左辺から右辺を引いた式は $w$ について増加、$t$ について減少なので $w$ は $t$ とともに増える。$x=ct$ と書き、最大化した $(c+t)\ln[(1+c^2)/(c+t)^2]$ を $t$ で微分すると $A'(t)=2w(w+t)/(1+w^2)-2$。これは $tw\le1$ より増加し、$A$ は凸。端点 $A(0)=\kappa<0.81$、$A(\exp(-1))=2\exp(-1)$ を使えば上界を得る。

$s=1-e$ とする。$-\sqrt{s}\ln s\le1-s$ より式 (7) の候補を $\sqrt{k+1}$ で割ると

$$
 \frac{\sqrt{s}\,[A(t)-t\ln s/e]}{\sqrt{1+t^2s/e}}
 \le\frac{a\sqrt{s}+t}{\sqrt{1+t^2s/e}}<L,\qquad L=0.88.
$$

最後の真偽は有理数だけで確認できる。$(a\sqrt s+t)^2\le(a+t)(as+t)$。分母の二乗に $L^2$ を掛けて差し引き、$a(a+t)e+L^2t^2/e\ge2Lt\sqrt{a(a+t)}$ を使う。$0\le t\le3/8$ で $\sqrt{a(a+t)}\ge0.81+t/4$ なので、差は

$$
 (a+t)^2+L^2(t^2-1)-2Lt(0.81+t/4)
$$

以下。この凸二次式は両端で負である。よって全出力数での最大値は決定的な四出力で得られ、ビット換算で $1.271627909279279975\ldots$ となる。

### 二値に限った全域最良値

$k=1$、$b\le\exp(-2)$ では $g(b)\le\kappa\sqrt{b(1-b)}$。これは $f$ の対数の中身を $1+b(1-2x-b)/(x+b)^2$ と書けば従う。式 (7) の値は

$$
 \kappa\sqrt{\frac{1-b}{1+b}}+\sqrt b
 \le\kappa+\sqrt b-\frac{\kappa b}{1+b}<1.09 .
$$

右辺はこの区間で増加する。決定的な枝では $\alpha_1=0.241485141808811\ldots$ が許され、値は $1.12$ を超える。従ってビット単位では $D_1/\ln2=1.622879209662975376\ldots$。全 $M$ を通じた $R/\sqrt{(M-1)\varepsilon}$ もこの数を超えない。$M\ge3$ では四出力で得た共通係数に $\sqrt{3/2}$ を掛けてもこの数より小さいからである。

## 10　検証の範囲と再現方法

同じディレクトリの [verify_ph4_1106_sharp.py](verify_ph4_1106_sharp.py) を Python 3 で実行する。標準ライブラリだけで動く。[output.txt](output.txt) はその実行記録である。

- 確率と二次モーメントには有理数を使用する。対数は 2 の冪で区間を縮小し、逆双曲線正接の級数を幾何級数で挟む。平方根には整数平方根を用いる。印字する区間の両端は外向きに丸める。
- 二値例と多出力例では、観測後のベイズ更新から報酬を算出し、二次モーメント、エントロピー表示、閉形式との一致を検査する。根の符号および第 9 節の数値比較も区間演算で確認する。
- 固定計画では有限個の独立座標と残りの尾部を合わせて確認する。ここでは代数的な成功確率の有理近似も検査する。有限回の計算結果は極限の証明には用いていない。
- 原論文の仮定の確認は第 2、6 節、実験全体に対する最適化は第 3–5、7–9 節の解析による。ここで求めたのは真値に割り当てる事後質量に関する評価であり、時刻に対する一律の収束率を主張するものではない。

### 参照箇所

- [原論文の定理 4 と式 (6)](https://arxiv.org/pdf/2606.19476v1#page=6)、[付録 B](https://arxiv.org/pdf/2606.19476v1#page=16)、[付録 C.10](https://arxiv.org/pdf/2606.19476v1#page=25)。
- [12 月 20 日の変更](https://github.com/niparato/PaperHoles/commit/330f3f7862999f618cf430b67ec8e03d79f78827)。本稿の証明と計算は追加検証であり、原著者の主張と区別する。
