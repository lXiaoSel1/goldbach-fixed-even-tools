# 固定偶数的哥德巴赫工具笔记

**研究目标仍然开放。** 这里讨论每一个充分大的偶数 $N$ 能否写成两枚素数之和。最接近原式、可以拿去检查其他工作的三个量是同列二点和、低阶双合数配对数和一次除数权的有号尾项。本笔记记录各自的量词、可以调用的数学输入与尚未证明的条件。仅最后一个量另附完整的局部推导及复算。其余内部推导按纸面结果或假设明确区分，引用具体定理前应核对相应证明和原始依赖。

下文把按通常解析数论定理得到的纸面推论称作“常规输入”。借用项目版本 Dirichlet GRH、KC 双线性估计或尚未重新审定的预印本时另行标明。无一处把数值模型当成真素数分布。各类比例的分母不同，不能相加或当成研究完成度。

## 先按要估的量选工具

$L=\log N$，$I=[N/4,3N/4]$，$H=N/(2L)$。写
$$
 D(k)=\prod_{p>2,\ p\mid k}\frac{p-1}{p-2},\quad
 S=2D(N)\prod_{p>2}\big(1-(p-1)^{-2}\big),\quad U=SH/L.
$$
乘积只取素数。$G_N$ 是 $x+y=N$ 且 $x,y\in I$ 的有序素数对数目除以 $U$。两个素数可以相同。旧文献的半奇异级数归一 $H_N=SN/(2L^2)$ 与此处 $U$ 数值相同，旧文献中按全段或严格中央三分之一计数时，分子并不相同。

| 所需工具 | 常规输入下的纸面结果 | 足够推出指定偶数有解的条件 |
|---|---|---|
| 真素数同列二点和 | 上极限 $\le(144/37)(1+10^{-12})<3.892$ | 最终 $\le1.0001$ 足以给 $G_N>.06$ |
| 两侧各取二或三素因子的加权配对 | $\liminf D_{23,N}>7.58278375$，约为模型的 77.516% | 最终 $D_{23,N}\ge.99335s^2$ 给 $G_N>.00045$ |
| 两侧各取 2 至 4 枚大素因子的无权配对 | 按该项自己的归一，$d_N>.87560$ | $d_N\ge.96764$ 给正表示数 |
| 一次除数权 | $G_N+2B_N+E_N=2+o(1)$ | $\limsup(2B_N+E_N)<2$ 即可 |
| 完整补数与斜率 | 若全段无表示，许多 $p+kq=N$ 行超出各自基准的 1.3333347 倍 | 对每个充分大 $N$ 排除如此大批量的同时超额 |

上表的最后一列都还缺相应的逐偶数证明。只在平均意义下成立的估计可能允许少数孤立偶数例外。

## 1　同列二点上界及原点判据

记 $P(x)=1_{\mathbb P}(x)\log x$。对正整数列号 $b$ 取 $X_b=N/b$，$u_b=\log X_b/L$。只取下列五带，分点归右，末端也取。令 $w_b=1_{P^-(b)>N^\rho}$，$P^-$ 为最小素因子。

| $u_b$ | $[.001,.05)$ | $[.05,.25)$ | $[.25,.4)$ | $[.4,.46)$ | $[.46,.49]$ |
|---|---|---|---|---|---|
| $\rho$ | .0009 | .005 | .002 | .0009 | .0002 |

令 $I_b=[X_b/4,3X_b/4]$。对其子区间 $J$，令 $K_b(J)$ 为 $J$ 中素数 $a$ 的个数，$M_b(J)=\sum_{a\in J,\ a\ {\rm prime}}P(N-ab)$。省略区间时取整个 $I_b$。写
$$
 C_N=\sum_b w_bu_bK_b,\qquad
 T[\lambda,\mu]=\sum_b\frac{w_bu_b}{K_b}
 \sum_{\substack{a,a'\in I_b\ {\rm prime}\\a\ne a'\\
 \lambda\le2|a-a'|/X_b\le\mu}}P(N-ab)P(N-a'b).
$$
内和按有序对取，$T_N=T[0,1]$，表中比值是 $T_N/(S^2C_N)$。

**已得到的上界。** 令 $c_*=144/37$、$\epsilon=10^{-12}$。固定任意 $\eta,A>0$。用普通最大型 Bombieri–Vinogradov 定理处理首矩，结合乘积色散和线性上筛，纸面推导给出
$$
 \sum_{b:w_b=1}\ \sup_{J\subseteq I_b\ \mathrm{interval}}
       [M_b(J)-(c_*+\eta)SK_b(J)]_+\ll_{\eta,A} NL^{-A},
$$
$$
 \frac{T[\lambda,\mu]}{S^2 C_N}
 \le(c_*+\eta)(1+\epsilon)\big((1-\lambda)^2-(1-\mu)^2\big)
       +O_{\eta,A}(L^{-A}).
$$
每列可选择自己的区间，控制的是正超额的总和。间距两个端点 $0\le\lambda\le\mu\le1$ 为所有列共用，可随 $N$ 移动。间距落在 $[0,.000005]$ 或 $[.997,1]$ 的合计费用最终小于基准的 .000076，不能据此删掉中间间距。

**分布水平的限制。** 固定 $1/2<\theta<37/72$，水平 $D=N^\theta$ 用于可按指定长度分成两段的有号筛权。对整体乘积盒，素数轴 $a\asymp V$，$N^{.0009}\le V\le N^{.494}$，另一轴 $b\in[M,1.01M]$，$MV\asymp N$，整盒 $N/4\le ab\le3N/4$。取 $\delta=\min(.0002,(37/72-\theta)/10)$，$Q=VN^{-\delta}$，两个模数因子分别至多 $Q,D/Q$。大模数盒记因子尺度为 $P_0,R_0$。同时使用 $V/P_0\ll N^{\theta-1/2+\delta}L^{B_0}$ 和 $VR_0\le N^{\theta+\delta}$，三线性估计的关键相对指数上限为
$$
 \tfrac95(\theta+\delta-37/72)+o(1),\qquad
 -1+\tfrac{15}8(\theta+\delta)+o(1).
$$
两者均须严格负。用 $z=\sqrt D$ 的线性上筛得到 $2/\theta$。先为每个固定余量选好 $\theta$，取 $N$ 的上极限后才把余量送零。没有证明 $\theta=37/72$ 或超过平方根的任意模数绝对和。第一端真素数仍按 $ad\le N^{.4984+o(1)}$ 处理，固定精度的 $1+\epsilon$ 不能删去。三线性输入可对照 [Bettin–Chandee](https://arxiv.org/abs/1502.00769v1)。这里的具体应用与常数另需上述分解。

**为什么 1.0001 足够。** $C_N\le236H$，首矩与 $S C_N$ 的相对差至多 $\epsilon$。对角项因 $\min K_b\gg N^{.001}/L$ 可忽略。于是
$$
 \sum_b\frac{w_bu_b}{K_b}(M_b-SK_b)^2=T_N-S^2 C_N+\xi_N S^2 C_N,\qquad
 |\xi_N|\le3\epsilon.
$$
用第 2 节的单边二、三因子权，最小坐标只保留 $[.001,.49]$。其真实归一化量和模型量记作 $A',s'$。若 $b$ 为素数，权 $V(b)=4u_b(1-u_b)$。若 $b=pq$ 且 $p<q$ 为素数，$v=\log p/L\ge u_b$，$t=\log q/L$，取 $V(b)=8u_bv-2(1-2t)_+^2$。其余列置零。这些权非负且正值只在 $w_b=1$ 上。因
$$
 A'=\sum_b V(b)M_b/(SH)+o(1),\quad
 \sum_bV(b)K_b=(s'+o(1))H,\quad \sum_b V(b)^2K_b/u_b<9.5H,
$$
二点门槛和柯西不等式将 $A'$ 限在 $s'+.476+o(1)$ 以下，其中 $\sqrt{9.5\cdot236\cdot.000101}<.476$。平衡二因子裁掉的模型量为 .04，真实代价至多 $.16+o(1)$。结合 $s'\le3.128-.04$ 以及第 2 节中的 $3.7931$，得到 $G_N\ge.0691+o(1)>.06$。这个推论不依赖项目 GRH。将粗列指示任意换成无界权、忽略平方对角或改变最小因子分界均需重证。

**换位与修正。** 三个真素因子 $d,a,p$ 的独立区间长度与下端同阶，整盒 $dap\in I$，三轴指数在五带范围内且三种补列都合格。若 $3\nmid N$，按三轴非零模 3 类分盒，只看 $dap\equiv-N\bmod3$。取 $S_*=(1+1_{3\nmid N})S$。对固定 $d$ 和 $[0,1]$ 权 $f(p),g(a)$，令 $\alpha,\beta$ 是相应素数轴上的平均，则
$$
 \mathbb E_{a,p}\frac{P(N-dap)}{S_*} f(p)g(a)
 \le \frac4{1-\log d/L}
   \left(\alpha\beta+\tfrac13\sqrt{\alpha(1-\alpha)\beta(1-\beta)}\right)+o(1).
$$
各轴可轮换。若 $d\mid N$，真值为零。给 $V(ap)$ 加权时用非负性乘以盒上确界。仅凭 $d$ 是最小因子不能保证盒内 $V$ 变化小。设 $s_0=\min(a,p)$、$t_0=\max(a,p)$，还须注意 $s_0<t_0$ 与 $s_0^2t_0\ge N$ 两个指示。跨越后者可从零跳至约 .64。分界带合计归一影响趋零，这与逐盒连续是不同命题。

令 $r_b=M_b/(SK_b)$。上述区间总上界排除 $r_b\ge3.92$ 的列占有正比例总质量，具体为 $\sum_{w_b=1,r_b\ge3.92}M_b\ll_A NL^{-A}$。旧模型振幅 $400/101$ 因而被排除。[一次核笔记](LINEAR.md)给出振幅低于 3.306 的另一对照，通过相应数值上限仍能产生超过 .00157556 的二点归一超额。该对照只复用给定产品的同一次抽样，不保留所有真素数支撑。单素标记的抵消仅限 $a\le N^{.505}$，合数标记也只比较 $q\mid m,\ q\le N^{.505}$ 的指定整除类及相应精度。

## 2　将低阶因子配对用于原问题

**有序因子坐标。** 对平方自由数 $y=\prod_{i=1}^m p_i$ 取 $p_i$ 递增，$t_i=\log p_i/\log y$。模型在 $\sum t_i=1$ 的有序单纯形上用 $d\nu_m=dt_1\cdots dt_{m-1}/\prod_i t_i$，素数原子质量为一。对 $f\in C^{1,1}[0,1]$ 取 $F_f(\mathbf t)=\sum_A(-1)^{|A|}f(\sum_{i\in A}t_i)$，其中 $A$ 遍历所有下标子集。模型恒等式为 $\int F_f\,d\nu=-f'(0)$ 及 $\int F_f F_g\,d\nu=\int_0^1 f'g'$。取 $(1-2t)_+^2$ 时，偶数阶从四阶起全部为零，奇数高阶能变号。二、三阶权是
$$
 c_2(u,v)=4uv,\qquad c_3(u,v,w)=8uv-2(1-2w)_+^2,\qquad
 s=2+4\log2-\pi^2/6 .
$$
此处为平方截断形状。[一次核](LINEAR.md)用 $(1-2t)_+$，消失的阶数不同。

* **一端为真素数。** 在 $x+y=N$ 且 $x,y\in I$ 内，要求 $x$ 素、$y$ 有两或三枚互异素因子，最小坐标至少 $1/1000$。分别按 $c_2,c_3$ 计数除以 $U$ 得 $A_2,A_3$，模型对应积分为 $s_2,s_3$。有 $G_N+A_2+A_3>3.7931$。若另证 $A_2+A_3\le1.2(s_2+s_3)$，则 $G_N>.051$。
* **两端均为合数。** 令 $C_\xi$ 只在平方自由的二、三因子数上取上述权，最小坐标至少 $\xi=2^{-44}$，其余置零。两数均与 $N$ 互素。令 $D_{23,N}=U^{-1}\sum_{x+y=N,\ x,y\in I}C_\xi(x)C_\xi(y)$。按极限测度的合数行上筛，真素数边际至多 $3.9998\nu$。配合标记和交叉投影得到表中下界。逐个标记小坐标给表中充分条件，模型分母是未截断的 $s^2$。极限测度支配不能逐个套到离散整数上。
* **不用上述权。** 另令 $D$ 计两端各有 2 至 4 枚素因子且最小素因子均至少 $N^{1/8}$ 的有序对，含重数。$v$ 是有序二、三、四阶单纯形在每个坐标至少 $1/8$ 的总质量，约 3.46437。此时 $d_N=D/(v^2U)$，适用上表第三行。只取中央子区间时须把 $U$ 中的 $N/2$ 换为该区间长度，长度至少 $N/(4L^{A_0})$，$A_0$ 固定。
* **反射大除数。** 令 $\psi(n)=1_{N^{.1}\le n\le N}(\log n/L)C_\xi(n)$，$\lambda=\mu*\psi$，$Q=\sqrt N/L^{B}$，$B$ 充分大，$R(n)=\sum_{d\mid n,d>Q}\lambda(d)$。则 $D_{23,N}=(\int C_\xi\,d\nu)^2+\sum_{x+y=N,\ x,y\in I}R(x)R(y)/U+o(1)$。两边除数同时在 $(Q,N^\theta]$，固定 $1/2<\theta<17/33$ 的中央部分为 $o(U)$。平滑权 $F,G\in C_c^8$ 时，同一整数先合并除数项 $K_F(n)=\sum_{d\mid n}\lambda(d)F(\log d/L)$。反射积绝对和为 $O_{F,G,\xi}(U)$，限制 $P^-(xy)\le N^\tau$ 后为 $O_{F,G,\xi}(\sqrt\tau U)$，$0<\tau<1$。这两个绝对估计不适用于任意硬截断。

## 3　行超额和指定余类

**反推漏点。** 如果全段没有有序素数对，存在固定 $a,c>0$ 使至少 $cN^a$ 个不同的 $N^a<k<N^{1-a}$、$(k,N)=1$ 满足
$$
 \#\{p+kq=N:\ p,q\ \mathrm{prime}\}>
 1.3333347\,\frac{SD(k)N}{kL\log(N/k)} .
$$
这里 $k$ 可以是合数。核心是把非负平方权放在完整补数 $N-p$ 上，在区间 $[.200,.240)$ 分 20 段标记一枚素因子，用重叠部分改进仅用完整补数得到的 $4/3-\varepsilon$。若只知某个中段窗口中双素数过少，基准中的 $N$ 要换成相应窗长。另一种直接做法先除掉权因子再展开 $\Lambda$，使用
$$
 \sum_{\substack{d\mid m\\d>X}}\Lambda(d)W(m/d)=
 \sum_{a\mid m}\beta_a
 \left(\log(m/a)-\sum_{\substack{d\mid m/a\\ d\le X}}\Lambda(d)\right),
 \qquad W(k)=\sum_{a\mid k}\beta_a.
$$
带大素因子标记的这个版本可取比值 1.28768816，保留单独选定的斜率区间。两个数字均表示必要的超额，无法给出其发生概率。

**指定余类的乘积均值。** 取 $X$ 为大整数，固定 $j\ge1,\ 0<\epsilon<1/72$，$\sqrt X\le V\le X^{37/72-\epsilon}$，$MV\asymp X$。在相互独立的区间上 $m\in[M,1.01M]$，$n\asymp V$，整盒 $mn\le3X/4$。两列系数分别受 $\tau(m)^j,\tau(n)^j$ 控制，第二列 $\beta_n$ 支撑于平方自由数，且对任意固定 $B_0,A_0>0$、非主原始特征 $\chi$ 的导子 $\le(\log X)^{B_0}$ 及 $u\le X^2$，有 $\sum_{(n,u)=1}\beta_n\chi(n)\ll V(\log X)^{-A_0}$。给定 $A>0$ 后取 $B$ 充分大，则
$$
 \sum_{\substack{q\le V/(\log X)^B\\(q,X)=1}}\tau(q)^j
 \left|\sum_{m,n}\alpha_m\beta_n
 \left(1_{mn\equiv X\bmod q}-\frac{1_{(mn,q)=1}}{\varphi(q)}\right)\right|
 \ll X(\log X)^{-A}.
$$
第二列可取真素数指示。这里指定一个反射余类，不能让每个模数分别挑最坏的余类。它与第 1 节的两段分解筛权是不同的命题。

## 4　可直接复算的旧判据

* **四点阻尼。** 取 $F(t)=\sum_{p\le N-2,\ p\ \mathrm{prime}}(-t)^{\Omega(N-p)}$，$T(u)=-F(u/\log L)/(Uu/\log L)$，$c=\log(9/8)$。令 $W=4T(c)-6T(2c)+4T(3c)-T(4c)$，$P_1$ 计全范围内 $N-p$ 为素数的行。尾部估计给 $-10657/3359232-o(1)\le W-P_1/U\le2465/3359232+o(1)$。若能在每个大漏点证 $W\ge.001$ 就足够。该单侧估计未知。
* **Möbius 反射。** 只取 $p<N$ 素、$p\nmid N$、$n=N-p>1$。记 $T_e=\sum_{e\mid n}\log p\,\mu(n)$，$U_0=T_1$，$\Delta_e=T_e-U_0/\varphi(e)$。每个固定 $A\ge1$ 先选充分大 $B$，$X=\sqrt N L^B$。任意固定 $a$ 有
$$
 \sum_{n\ {\rm prime}}\log p\log n
 = S(N-U_0)+\sum_{\substack{e\le X\\(e,N)=1}}
 \mu(e)(\log e-aL)\Delta_e+O_{A,a}(NL^{-A}).
$$
等号 $e=X$ 属有号一侧。仍缺指定 $N$ 的单侧抵消，粗略去符号不足。
* **允许半素数时。** 沿用 [Guo 等预印本 v1](https://arxiv.org/abs/2612.04463v1) 的筛估计、补充积分和配套误差控制，少端改权的纸面推论给出多于 $1.49\cdot10^{-7}U$ 个不同素数 $p$，使 $N=p+rq$，$q$ 为素数，$r=1$ 或为素数且 $r\le q^{34559/49374}$。未重新证明该文全部输入。该结论允许 $r>1$。另在 $P^-(N-p)\ge N^{1/(1+e)}$、$1\le\Omega(N-p)\le2$ 的行，素数及半素数合计大于 $.014U$。若半素数数目减素数数目逐点不超过 $.013U$，就会得到正的素数数目。平均估计保留了例外偶数。

## 5　红二与项目依赖

**公开题面可以怎样合成。** 对偶数 $N\ge4$ 记 $B(N)$ 为以下两类和均满足同一个上界。取 $0\le l\le u\le N$，$1\le q,d\le\log(N+2)$，$0\le r<q$，$0\le t\le1$。在 $l<p\le u,\ p<N$ 的素数中限 $p\bmod q=r,\ d^2\mid N-p$，置 $m=(N-p)/d^2$。分别求 $\mu(m)t^{\Omega(m)}$ 和 $(-t)^{\Omega(m)}$ 的和，绝对值均须 $\le\pi(<N)/\log\log(N+16)$，外权为一。

[蓝组源码](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/8d11e31de3b785b146854c2d5013bc02fec9c500/lean/Conjectures/Goldbach/LiouvilleReflectedMoments.lean#L35331-L35349) 给充分大的偶数通过 $B(N)$ 的声明。[红二题面](https://www.goldbach.tech/api/v1/tasks/L-goldbach-liouville-red2-missed-target) 要求任何无表示偶数必不通过 $B(N)$。[公开组装证明](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/8d11e31de3b785b146854c2d5013bc02fec9c500/lean/Conjectures/Goldbach/Red2BlueReduction.lean#L1-L31) 同时要求两项输入。蓝组证明引用项目的零点结论，引用时须核其版本与依赖。本文没有红二证明，也没有从存在某起点推出任意有限计算能覆盖起点以下的全部偶数。

**五次根粗筛的范围。** 改用严格窗 $N/3<p<2N/3$，$P^-(N-p)>N^{1/5}$，记候选数为 $M$。设 $\Lambda_\mathrm{par}$ 为这些行上 $(-1)^{\Omega(N-p)}$ 之和，$T_3$ 为恰三因子数，因子按重数计，则两倍素数补数的数目为 $M-\Lambda_\mathrm{par}-2T_3$。候选数下界本身不能隔开这两笔。首带之后的局部题只比较 $N^{.20002}<u\le N^{1/4}$、$N^{5/12}<uv\le\sqrt N$、$(uv,N)=1$、$N/3<uvw<2N/3$、$u<v<w$ 均素时的总计数与模型，要求差的上侧为 $o(M)$。它没有处理所有三因子或每个子盒。

## 6　使用项目 Dirichlet GRH 或 KC 输入时

这些工具明确保留额外依赖。可按 [KC 双线性声明](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/8d11e31de3b785b146854c2d5013bc02fec9c500/lean/Conjectures/Goldbach/KcTargetThm26BilinearV2.lean#L5) 和 [扭和接口](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/8d11e31de3b785b146854c2d5013bc02fec9c500/lean/Conjectures/Goldbach/KcTargetThm113Powers/PowersSharp/TwistedPrimes.lean#L82) 核原始假设。主声明中的无零区或上游推导的替代条件、内部扭和估计均须落实。

1. **带标记列。** 先固定 $0<\alpha<\beta<1/2$ 和精度 $D>0$，再选足够大的固定 $k=k(\beta,D)$。取 $L^\alpha\le\lambda_1$，$\lambda_{i+1}\ge7\lambda_i$，$\lambda_k\le L^\beta$，各带 $e^{\lambda_i}<p_i\le e^{2\lambda_i}$ 各取一枚素数 $p_i\nmid N$，$a=\prod_i p_i$。对任意区间 $J\subset I$，记 $K_z$ 为使 $N-az\in J$ 的 $a$ 数目，$T_z$ 为其中 $N-az$ 是真素数的对数权和。则 $\sum_{z\ge1,(z,N)=1}|T_z-\mathfrak S_{Nz}K_z|\ll NL^{-D}$，其中 $\mathfrak S_m$ 是按 $m$ 计算的奇异级数。可用任意有界末列权。不能把 $k$ 置零。
2. **带外投影。** 对 $\log p$ 在 $[L^\alpha,L^\beta]$ 的完整二倍带删去带内素因子，保留整个带外整数和各带含重数的因子个数。对 $(m,N)=1,\ m\in I$，权 $L1_{\mathbb P}(N-m)$ 与 $\mathfrak S_{Nm}$ 在此投影上的总变差除以 $N/2$ 趋零。固定 $0<\gamma<1/2$，任意筛去一批 $p\le e^{L^\gamma},p\nmid N$ 后，空带质量主因子 $\prod_p(1-1/(p-1))$。空带仍可能含素数原子，整段绝对误差不能保证该稀薄层的相对精度。
3. **固定增长余类。** 固定 $0<\gamma<1,\ 0<\eta<1/2$，$e^{L^\gamma}\le A\le N^{1/2-\eta}$，$Z=N/A$，$Z<q\le2Z$ 且 $(q,N)=1$。数 $I$ 内 $x\equiv N\bmod q$ 的素数，主量 $N/(2L\varphi(q))$。普通模数的误差绝对和为 $o((\varphi(N)/N)N/L)$，只取素数模数时另有 $o(N/(L\log Z))$。后一个量级需单独证明。商 $(N-x)/q$ 仍在 $[A/8,3A/4]$。
4. **有限平移。** 对固定 $A,D,E>0$，可选有限个 $0<h_i<N^{1/4}$ 的偶数。除 $O(NL^{-A})$ 个例外外，每个 $q\in[N/3,2N/3]$ 的真素数可表示为 $q=h_i+az$，在同一 $z$ 上对任意 $B\subset[.9a,1.1a]$、长度至少 $a/L^D$ 的区间，带标记 $a'\in B$ 的 $P(N-h_i-a'z)$ 平均值为 $\mathfrak S_{(N-h_i)z}+O(L^{-E})$。两素数之和为 $N+(a-a')z$，还需要 $a=a'$。
5. **任意正步长。** 仅按项目 Dirichlet GRH 加经典工具。整数 $d\ge1$，实数 $Z\ge C L^2$，$dZ\le N/8$，$C$ 为充分大绝对常数。每个方向分别有 $\gg Z$ 个 $Z\le z\le2Z$ 使 $N\pm dz$ 在中央段有 $\gg S_d N/L^2$ 个有序双素数表示。$S_d=d\,\#\{r\bmod d:(r,d)=(N-r,d)=1\}/\varphi(d)^2$。没有选定 $z=0$。
6. **平移 Gram 矩阵与频率。** 固定 $0<\beta<1/2$，$\beta<\eta<1-\beta$，去掉 $e^{L^\eta}$ 以下小因子定义粗权，取标记 $\le e^{3L^\beta}$ 且与 $\prod_{p\le L/10}p$ 互素，同一平移取该乘积的倍数、尺度 $N^{1/5}$，按固定光滑权平均。异标记相关可以消去，同标记反射项仍保留原素数对差。另按项目全特征前缀估计，半径 $Q/N$、有理分母 $\le Q=e^{L^\beta}$ 的宽主弧可在四点矩形中删除，逐行删除须行长参数 $A\le N^{1/2-\delta}$，$\delta>0$ 固定。全权加性能量界限制异常集的分布，无法排除单个例外。

## 使用范围

这里整理的是研究笔记。文中引文用于定位输入和公开声明，后续组合、数值与反例模型的责任归本笔记。未作优先权或证明库验收结论。需要逐步检查一次核时，见 [推导与反验](LINEAR.md)、[纯整数及有理数复算](check_linear.py)和[输出](linear-check.json)。
