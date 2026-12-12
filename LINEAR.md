# The linear divisor weight at a fixed even integer

This note separates an arithmetic identity, a limitation of a particular upper bound and a test distribution. The three statements have different hypotheses. No estimate for the actual signed tail sufficient for Goldbach is obtained.

## 1. Normalization and identity

Take any sequence of even integers $N\to\infty$. Put $I=[N/4,3N/4]$, $L=\log N$, $H=N/(2L)$,
$P(x)=1_{\mathbb P}(x)\log x$ and
$$
 S=2\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)
 \prod_{\substack{p>2\\p\mid N}}\frac{p-1}{p-2}.
$$
Define $G_N$ as the number of ordered prime pairs in $I$ with sum $N$, divided by $SH/L$. Fix a sufficiently large constant $B_0$ and let $R=\sqrt N/L^{B_0}$. The three other quantities are
$$
 D_R(m)=\sum_{d\mid m}\mu(d)(1-\log d/\log R)_+,
\quad B_N=\frac1{SH}\sum_{\substack{a\le b\ \mathrm{prime}\\ab\in I}}
 \frac{\log a}{L}P(N-ab),
\quad E_N=\frac1{SH}\sum_{\substack{m\in I\\\Omega(m)\ge3}} P(N-m)D_R(m).
$$
The semiprime sum includes squares and has no lower cutoff on $a$. The function $\Omega$ counts multiplicity. The identity is
$$
                   G_N+2B_N+E_N=2+o(1).                                      \tag{1}
$$

**Inputs.** Use the ordinary maximal Bombieri–Vinogradov bound on prime sums in reduced classes, with fixed arbitrarily large logarithmic saving up to $R$ after choosing $B_0$. Use the classical prime number theorem with a zero-free-region error for the Möbius sum, and the two-linear-form Selberg upper sieve. All limits keep the even integer fixed inside each sum.

**Whole sum.** For $d\le R$ not coprime to $N$, a reflected prime would have to be at most $R$, outside $I$. For the other $d$, maximal distribution in the class $N\bmod d$ gives
$$
 \sum_{m\in I} P(N-m)D_R(m)=
 \frac{N}{2\log R}\sum_{\substack{d\le R\\(d,N)=1}}
          \frac{\mu(d)}{\varphi(d)}\log(R/d)+o(SH).
$$
Changing the von Mangoldt weight to $P$ costs $O(R\sqrt N L^2)$ in total. Endpoint rounding is smaller. Write the summand coefficient as $(\mu(n)/n)*b_N$. At a prime dividing $N$ the local coefficients of $b_N$ are $p^{-j}$ at exponent $j\ge0$. At a prime not dividing $N$ they are $1$ at zero and $-p^{-j}/(p-1)$ at $j\ge1$. Thus
$$
 \sum b_N(n)=S,\qquad \sum |b_N(n)|\ll S,\qquad
 \sum |b_N(n)|\log n\ll S\log L.
$$
For the last estimate the primes outside $N$ give a convergent sum. For the others split $\sum_{p\mid N}\log p/(p-1)$ at $L^2$ and use $\sum_{p\mid N}\log p\le L$. The prime number theorem gives $\sum_{n\le y}\mu(n)\log(y/n)/n=1+o(1)$, a bounded function for $y\ge1$. The contribution of $b_N$ beyond $\sqrt R$ is $O(S\log L/\log R)$ by the log moment. On the remaining segment $y\ge\sqrt R$. Consequently the normalized whole sum is $L/\log R+o(1)=2+o(1)$.

**Separating the layers.** A prime $m$ has $D_R(m)=1$. If $m=ab$ with $a\le b$ prime, $b\ge\sqrt N/2>R$, giving $D_R(ab)=\min(1,\log a/\log R)=(2+O(\log L/L))\log a/L$ uniformly, even through $a=R$. The upper sieve on $b,N-ab$ gives $\sum_b P(N-ab)\ll SN/(aL)$ for fixed prime $a\le\sqrt N$ coprime to $N$. Indeed the variable has length comparable to $N/a\ge\sqrt N$, the two forbidden residues are distinct away from primes dividing $aN$, and the local product is $O(S)$ uniformly in prime $a$. When $a\mid N$ the sum vanishes. Now $\sum_{a\le\sqrt N,\ a\ \mathrm{prime}}\log a/a\ll L$ gives $B_N=O(1)$. The same upper sieve gives $G_N=O(1)$, so replacing prime logarithms by $L$ in the prime layer costs $O(1/L)$ after normalization. This proves (1) without summing any asymptotic expansion over all factor counts.

A sufficient condition is $\limsup(2B_N+E_N)<2$. The independent integral benchmark for $B_N$ is $\int_0^{1/2}du/(1-u)=\log2$. Conditional on $B_N\le\log2+o(1)$, one still needs a strict saving below $2-2\log2$ in the tail. A positive allowance on $B_N$ reduces this margin by twice the allowance.

## 2. Why the uniform positive-part estimate is too expensive

For $m$ ordered, distinct factor coordinates $0<u_1<\cdots<u_m$, $\sum u_i=1$, put
$$
 d\nu_m=\frac{du_1\cdots du_{m-1}}{\prod_i u_i},\qquad
 F_f(\mathbf u)=\sum_{A\subseteq[m]}(-1)^{|A|}f\left(\sum_{i\in A}u_i\right),
 \qquad f(t)=(1-2t)_+ .
$$
Write $F=F_f$, $F_+=\max(F,0)$ and $F_-=\max(-F,0)$. On fixed separated interior boxes this is the limiting shape of $D_R$. No interchange of the true full arithmetic tail with these integrals is assumed.

For odd $m\ge3$, pair complementary subsets and use $f(t)-f(1-t)=1-2t$. The resulting difference of order $m$ vanishes. For $m=4$, first difference in the two smallest coordinates $a,b$ together. The resulting nonnegative trapezoid at $s$ is supported on $1/2-a-b<s<1/2$. The two positive terms at $0$ and $1-a-b$ vanish, leaving $F\le0$.

For degree $m$ the integral of $F_f$ is the coefficient of $z^m$ in
$$
 \frac{\sin(\pi z)}{\pi}\int_0^1 -f'(t)\left(\frac{1-t}{t}\right)^z\,dt .
$$
Indeed, for $f(t)=t^k$ with $k\ge1$, inclusion and exclusion retains only monomials involving every variable. Integration on the full simplex followed by division by $m!$ gives $(-1)^m k\sum_{j_1+\cdots+j_m=k,\ j_i\ge1}1/(m!\prod j_i)$. This equals $[z^m](-1)^k k\binom zk$, also the beta integral on the right. Constants vanish. Approximate the step derivative by bounded Bernstein polynomials and integrate. The bound $|F_f|\le2^{m-1}\|f'\|_\infty\min_i u_i$ is integrable for fixed $m$ since the smallest coordinate cancels one reciprocal factor and the remaining integrals near zero grow at most as a power of its logarithm.

For the linear shape, putting $x=t/(1-t)$ in the integral gives $1+2z\int_0^1 x^{-z}/(1+x)\,dx$. With $\eta(s)=\sum_{n\ge1}(-1)^{n-1}/n^s$, coefficient extraction gives
$$
 I_6=\int F\,d\nu_6=2\eta(5)-\frac{\pi^2}3\eta(3)+\frac{\pi^4}{60}\log2.
$$

**The missing negative mass.** Write the six coordinates as $a\le b\le c\le d\le e\le f_6$. Restrict to $0\le t=1/2-f_6\le b$. In the trapezoid after differencing in $a,b$, the two remaining subsets hitting its interior are $\{f_6\}$ and $\{c,d,e\}$, apart from boundary equality. In fact $f_6+c\ge1/2$ and $d+e\le1/2-a-b$. Both terms are negative, giving $F=-4\min(t,a)$. Put $s=c+d+e=1/2+t-a-b$. Integrating those three coordinates at fixed $s$ gives $P_3(b/s)/s$, where
$$
 P_3(w)=\int_w^{1/3}\frac{\log((1-2x)/x)}{x(1-x)}\,dx
$$
for $0<w\le1/3$, and zero above. This follows by setting $c=sx$ and integrating $d$ from $c$ to $(s-c)/2$. The restriction $e\le f_6$ follows from $e\le s-2b$ and $t\le b$.

Use $1/f_6\ge2$. On $t\ge a$ set $t=a+br$, then $0\le a\le b(1-r)$. On $t<a$ set $t=a-br$, then $br<a\le b$ and $\int_{br}^b(a-br)\,da/a\ge b(1-r)^2/2$. In both regions substitute $w=b/s$, with $s=1/2-(1\mp r)b$. It follows that
$$
 \int F_-\,d\nu_6\ \ge\
 4\int_0^{1/3}wP_3(w)\int_0^1
 \left(\frac{1-r}{(1+(1-r)w)^2}+
       \frac{(1-r)^2}{2(1+(1+r)w)^2}\right)dr\,dw .
$$
The first inner term integrates to at least $1/2-2w/3$ by the tangent bound for $(1+y)^{-2}$. The second integrates to at least $3/50$. Exchanging the outer integrals gives the weight $(28/25-8x/9)/(1-x)\ge28/25$ multiplying $x\log((1-2x)/x)$. Direct integration gives
$$
 C_0=\int_0^{1/3}x\log((1-2x)/x)\,dx=(\log3-2/3)/8,\quad
 \int F_+\,d\nu_6\ge I_6+\frac{28}{25}C_0.
$$
With the uniform coefficient $144/37$, the cost of this positive-part majorant exceeds $0.63854016$. The available margin at the independent benchmark is below $0.61370564$. Keeping only $C_0$ in place of $28C_0/25$ gives a lower estimate below the margin and would be inconclusive.

The coefficient refers to a specific sieve application. In each fixed separated six-prime box take the least prime as the short variable, group the other five into one column and let $\xi>0$ be a fixed lower bound on all exponents. The short variable has exponent at most $1/6+o(1)$. In the two-factor modulus argument take $\delta=\min(0.0002,(37/72-\theta)/10,\xi/2)$ for fixed $1/2<\theta<37/72$. The short-axis saving remains a fixed power. The loss from changing unit means or deleting primes dividing $N$ is paid with the fixed lower bound $\xi$. One can first restrict to finitely many interior boxes and then exhaust the simplex in the **model integral**. The obstruction concerns using the same upper coefficient times the positive part on each box. It gives no lower bound on $E_N$ and leaves signed cancellation entirely undecided.

## 3. A smaller amplitude passes the numerical column cap

This is a diagnostic for a surrogate distribution. Work on the sorted three-coordinate simplex with all coordinates at most $0.48$. Let $v$ denote its $\nu_3$ mass and $\lambda=1/(2v)$. Set
$$
 R_0(u)=1_{[.04,.48]}(u)\log\frac{.48}{.52-u}.
$$
Take the expression to be zero outside the indicated interval. Marking one of the three coordinates and integrating the other two in order gives
$$
 \int\sum_{i=1}^3 g(u_i)\,d\nu_3
 =\int_{.04}^{.48} g(u)\frac{R_0(u)}{u(1-u)}\,du.
$$
Use $g=1$ to recover $3v$ and $g(u)=u$ to recover $v$. Subtract one unit on the prime atom, subtract $\lambda$ on the chosen three-factor region and add $\lambda R_0(u)$ on the semiprime region with smaller coordinate $u$. The total change is $-1-\lambda v+3\lambda v=0$. The weighted change in the large-prime-column first moment is $\lambda v=1/2$.

The modified large-prime-column amplitude is $1+\lambda R_0(u)$, at most $1+\log(12)/(2\cdot0.539)<3.306$, below $144/37$. The weighted variance on those columns alone gives a normalized pair excess of at least $1/(4\cdot236J)>0.00157556$, where $J=\log(.999/.51)$, using the first moment and the normalization cap $C_N\le236H$ in the five-band experiment. This follows by Cauchy with total large-column weight asymptotic to $JH$ and weighted displacement $H/2+o(H)$.

To interpret this calculation one can use one independent draw per integer $x$, taking value $\log x$ with probability $U_y(x)W(N-x)/\log x$ and zero otherwise. Here $y=\exp(\sqrt L)$, $U_y$ is the indicator of no prime divisor up to $y$ divided by $\prod_{p\le y}(1-1/p)$, and $W$ is the perturbed factor weight just described, leaving all other values one. The same draw must be used for every decomposition of a given product. This does not impose primality, exact zero columns for divisors of $N$, or arbitrary-precision distribution in every reduced residue class. The column correction concerns only the specified tests. In particular a numerical cap on the true columns eliminates the earlier amplitude $400/101$ on positive total mass yet still permits this smaller amplitude in the surrogate.

## Reproduction

Run `py -3 -I -B public/check_linear.py` from the directory above this one or `python3 check_linear.py` here. [The script](check_linear.py) uses rational enclosures, Machin's formula for $\pi$, alternating-series bounds and positive log series. It also checks finite integer grids for the sign formulas. [The saved output](linear-check.json) records the intervals. These calculations check constants and finite examples. The analytic estimates and the scope of the surrogate require the arguments above and the independent column hypotheses described in [the tool guide](README.zh.md).
