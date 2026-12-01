# Random delays: sharp convex bounds and convergence without delay moments

Use the conventions in [the fixed-delay analysis](README.md). Initially there are $r$ red balls among $s$ balls, $0<r<s$, and $p=r/s$. Condition on the color-independent schedule. In arrival order let $Z_j$ denote the red proportion after $j$ additions, and $b_j$ the number already present when the draw for addition $j$ was made (counting additions only). Then the next color is Bernoulli with conditional mean $Z_{b_j}$ and $0\le b_j<j$.

## Finite-time comparison for every schedule

Let $W_j$ denote the red proportion after $j$ additions in the ordinary unit-reinforcement Pólya urn with the same seed, and $B_j$ a binomial variable with parameters $j,p$. For every deterministic prefix schedule, and hence conditionally on every exogenous delay schedule,
$$
 \frac{r+B_j}{s+j}\ \le_{\rm cx}\ Z_j\ \le_{\rm cx}\ W_j .
$$
Here $U\le_{\rm cx}V$ means $\mathbb E f(U)\le\mathbb E f(V)$ for every convex test function on the common bounded range. Both extremal laws are attained at any fixed horizon: delay all the first $j$ copies until after the first $j$ draws for the lower law, or make each copy available at the next draw for the upper law. This controls convex losses, including stop-loss and squared deviations. It does not assert ordering of every raw tail probability.

Fix a step $j$, put $M=s+j-1$, $a=M/(M+1)$, $d=1/(M+1)$, and define
$$
 g(x,y)=(1-y)f(ax)+y f(ax+d).
$$
The required left and right inputs to this update are respectively the current fraction and the sampling fraction: $\mathbb E f(Z_j)=\mathbb E g(Z_{j-1},Z_{b_j})$. The function $g$ is convex in $x$ at fixed $y\in[0,1]$, affine in $y$, and $h(x)=f(ax+d)-f(ax)$ is increasing.

For the upper bound, assume the comparison up to time $j-1$. Both $Z_{j-1}$ and $Z_{b_j}$ are dominated in convex order by $W_{j-1}$: the ordinary proportions form a martingale and therefore increase in convex order. Use the finite-support martingale-coupling characterization of convex order. Conditional on the pair $(x,y)=(Z_{j-1},Z_{b_j})$, sample independent lifts $U,V$ from martingale kernels for $x$ and $y$, respectively, each with **unconditional** law $W_{j-1}$ and conditional means $x,y$. By Jensen and affinity, $\mathbb E g(U,V)\ge\mathbb E g(x,y)$. Among couplings of two copies of $W_{j-1}$, taking them equal maximizes $\mathbb E[Vh(U)]$ by the rearrangement inequality for increasing functions. The other term $\mathbb E f(aU)$ is fixed. Thus $\mathbb E g(U,V)\le\mathbb E g(W_{j-1},W_{j-1})=\mathbb E f(W_j)$. The initial fractions are identical, completing induction.

For the lower bound construct each red indicator as $\mathbf1_{\{U_i\ge1-Z_{b_i}\}}$ using independent uniform $U_i$. Every $Z_k$ is coordinatewise increasing in the uniforms. Increasing functions of independent coordinates have nonnegative covariance (condition successively and use the one-variable inequality). In particular $\mathbb E[Z_{b_j}h(Z_{j-1})]\ge p\,\mathbb E h(Z_{j-1})$. Hence $\mathbb E f(Z_j)\ge\mathbb E g(Z_{j-1},p)$. Now $g(\cdot,p)$ is convex, so induction gives the binomial comparison, since the binomial reference takes a fresh Bernoulli($p$) draw each step.

## Almost sure convergence for every i.i.d. positive integer delay law

Let the delay of draw $i$ be $D_i$ and its arrival time be $t_i=i+D_i$. Copies due at a time enter before that time's draw. Ties among copies are put in a fixed order. Write $N(t)$ for the number of arrivals by time $t$. Almost surely $N(t)/t\to1$: for every finite $K$, at least $\sum_{i\le t-K}\mathbf1_{\{D_i\le K\}}$ copies have arrived, so the strong law gives a lower limiting ratio at least $\Pr(D_1\le K)$. Let $K\to\infty$ and use $N(t)\le t$. No mean-delay assumption enters.

Let $j(i)$ be the arrival rank of the copy from draw $i$. We have $j(i)>N(t_i-1)$ and $b_{j(i)}=N(i)$. Almost surely $j(i)\ge t_i/2$ for all sufficiently large $i$ (by the ratio limit). Moreover
$$
 j(i)-b_{j(i)}\le N(i+D_i)-N(i).
$$
Given $D_i=d$, the right side has mean at most $d+1$: one contribution is from draw $i$, while all other draws together have expected arrival count at most one per time unit, since $\sum_{k\ne i}\Pr(k+D_k=t)\le\sum_l\Pr(D_1=l)=1$. Consequently, by Tonelli and the common delay law,
$$
 \mathbb E\sum_{i\ge1}\frac{N(i+D_i)-N(i)}{(i+D_i)^2}
 \le \mathbb E\!\left[(D_1+1)\sum_{i\ge1}(i+D_1)^{-2}\right]\le2.
$$
The last inequality uses $\sum_{i\ge1}(i+d)^{-2}\le1/d$. This proves $\sum_j(j-b_j)/(s+j)^2<\infty$ almost surely over schedules.

Conditional on any such schedule,
$$
 Z_j-Z_{j-1}=\frac{\xi_j}{s+j}+\frac{Z_{b_j}-Z_{j-1}}{s+j},
 \qquad \xi_j=Y_j-Z_{b_j}.
$$
The noise sum is an $L^2$-bounded martingale. The difference of proportions satisfies $|Z_{j-1}-Z_{b_j}|\le(j-1-b_j)/(s+j-1)$ by writing the later composition as a mixture of the earlier one and the intervening additions. The drift is therefore absolutely summable. This proves almost sure convergence to a limit $L$, and boundedness gives convergence in every finite $L^q$. The same limit holds in calendar time since $N(t)\to\infty$.

The limit has conditional mean $p$ and is dominated in convex order by $\mathrm{Beta}(r,s-r)$, by passing the finite-time upper comparison to the ordinary urn limit for continuous convex functions. In particular $\Pr(L=0)=\Pr(L=1)=0$: apply stop-loss functions $(t-x)_+/t$ as $t\downarrow0$ and the reflected functions at one. Thus the red-to-green ratio also converges almost surely to a positive finite random variable.

The limiting fraction is nonconstant even conditional on almost every schedule. In the variance recursion of the main note the first innovation has variance $p(1-p)$, and its coefficient $w_{j1}$ is positive for every $j\ge1$. Only finitely many draws occur before the first arrival, so only finitely many $b_j$ equal zero. Beyond the last such index every earlier index used in the weight average is at least one. Thus $w_{j1}$ stays above the positive minimum of its finitely many values through that last index. Conditional $L^2$ convergence carries this positive variance lower bound to the limit. This argument allows the bound to depend on the schedule.

## Checks and related work

An exact enumeration tested the convex bounds at every support breakpoint of the stop-loss functions for all $6!=720$ prefix schedules of six additions from one red and two green seed balls. The proof applies to arbitrary finite horizons and positive seed counts. [Exact checker](verify-347210-orders.js)

Classical convex ordering results for the ordinary Pólya scheme are relevant background; the comparison above allows arbitrary observation prefixes $b_j$, including nonmonotone ones. The model and novelty limitations, including the related parameter-estimation paper whose full text was unavailable, are documented in the main note. [Ordinary Pólya convex-order literature](https://www.sciencedirect.com/science/article/pii/S0167715212003495) · [Original delayed-urn question](https://mathoverflow.net/questions/347210/delayed-p%C3%B3lyas-urn-process)
