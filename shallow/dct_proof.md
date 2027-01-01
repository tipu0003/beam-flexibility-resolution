# A whole-span test for an unknown first-order autoregressive correlation

## Scope

A profile contains 241 measurements on a 5 mm grid spanning 1200 mm. The test uses the 239 interior observations and assumes a deterministic load shape. Under the null, the mean contains an intercept, a linear term, a multiple of the load shape and at most one point hinge in the central 600 mm. The random error has distribution $N(0,\sigma^2 R_\rho)$, where $(R_\rho)_{ij}=\rho^{|i-j|}$, $\sigma>0$ and $0\leq\rho\leq0.5$. The noise scale cancels in every ratio. A finite-width slot, an unknown reference shape, a measurement seam, nonstationary errors or other covariance structures can violate this null. The argument below controls the probability of rejecting this mathematical null. Empirical false alarms for physical cases require separate reporting.

Write $n=239$ and scale the beam coordinate $x$ by the span. For each 5 mm cell $c=[a,b]$ between 300 and 900 mm, the matrix $M_c$ contains $1,x$, the load shape, $(x-a)_+$ and $(x-b)_+$. A hinge at $s\in[a,b]$ equals the linear interpolation of the two endpoint hinge columns on the observation grid. Thus at least one cell contains the null mean in its column space.

## Comparing quadratic forms

Let $Z$ contain independent standard normal entries. For any symmetric $A$, the random quadratic form $Z^T R_\rho^{1/2} A R_\rho^{1/2} Z$ has the distribution of a weighted sum of independent chi-squares with one degree of freedom. The weights are the generalized eigenvalues of $(A,R_\rho^{-1})$. An upper bound on each positive eigenvalue and a lower bound on each negative magnitude give a stochastic upper bound by using the same squared normals. The arguments here use the Courant–Fischer variational principle on the quotient $v^T A v/(v^T R_\rho^{-1}v)$.

Let $L$ denote the path Laplacian, so $v^TLv=\sum_{i=1}^{n-1}(v_{i+1}-v_i)^2$. Let $J$ have ones at its first and last diagonal entries and zero elsewhere. Direct multiplication gives

$$
(1-\rho^2)R_\rho^{-1}=(1-\rho)^2I+\rho L+\rho(1-\rho)J.
$$

The DCT-II basis diagonalizes $L$ with eigenvalues $2-2\cos(\pi j/n)$, $0\le j<n$. Define
$w(r,\theta)=(1-r)^2/(1+r^2-2r\cos\theta)$.
Each weight decreases with $r\ge0$. For $\theta_h>\theta_l$, the ratio $w(r,\theta_h)/w(r,\theta_l)$ also decreases, since $r/(1-r)^2$ increases.

## Whole-span partial F statistic

Add hinges at $j/16$ for $j=5,\ldots,11$ to each cell matrix. Let $P$ project onto the additional directions orthogonal to $M_c$ and $Q$ onto the residual space of the augmented fit. The rank $k$ of $P$ equals six or seven, $p=5+k$ and $d=n-p$. The statistic is $F_c=d\,y^TPy/(k\,y^TQy)$. Both projectors annihilate the mean in a true cell.

For the event $F_c>f$, take $A=P-(kf/d)Q$. Each positive eigenvalue is at most $\Lambda=(1+\rho)/(1-\rho)$, from the precision identity. On the $d$-dimensional residual space $-A$ acts as $(kf/d)I$. In descending order, the $i$th positive eigenvalue of the generalized pair $(-A,R_\rho^{-1})$ is at least $(kf/d)\lambda_{p+i}(R_\rho)$ for $1\le i\le d$. Indeed, the residual space intersects the span of the first $p+i$ covariance eigenvectors in at least $i$ dimensions.

The precision matrix times $1-\rho^2$ is bounded above by the tridiagonal Toeplitz matrix with diagonal $1+\rho^2$ and off-diagonal $-\rho$. The sine basis diagonalizes that matrix. Consequently $\lambda_j(R_\rho)/\Lambda\ge w(\rho,\pi j/(n+1))$ for $j=1,\ldots,n$. For $\rho\le r$ the exceedance probability is therefore at most

$$
\Pr\!\left\{U_k > (kf/d)\sum_{j=p+1}^n w(r,\pi j/(n+1)) V_j\right\},
$$

where $U_k\sim\chi^2_k$ and the $V_j\sim\chi^2_1$ are mutually independent. For each interval the right endpoint $r$ gives a cutoff $f$ with upper tail 0.0040.

## Spectral check on the correlation

Apply an orthonormal DCT-II to the profile and to the cell matrix augmented with five hinges at $j/12$ for $j=4,\ldots,8$. Fit this auxiliary matrix separately within the low band $j=0,\ldots,119$ and the high band $j=120,\ldots,238$. The two residual projectors $B_L,B_H$ have orthogonal ranges. At a true cell they both annihilate the mean. The statistic compares residual energies using $y^TB_Hy>g\,y^TB_Ly$.

For $A=B_H-gB_L$ the positive eigenvalues are bounded by those obtained by replacing $B_H$ by the full high-band projector, removing the negative term and dropping the positive endpoint term in the precision. This gives at most $\Lambda w(\rho,\pi j/n)$ for $j=120,\ldots,238$ in descending order, padding with zeros if needed.

To bound the negative magnitudes, take the first $i+12$ low DCT directions and impose orthogonality to the ten fitted columns plus zero values at both endpoints. At least $i$ dimensions remain for $1\le i\le108$. On this subspace $-A$ acts as $gI$, the endpoint term vanishes and the largest Laplacian eigenvalue used has index $i+11$. Hence the $i$th negative magnitude is at least $g\Lambda w(\rho,\pi(i+11)/n)$. Discard any further negative terms. This argument allows redundant columns in either band.

For $\rho\ge l$ the high-to-low ratio of weighted chi-squares is largest at the left endpoint $l$. Under a coupling that holds every squared normal fixed, each high weight relative to each low weight decreases as $\rho$ increases. The upper probability bound is

$$
\Pr\!\left\{\sum_{j=120}^{238} w(l,\pi j/n) V_j > g\sum_{j=12}^{119} w(l,\pi j/n) V_j\right\}.
$$

Here all $V_j$ are independent $\chi^2_1$. Choose $g$ for upper tail 0.0005. The two tests may use the same data. Their error allocation uses a union bound.

## Decision and error budget

Use consecutive intervals with endpoints $0,0.20,0.25,0.30,0.35,0.40,0.45,0.50$. A cell–interval pair fails if either the spectral ratio exceeds its left-endpoint cutoff or the partial F exceeds its right-endpoint cutoff. The unrestricted rule requires every pair to fail. At least one pair contains both the true mean and true correlation under the null. The probability that every pair fails cannot exceed the failure probability of that pair, at most $0.0040+0.0005=0.0045$. No independence across cells, intervals or tests enters this argument.

For the added branch, retain the unrestricted decision only if $|D-2|\le5/\sqrt{239}$, where $D=\sum_i(e_{i+1}-e_i)^2/\sum_i e_i^2$ uses residuals of the seven-knot augmented fit at the cell with smallest raw F. A tie selects the leftmost cell. This residual check restricts the additional decisions to roughly uncorrelated profiles. Its width came from development checks. It has no separate significance interpretation. The development controls motivated this restriction and cannot also serve as independent validation of it.

Keep the previous whole-span rule that requires every cell to exceed nine times the 0.995 quantile of $F_{k,d}$. Its cutoffs exceed all the present partial-F thresholds for the matching rank, which the code checks. Every previous whole-span positive therefore also passes the unrestricted rule. The union of the previous whole-span decision and the restricted supplement remains a subset of the unrestricted rule. Its null bound remains 0.0045.

## Directional check and size

For each cell, residualize the eight specified hinge shapes against its five-column null model. Standardize each nonzero residual to unit length. Take its inner product with the residualized data, divided by the residual standard error after fitting this direction (233 df). The statistic is the minimum across cells of their maximum positive-direction t score. A zero direction cannot reject. For a true cell, the projected covariance after dividing by the marginal variance has trace at least 239 minus five times three, or 224. Its largest eigenvalue is at most three. The trace divided by the largest eigenvalue therefore exceeds 74.

For a single score exceeding h in magnitude, put c=h²/233. The quadratic form in the 234-dimensional residual space has one positive weight no larger than the largest covariance eigenvalue. By rank-one interlacing, the negative magnitudes, divided by c times this largest eigenvalue, lie in [0,1] and sum to at least 73. Reduce their sum to 73, which increases the tail. Each possible vector is a convex combination of vectors with 73 ones and remaining entries zero. Convexity of the chi-square(1) survival function and exchangeability bound this tail by the one for 73 unit weights. Symmetry halves it for positive exceedance. Thus the one-sided probability is at most the Student(73) survival function at h times sqrt(73/233). Eight templates divide an allocation of 0.0005, giving h=7.240631. The two-view branch uses its previous 0.020 budget. Together the upper bound is 0.0045+0.0005+0.020=0.025. This nesting preserves every previous positive. It can also retain previous false alarms. The bound alone does not imply unchanged empirical false alarms or an improvement for other noise laws.


## Layout-specific upper bound under independent Gaussian errors

The code in resolution_limit.py picks the cell of smallest noiseless residual energy. Every whole-span decision must pass at this cell in the first correlation interval. Divide the signal by its noise standard deviation. The noncentrality in each numerator equals its squared projected signal norm. Replacing the orthogonal noncentral denominator by its central distribution can only increase a positive ratio tail. This gives noncentral F bounds for the F and cosine tests and noncentral t bounds for each signed template. The half-span tests involve independent noise on disjoint stations so multiply their two capped sums of bounds. Add the four bounds and cap at one. This is an upper bound on this detector under a fixed signal, not a fundamental limit on every possible detector.

## Verification

The script dct_check.py uses positive gamma mixtures and direct eigenvalue calculations. The script independent_check.py uses independent quadrature and least-squares fits. See README.md for reproduction.
