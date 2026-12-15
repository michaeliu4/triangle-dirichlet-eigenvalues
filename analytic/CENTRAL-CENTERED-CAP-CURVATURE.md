# A single finite-cap curvature certificate through zero tilt and vanishing aperture

**Computer-assisted regional lemma.** This is a uniform spectral-arc comparison on a continuous three-parameter block of finite triangles. No eigenvalues are replaced by an asymptotic model, and no point samples establish a sign. It uses substantive finite arithmetic. It does not handle all triangle shapes on its own.

We use the fixed-tip Dirichlet cap, its Appell current, and **A uniform 2.85 tangent gap on the central logarithmic cap**. The paired residual and continuous arithmetic are adapted from **Signed projective curvature on a three-parameter family of true pointed caps** (the tilted proof), especially its infinite-edge Gram, tridiagonal residual estimate, scalar pressure integral and dyadic arithmetic. The new features are the reciprocal radius, an exactly affine graph in the tilt, a rectangular paired trial with an exact first-trace charge, and transfer through the symmetry wall.

## 1. Physical statement and measured rows

Use the physical wedge $|x|<ky$, $y<1+sx$ of the fixed-tip proof, $\alpha=2\arctan k$, and denote the two ratios by $R_2,R_3$. Then
$$
 \boxed{\quad
 \partial_{\log\alpha}\log R_2>0,\qquad
 \det D_{\log\alpha,s^2}(\log R_2,\log R_3)<0
 \quad(0<\alpha\le.038,\ |s|\le.375).\quad}                       \tag{1}
$$
The derivative at $s=0$ uses the even convention. In the longest-side coordinates of the pointed map with $m=(ab-h^2)/h$ and $s=(m+k)/(1-mk)$, this includes **all** physical $m\le.35$ in this aperture range: $0\le s\le (.35+.01901)/(1-.35\cdot.01901)<.375$. In particular no lower cutoff in $m$ is required. The interval reaches arbitrarily small positive apertures; no triangle at aperture zero is asserted.

Use the log strip $0<y<1$, $v<g(y)$ of the Appell note, now with $y$ the angular strip coordinate, and put
$$
 C=.63,\qquad R_0=1+C\alpha,\qquad c=-\log R_0/\alpha,\qquad
 \lambda=\alpha^2\lambda_{\rm phys},\qquad A=\lambda/(\pi^2 R_0^2).
$$
The first three samples lie in $.95\le A\le1.57$. The lower bound follows from $\lambda_1>\pi^2$ in the Appell proof and $R_0^{-2}>.953$. For the upper one, the sector of radius $1/R_0$ lies inside the triangle. In its scaled log-radius use the five tests $x^i e^{-x/2}$, $1\le i\le5$, of the Dirichlet cap note with $\nu=\pi/\alpha\ge82$. In the shifted Gram formula there use $d=1/2$, threshold $1.57$ and denominator exponent rate $2d+2/82$. Rational elimination gives successive pivots in
$$
 (-.43,-.42),\quad(2.62,2.63),\quad(-19,-18),\quad(160,161),\quad(-381,-380).
$$
The three negative directions suffice.

Define $M$ as the stationary energy on the cap and closed left modes, prescribing the first trace one at $v=c$. All its derivatives below hold the **other displayed variables** $(\alpha,s,A)$ fixed. The 2.85 gap guarantees the tangent inverse. At actual levels the Appell current formulas apply also at this cut. Indeed the general-cut Wronskian proof only requires nonvanishing first coefficient there, supplied directly by the 2.85 gap. Write $\beta$ for the Appell weight at $c$, $I=(2-\beta)/2$, $\mathcal D=2A\partial_A$ and set
$$
 \begin{aligned}
 B_0&=M^2+\pi^2(A-1),& P&=B_0-2\alpha A M_A,\\
 N&=(2-2I)B_0-2\alpha(1+\mathcal D I)M
                    -\alpha^2\mathcal D^2 I+2\alpha(\alpha M_\alpha),&
 L&=-M_s/s .
 \end{aligned}                                                     \tag{2}
$$
Here $L=-M_{ss}$ at zero. These are the projective columns of the Appell note up to removal of a shape-only multiple of the first column from the second. In detail, replace the fixed-energy, fixed-cut $\alpha$ derivative by $M_\alpha-c_\alpha B_0-2AC M_A/R_0$ using the cut Riccati identity. The terms $-2\alpha(c+\alpha c_\alpha)B_0-4\alpha^2AC M_A/R_0$ give exactly $2\alpha C P/R_0$ and can be dropped. Also $\beta_v=-2\alpha\mathcal D I,\ \beta_{vv}=-2\alpha^2\mathcal D^2 I$. The sample differences of $N/P,-\alpha L/P$ are the measured rows.

For $Z=(P/4,N/4,L)$ the companion calculation proves, over the entire indicated parameter block,
$$
   Z_1(Z_2)_A-(Z_1)_A Z_2>.001,\qquad
                  \det(Z,Z_A,Z_{AA}/2)>.001 .                      \tag{3}
$$
Rows are ordered by derivative. Here $P>0$ by the translation identity. Thus $N/P$ increases strictly and $L/P$ is strictly convex against it. The three ordered samples give (1), by the minus sign in the second measured row. The coefficient tests extend to $\alpha=0$ but we require (1) only at positive $\alpha$.

## 2. Polynomial geometry and form bounds

Change $v$ to $u=(1-e^{-\alpha v})/\alpha$. With $z=y-1/2$ write
$$
 G=\frac{1-\cos(\alpha z)+s\sin(\alpha z)}{\alpha},\quad
 \ell=C+G,\quad b=G_y,\quad u=-C+t\ell,\quad R=1-\alpha u,\qquad 0<t<1 .
$$
Thus the **true** graph $G$ is affine in $s$. The right part of the form $\mathcal B$ on the fixed square is
$$
  \int \frac R\ell V_t^2+\frac\ell R(V_y-t b V_t/\ell)^2
                     -\pi^2 A R_0^2\frac{\ell}{R^3}V^2 .             \tag{4}
$$
On the left $v-c<0$ the form is ordinary Dirichlet energy minus $\pi^2 A\int e^{2\alpha(v-c)}V^2$ on modes of index at least two. The energy space, first-trace functional and matching are fixed. On variations of zero first trace the entire form is coercive, affine in $A$, and
$$
     -\mathcal B_A\le \mathcal B/d,\qquad d=2.85-1.57=1.28 .
$$
Use the form norm of $\mathcal B$ on variations. The following relative operator bounds suffice; $H$ denotes $\alpha\partial_\alpha$ at fixed $A$:
$$
 \begin{array}{c|rr}
   &\mathcal B&\mathcal B_A\\\hline
 H&.5&.33\\
 \partial_s&5.7&1\\
 \partial_s^2&19&.5 .
 \end{array}                                                       \tag{5}
$$
Here is detail to check the bounds. On the right
$.442\le\ell\le.823,\ |b|\le.395,\ .992\le R\le1.024$. For first derivative $D$ let $l=D\ell/\ell$, $r=DR/R$, $\sigma=l-r$, $\tau=t(Db-bl)/R$. In the two kinetic coordinates $X=\sqrt{R/\ell}\,V_t,\ Y=\sqrt{\ell/R}(V_y-tb V_t/\ell)$ the kinetic derivative is $\sigma(Y^2-X^2)-2\tau XY$. The mass multiplier has log derivative $l-3r+2D\log R_0$. For $D=\partial_s$ one has $|l|\le1.132,\ |r|\le.020,\ |\tau|\le1.46$. Hence the relative kinetic and mass bounds are $1.87,1.20$. The exact second variation in $s$ of kinetic energy is
$$
     2[(\sigma l+\tau^2)X^2-\sigma r Y^2+2\tau r XY]
$$
and the relative second mass derivative is $12r^2-6lr$. Bounds $7.1,.15$ suffice. For $H$, the trigonometric series give $|H\ell|\le.005,\ |Hb|\le.020,\ |r|\le.025,\ |H\log R_0|\le.024$, so use $.05,.14$. For kinetic and mass bounds $e,f$, use $(2.85e+1.57 f)/d,\ f/d$ on the full shifted right form and its $A$ derivative, respectively. On the left use $|2\alpha(v-c)e^{2\alpha(v-c)}|\le1/e$ (Euler's number) with transverse bound $4\pi^2$; the tilt derivatives vanish there. This proves (5).

For a variation residual
$$
 \int P_* V_t+Q_* V_y+F_* V+\sum_{n\ge2}g_n V_n(0)
$$
with $V_n(0)$ its normalized cut sine coefficients, the **squared** dual norm is bounded by
$$
        3\|P_*\|^2+9\|Q_*\|^2+2\|F_*\|^2+
                                  2\sum_{n\ge2}\frac{g_n^2}{\pi n}. \tag{6}
$$
Indeed the inverse kinetic matrix has diagonal entries $\ell/R,\ (R+b^2t^2/R)/\ell$ and off-diagonal $tb/R$; it is bounded by $.85(1-1.57/2.85)\operatorname{diag}(3,9)$ by the displayed geometric bounds and the two-by-two determinant. Also $1.024^3/(.442 d\pi^2)<.30$, giving the mass term with the remaining $.15$ share. On the left minimize the free half-line kinetic energy with constant shift $\pi^2 A$ to obtain at least $\pi\sqrt{n^2-A}> \pi n/2$ times squared boundary trace.

## 3. Trial, dual and analytic truncation

Use the rectangular trial
$$
       V_*=R^3\ell_* U,\qquad
 U=(1-t)y(1-y)\sum_{i,j=0}^{16}v_{ij}\,
       P_i^{(2,2)}(2y-1)P_j(2t-1).
$$
Here $\ell_*$ is the Taylor polynomial of $\ell$ through degree 9 in $\alpha$, $P_j$ denotes Legendre, and the $v_{ij}$ are polynomial in the normalized coordinates
$(\alpha/.019-1,s/.375,(A-1.26)/.31)$ of degrees $(4,9,8)$ in the Chebyshev basis, proposed by a floating Galerkin solve and rounded to dyadics. The parity of the power of contrast matches $i$ exactly by zeroing the other entries. Continue the high cut coefficients to the left by their **exact** energy-minimizing fields; the trial charge $T$ is its right first trace. We do not pretend that $T=1$.

First take the untruncated factor $\ell$ in place of $\ell_*$. Put $X=U_t,\ Y=U_y$ and
$$
 \mathfrak X=R X-3\alpha\ell U,\qquad
 \mathfrak Y=\ell Y+b(U-tX).
$$
The coefficients of $V_t,V_y,V$ in (4) polarized against this trial, and the corresponding derivatives and value of the trial, are respectively
$$
 \begin{aligned}
 P_*&=R^3\mathfrak X-t b R^2\mathfrak Y,&
 Q_*&=\ell R^2\mathfrak Y,&F_*&=-\pi^2 A R_0^2\ell^2 U,\\
 V_{*t}&=\ell R^2\mathfrak X,&
 V_{*y}&=\ell R^3Y+b(R^3-3\alpha t\ell R^2)U,&
 V_*&=\ell R^3 U .
 \end{aligned}                                                     \tag{7}
$$
The horizontal flux, reciprocal radius, and use of the cubic factor remove all reciprocal width terms here. The calculation forms the Taylor polynomials of each geometry coefficient in (7) through degree 9 in $\alpha$, except that the factor $\pi^2 A R_0^2$ multiplying $-\ell^2 U$ is retained exactly outside the truncation. Products in $s$ are retained. The resulting fields have spatial degrees at most $(29,27)$ in $(y,t)$: the $j$th aperture coefficient of $G$ has $y$ degree $j+1$, that of $b$ or $R$ has degree at most $j$, and $R$ is affine in $t$. Thus the $30$ by $28$ product Gauss rule suffices for their pairwise products and their exact Legendre coefficients. The cap energy is computed by pairing the top and bottom rows of (7).

For the residual one may subtract any polynomial fluxes $p,q$ from $P_*,Q_*$ provided that $F_*$ is replaced by $F_*-p_t-q_y$ and the higher boundary functional by $g-p(0,\cdot)$. This is just integration by parts. The code proposes these fluxes in the first 22 shifted Legendre modes of each spatial variable by a least-squares solve for each parameter coefficient. No accuracy assumption on that solve is needed. The four terms left over are tested in (6), summing the coefficient norms over all Chebyshev parameter indices. The same test is performed on derivatives after ordinary polynomial differentiation. Stationary solution and flux proposals use ordinary machine arithmetic only to propose finite coefficients.

Here are explicit error allowances for (7). Use the sum of supremum norms of the parameter jets $\partial_A^j/j!$, $0\le j\le3$, after $1,H,\partial_s,\partial_s^2/2$. The resulting coefficient norm is submultiplicative. For scalar fields use the analogous sum of uniform spatial $L^2$ bounds; it obeys the same product rule against multipliers in the supremum norm, or into a paired integral by Cauchy. By the test `fieldsize` the norms of $U,X,Y$ are each below 70: a sum of maximum absolute nodal coefficients suffices since Gauss integrates each squared spatial polynomial exactly and its weights sum to one.

* The coefficient norms in (7) are at most 60. For instance use $\|\ell\|\le1.35,\ \|b\|\le1.42,\ \|R\|\le1.10,\ \|\pi^2 A R_0^2\|\le28$, directly from the series and product rule. For $R=1+\alpha(C-t\ell)$ use $|C-t\ell|\le.63$ on the real block (or use $1.11$ in place of $1.10$).
* To bound the discarded tails, on $|\alpha|=2,\ |s|\le1$ use $|G|\le(e-1)/2,\ |\ell|\le1.50,\ |b|\le e,\ |R|\le 1+2\max(C,|G|)\le e$. Each individual coefficient of $U,X,Y$ in (7) has absolute value below 250, taking $-\ell^2$ before the outside factor in the third case. Cauchy's estimate and $|s|_{\rm real}\le.375$ bound the omitted coefficient norm by
$$
    250\sum_{j\ge10}(1+j+1.6+1.6^2)(.019)^j<3\cdot10^{-14} .
$$
For the exceptional third case use $1.50^2\cdot28$ instead of $250$.
* Returning to $\ell_*$ multiplies the trial by $1+\epsilon$ with $\epsilon=(\ell_*-\ell)/\ell$. Both $\|\epsilon\|,\|\epsilon_y\|$ are below $10^{-17}$. For example for the two numerator tails use
$4\sum_{j\ge10}(j+4)(.019)^j/j!$, also bounding the $y$ derivative, and the reciprocal of $\ell$ has norm below 20 by the product rule and $.442\le\ell$. Use $(1/\ell)_y=-b/\ell^2$. The derivatives in (7) acquire the extra $V_* \epsilon_y$ in the $y$ component. The top row acquires $(-t b,\ell,0) R^{-1}V_* \epsilon_y$ in addition to the common factor. Thus taking $10^{-13}$ as total perturbation per individual coefficient covers both changes.

Consequently each of the six fields changes by at most $210\cdot10^{-13}$ in the jet norm, relative to a bound of $12601$ on the whole field. Including the factor two to recover ordinary second $s$ derivatives, the extra dual errors in (6) are below $10^{-7}$, and the paired scalar energy errors below $5\cdot10^{-6}$, for every retained jet. The left trace is treated **exactly** with its $\ell_*$ factor, so no such estimate is required there.

## 4. The infinite edge

This uses the infinite sine Gram and continued-fraction defect of the tilted proof in unchanged transverse normalization. We specify all changes. The cut polynomial is $R_0^3\ell_* U(0,y)$, expanded by the three-term Jacobi identity for multiplication by $y-1/2$ in the basis $e_i=y(1-y)P_i^{(2,2)}(2y-1)$, $0\le i\le26$. On $e_j$ the two coefficients are $(j+1)(j+5)/[(2j+5)(2j+6)]$ upward and $(j+2)^2/[(2j+4)(2j+5)]$ downward. The polynomial has degree at most 28. Use the edge sine coefficient formula of the tilted proof: for a basis element $p(y)$ of parity $i$ under reflection its normalized coefficient is zero for $n+i$ even, otherwise
$$
       2\sqrt2\sum_{r\ge0}(-1)^r\frac{p^{(2r)}(0)}{(\pi n)^{2r+1}} .
$$
This gives the trace charge $T$, modes $2,\ldots,28$ and the full infinite Gram with powers of $\pi n$ used in (6). In particular the integral powers, degree, and factorial bounds are the ones already allowed by the tilted proof: the integer edge derivatives are checked to have modulus below $2^{164}$, scalar zeta and Machin sums use 700-bit scale, and the Gram is taken with two units of radius at the $2^{-280}$ stage. The $p(0,\cdot)$ part of the flux uses ordinary Legendre polynomials. The signed angular costs in the energy use the same Gram without the residual flux, pairing with the trial trace.

For $n\ge2$ denote its trace by $u_n$. The exact angular conormal is $\pi n u_n-\pi H_{1,n}$ where $H_{0,n}=u_n$ and
$$
       2(n+j\alpha/\pi)H_{j,n}-A H_{j-1,n}-H_{j+1,n}=0,\qquad j\ge1.
$$
Indeed the higher modes solve the regular radial equation with argument $\pi\sqrt A e^{\alpha(v-c)}/\alpha$. The decaying Bessel ratios select the minimal branch. Use trial polynomials of Chebyshev degrees $(6,13,10)$ for $2\le n\le28$ and $1\le j\le20$, zero above that, testing all defects through $j=21$. For $n\ge29$ use only $H_{1,n}^*=Au_n/(2n)$. Thus the entire edge functional is a $d_n=\pi n$ multiple of the polynomial trace, a $d_n^{-1}$ multiple of $-\pi^2 A/2$ times the trace, and a finite correction $\pi(Au_n/(2n)-H_{1,n}^*)$ for $2\le n\le28$. This explains the three parts of the Gram, with the $d_n^{-1}$ weight of (6) in the residual.

In the norm $\sum_{j\ge1}\rho^{j-1}\|\cdot\|_{\ell^2(n)}$ use $(\rho,\Delta)=(.38,.76)$ for $2\le n\le28$ and $(.05,37)$ for $n\ge29$. Both satisfy $\Delta\le 2n_{\min}-1/\rho-1.57\rho$. As in the tilted proof summing the diagonal gives
$$
 \Delta\|E\|+\|(2j\alpha/\pi)E_j\|\le \|\mathrm{defect}\|
$$
for the zero-initial-data error. On the tail the two defects jointly have norm majorant given by jet multiplication of $(.013 A+.025 A^2)/29$ with the trace norm, since $\alpha/\pi<.013$. Bound the latter by the Euclidean norm of shifted Legendre coefficients of the **second** ordinary trace derivative divided by $(29\pi)^2$, by two integrations by parts and Parseval. For $H$ include also the undifferentiated trace in the defect bound. For each shape row use the recurrence
$$
 e_i=(r_i+\rho e_{i-1})/\Delta,\quad e_{-1}=0
$$
in divided $A$ derivatives, where $r_i$ bounds the defect jets. Only the $H$ equation adds the diagonal loss $\Delta e_i$ of the base row to the numerator. Multiplication by $3.142\sqrt{2/(3.14n_{\min})}$ gives the additional dual bound. For the energy, multiply by $3.142$ and pair with the cut trace bounds by the product rule, including the two cross terms for $\partial_s^2$. This is the routine $\mathrm{boundaryerror}$.

## 5. Stationary error, including division through zero contrast

On variations let $\mathcal R=\mathcal B(V_*,\cdot)$ including the continued left fields. Put $x=\mathcal B^{-1}\mathcal R$. By stationarity the exact error is
$$
 E_*=\mathcal B(V_*,V_*)-T^2 M=\mathcal R x .
$$
This identity is homogeneous in the trial charge. For $D=H$ or $\partial_s$,
$$
 D E_*=2(D\mathcal R)x-(D\mathcal B)(x,x),\qquad
 \partial_s^2 E_*=2\mathcal R_{ss}x-\mathcal B_{ss}(x,x)
                         +2(\mathcal R_s-\mathcal B_s x)x_s .
$$
All estimates use divided $A$ derivatives through order three on the base row, through order two after shape differentiation. At fixed shape write $r,a,b,e$ for the sequences of dual bounds on $\mathcal R,H\mathcal R,\mathcal R_s,\mathcal R_{ss}$. For sequences let $*$ denote convolution, $J$ shift by one with zero initial entry, and $B=(1-J/d)^{-1}$. Positivity and the affine pencil give norm bounds
$$
 X=B r,\qquad
 Y=B[b+(5.7+J)X]
$$
on $x,x_s$. The four error bounds are
$$
 \begin{aligned}
 r*X,\quad &[2a+(.5+.33J)X]*X,\qquad
   [2b+(5.7+J)X]*X,\\
       &[2e+(19+.5J)X]*X + 2[b+(5.7+J)X]*Y .
 \end{aligned}
$$
These are $\mathrm{ledger}$. Include the edge and analytic errors as above before testing the residual, or after this step for the scalar energy. All shapes and trial fields respect reflection after $s\mapsto-s,\ y\mapsto1-y$; in particular $T,M,E_*$ are even in $s$. The $\partial_s^2$ error bound therefore pays the error of $\partial_s/s$ **on the whole interval**, including zero. The scalar trial energy approximation can be replaced by its even part without increasing any uniform error bounds. For its derivative use
$$
 \frac{\partial_s T_{2k}(s/.375)}s
   =\frac1{.375^2}
       \sum_{\substack{0\le j<k\\k-j\ {\rm odd}}}
          (8k-4k\mathbf1_{j=0}) T_{2j}(s/.375),
$$
where $T_j$ here denotes a Chebyshev polynomial. The ordinary derivative row remains separately bounded.

To undo the charge, the computed scalar approximates $T^2 M$. Use the product bound $c$ on $T^2-1=2(T-1)+(T-1)^2$ from its explicitly computed polynomial. In row four the second derivative of $T^2-1$ bounds its divided first derivative, again by symmetry. Thus bounds $u$ on $M,H M,M_s,M_s/s$ give additional errors by convolution with $c$ by the product rule; the program includes an unnecessary nonnegative cross term in the divided row. To initialize, take upper bounds 20 on all retained entries. If $n$ denotes the trial jet magnitude bounds and $d_*$ the computed errors through charge $T^2$, the program checks that the affine positive iteration
$$
                   u\longmapsto n+d_*+\mathrm{inner0}(u,c)
$$
strictly reduces this initial upper vector on every retained entry. This proves it is a valid bound: the true jet magnitudes satisfy the corresponding weak inequality, so a maximum ratio above one to the proposed bound contradicts strict reduction. There are no dependencies on order three of the differentiated rows. Four iterations provide the radii used in (2). This procedure also certifies $|T-1|<10^{-5}$ directly.

## 6. Scalar integral and arithmetic

At the shifted cut,
$$
 I=\int_0^\infty e^{-t}K_0\left(\sqrt A\,t\,
                   {\rm sinhc}(\alpha t/(2\pi))\right)dt .
$$
We use the scalar pressure integral proof of the tilted certificate with $A$ in place of its $W$. Specifically the zeroth function is $I_0=\int_0^1[1+(A-1)y^2]^{-1}dy$; the first correction is $\alpha^2\mathcal D(\mathcal D+1)(\mathcal D+2)I_0/(24\pi^2)$. The same error bounds $10^{-9}(33,113,565,3710,30100)$ apply through four Euler derivatives. Indeed the factor $1/(1+\sqrt A\cosh y)$ in its proof integrates to at most $1/\sqrt{.95}$ instead of one, more than covered by the fourth-power gain $(.038/.10)^4$. For conversion to divided $A$ derivatives the code allows **twice** the bounds at $A=1$, enough for $A\ge.95$. In the Taylor series around $3/2$ the recurrence, 512-term alternating initialization and precision are the same; use 78 terms and $|A-1.5|\le.55$, so the Cauchy tail is bounded by $10^{11}\sum_{i\ge78}(i+2)^2(.55/1.2)^i<10^{-10}$. The first correction coefficient uses the rounded decimal and radius of the tilted proof.

The integer kernels use coefficient balls at scale $2^{56}$ with checked signed 128-bit accumulations for bilinear sums. The error for each term is $|m_1|r_2+r_1(|m_2|+r_2)$, then the absolute remainder of the integer division is included before rounding the error upward. Tensor Chebyshev products use $2T_iT_j=T_{i+j}+T_{|i-j|}$ in each variable, retaining repetitions. Integer derivative transitions use $2j$ or $j$ for the constant coefficient and include a unit to cover the division remainder. The divided derivative in $s$ adds 17 to the numerator radius before division by 9 and flooring, paying for both center and radius remainders. The product Legendre mass factors are $[(2i+1)(2j+1)]^{-1}$, rounded upward in the final norm. Every square root used for a bound is checked by integer squaring.

For the exact Gauss implementation, each Legendre root on $[-1,1]$ is bracketed by $(k\pm1)2^{-250}$ using opposite polynomial signs in the integer recurrence for $n!q^nP_n(k/q)$, $q=2^{250}$, with all brackets disjoint. For degree $d\le30$, the weight on $[0,1]$ is $(1-z^2)/(d^2 P_{d-1}(z)^2)$ at the root $z$. The allowed error at the dyadic center is $2^{95-280}$. For instance $|P_{d-1}'|\le d^2$, and $|P_{d-1}(z)|\ge1/d^2$: the positive weight is at most one, and $1-|z|\ge1/d^2$ by the endpoint value and Markov's inequality. These bounds on the bracket give the loose derivative bound $2^{50}$ for the weight, enough for the stated allowance. Subsequent polynomial evaluation and projections are rounded as balls. The scalar pressure computations drop degrees above $(8,12,13)$ only after taking all required physical derivatives of the trial energy. All drops are charged by absolute coefficients; product errors use the coefficient sum norm. Positivity is tested by the middle coefficient minus the absolute sum of the other coefficients and all radii, using exact half-interval Chebyshev substitutions with rounding radii if needed, to depth at most nine. These are positivity tests on the same continuous polynomials, not discrete shape samples.

With the two companion files in one directory, Python 3, NumPy, SciPy, and GNU C++17 with assertions enabled, run

    OPENBLAS_NUM_THREADS=1 python3 triangle_central_cap.py

The assertions require both margins in (3) to exceed $.001$; the approximate printed diagnostics are not used in the comparisons. The conclusion (1) is restricted to its stated wedge. Pairwise uniqueness against arbitrary triangles requires the separate chamber and level-graph assembly.
