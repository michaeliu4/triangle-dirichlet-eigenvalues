# Signed projective curvature for the finite-slope pointed family

**Consolidated computer-assisted lemma.** The geometric reduction compares the true energy levels by a single projective curve; the two companion sources bound that curve on continuous domains, not a fitted list of spectral values. Computation enters only in bounding the determinant tests below.

## 1. Statement, dependencies and assembly

For a triangle of longest side 1 and apex $(a,h)$ write $b=1-a$, $\alpha=\arctan(h/a)$, $m=(ab-h^2)/h$, $\chi=m\alpha$, $\sigma=m^{-1/3}$, $k_0=(2\pi^2)^{-1/3}$, $\kappa=k_0\sigma^2$, $W=\lambda\alpha^2(a^2+h^2)/\pi^2=1+2\kappa Q$. In the notation of the compact outer cap, the conclusion is
$$
 \boxed{\det D_{h,a-b}\big(\log(\lambda_2/\lambda_1),\log(\lambda_3/\lambda_1)\big)>0
       \qquad(0<b\le.10,\quad 1\le m\le .328^{-3}).}
$$
The levels are simple on this region. **There is no lower bound on $R=\lambda_2/\lambda_1$ or on the aperture.** The previous ratio exclusions are not used. The substitutions to the compact cap are valid since $0<\chi\le b$.

The dependencies are the polar log coordinate, admittance and sample identities of *A compact cap chart for the outer thin corner* (especially §4), and the homogeneous gap and spectral window of *A larger analytic Dirichlet margin and smaller three-sample window on the pointed cap*, including its comparison lemmas. The following small-scale envelope is proved in the appendix below. No earlier version of a curvature replay is needed.

On each chart in §7 with upper energy $Q_c$, we prove
$$
 G_Q>0,\qquad G_Q F_{QQ}-F_QG_{QQ}<0 \qquad (0<\chi\le.10,\quad 0\le Q\le Q_c).
$$
For clarity the intervals join as follows.

* $.69\le\sigma\le1$: the pointed-window estimate gives $0<Q_1<Q_2<Q_3<1.40=Q_c$ for $b\le.10$.
* $.57\le\sigma\le.69$: $\kappa<.177$, so the appendix gives $Q_3<1.10+\kappa<1.28=Q_c$.
* $.328\le\sigma\le.57$: each chart has $\kappa\le.371\sigma_{\max}^2<Q_c-1.10$, with $\kappa<.121$, so the appendix again applies.

Every shared face belongs to both closed tests. The final endpoint satisfies $\kappa\le.371(.328)^2<.04$. The independent recentered-sector lemma for $0<\kappa\le.04$, when used with the same appendix, therefore overlaps this result. The finite-slope result on its own does not assert anything at $m<1$ or on the smaller-$\kappa$ remainder.

Here is why one curvature check suffices. Write $Z$ for the prescribed-trace admittance, and use
$$
 T=m\partial_m\big|_{\alpha,W}=-\tfrac13\sigma\partial_\sigma+\chi\partial_\chi+\tfrac23 Q\partial_Q,
 \qquad A=\alpha\partial_\alpha\big|_{m,W}=\chi\partial_\chi.
$$
Set $P=Q+Z^2$. For $I,I',I''$ in formula (6) of the compact-cap note, with primes there denoting $D_x=x\partial_x=2W\partial_W$, put
$$
\begin{aligned}
 B&=P-\chi W Z_Q,\\
 G_*&=(1-I)P/\kappa+\chi(A Z-(1+I')Z-\chi\kappa I''/2),\\
 F_*&=(T-1/3)Z .
\end{aligned}
$$
For $Y=(B,G_*,F_*)$, the two certificates are
$$
 B(G_*)_Q-B_QG_*>0,\qquad
 -\det(Y,Y_Q,Y_{QQ}/2)>0 .                                      \tag{1}
$$
Indeed $B>0$ since $Z_Q<0$ by differentiation of the minimum. The two left sides equal $B^2G_Q$ and $-B^3(G_QF_{QQ}-F_QG_{QQ})/2$ for $G=G_*/B,F=F_*/B$. The three true samples lie in the chart window by the preceding bounds. They form a strictly concave graph in the $(G,F)$ plane. The compact-cap formula gives the ratio Jacobian in $(\log\alpha,\log m)$ as $4\chi\kappa^2\det(1,G_i,F_i)_{i=1}^3<0$. The change of variables from $(h,a-b)$ reverses the sign, as required.

## 2. A fixed cap and its form

Use the compact-cap polar logarithmic strip $0<y<1$, $v<g(y)$, with
$$
 g(y)=-\alpha^{-1}\log(\cos(\alpha y)-m\sin(\alpha y)).
$$
On the right set $v=g(r)$, so $0<r<y<1$. Put
$$
 J=\frac{1+\tan(\alpha r)/m}{1-m\tan(\alpha r)},\qquad \rho=(\cos(\alpha r)-m\sin(\alpha r))^{-2}.
$$
Divide the unscaled strip form by $m$:
$$
 \mathcal B=\iint_{0<r<y<1}\sigma^6J^{-1}u_r^2+J(u_y^2-\pi^2W\rho u^2)
 +\sigma^3\iint_{v<0} |\nabla u|^2-\pi^2We^{2\alpha v}u^2 .
$$
The integrands are grouped by the indicated domains. Dirichlet boundary applies off the seam. On the left retain **all** sine modes $n\ge2$ and no first mode. At the seam match those higher modes. Prescribe trace coefficient 1 on the right first normalized sine; the minimum $b_*$ satisfies $Z=k_0\sigma^{-4} b_*$. Hence $F_*=k_0\sigma^{-4}(T+1)b_*$. On variation fields the first trace is zero.

Write $D=2.15+3\kappa-2.8\kappa^2$, $\delta=D-Q$. The pointed-window proof gives
$\mathcal B\ge\delta(-\mathcal B_Q)$ separately on right and left for variations. This uses the full affine pencil, **not** a condensed left form. Thus the $Q=0$ form $\mathcal B_0$ satisfies $\mathcal B_0\le (D/\delta)\mathcal B$. In the $\mathcal B$ norm the shape-form bounds used below are
$$
\begin{array}{c|cc}
 & \text{form} & \partial_Q\text{ of form}\\ \hline
 (T+1)\mathcal B & 1.70D/\delta & 1.34/\delta\\
 A\mathcal B & .55D/\delta & .50/\delta .
\end{array}                                                         \tag{2}
$$
To check, let $K=\sigma^6 J^{-1}u_r^2,\ V=J(u_y^2-\pi^2\rho u^2),\ U=\pi^2J\rho u^2$ on the right, integrating in $y$ at each $r$. Then $V\ge1.79rU$ by the first moving transverse eigenvalue and $\rho\le(1-.105r)^{-2}$. Also $1\le J\le1+.224r,\ \rho\le1+.25r,\ J\rho\le1.53$. Put $a_0=\tan(\alpha r)/(m+\tan(\alpha r))\le.101r$, $b_0=m\tan(\alpha r)/(1-m\tan(\alpha r))\le.112r$, $L=1+b_0-a_0\in[1,1.112]$. The right density of $(T+1)\mathcal B$ is
$$
 -LK+LV-[2b_0+2\kappa Q(1+3b_0-a_0)]U.
$$
This is between $-1.112K-2\kappa Q U$ and $1.112V$ as $2\kappa Q\le1.04$. Integrate and use $K+V$ in integral at least $2\kappa D U$ in integral, $1.112+Q_c/D<1.66$ (for $Q_c=1.40$ use $D>2.59$, for $1.28$ use $D>2.47$, and otherwise $Q_c\le1.23, D>2.264$). The left part cancels. For $A$, put $p=A\log J=\alpha r(a_0+b_0)/(\sin(\alpha r)\cos(\alpha r))\le.215r$, $l=A\log\rho=2\chi rJ\le.245r$. The right density is $-pK+pV-[l+2\kappa Q(p+l)]U$. This gives (2) directly. On the left use $|2\alpha v e^{2\alpha v}|\le 1/e$ and $\int |u_y|^2\ge4\pi^2\int u^2$ for bounds $W/(3e)$ and $2\kappa/(3e)$ relative to $\mathcal B_0$; $D<2.88$. All mixed bounds follow after differentiating the displayed densities in $Q$. For fixed $\alpha>0$ all these form differentiations are ordinary bounded perturbations on the fixed energy space. No derivative at $\alpha=0$ is needed.

## 3. Paired residuals, including shape derivatives

A trial $U_*$ is an explicit right polynomial with first trace exactly 1 and **exact minimizing continuation** of its higher trace into $v<0$. The continuation may depend on all parameters. Put $\mathcal R=\mathcal B(U_*,\cdot)$ on variations, $e=\mathcal B^{-1}\mathcal R$. Then
$$
 E=\mathcal B(U_*,U_*)-b_*=\mathcal R e,\qquad
 (T+1)E=2[(T+1)\mathcal R]e-[(T+1)\mathcal B](e,e)
$$
and likewise for $A$ without $+1$. The identity holds for any parameter-dependent trial. The full $\mathcal B$ remains affine in $Q$; derivatives of the continued left channels occur in $\mathcal R$.

All $Q$ jets use the convention $f_i=\partial_Q^i f/i!$, applied **after** the chosen shape derivative. The divided derivative step at order $i$ uses the factor $2/(i Q_c)$ in both the field and scalar routines. For upper bounds $r_i,s_i,u_i$ on the dual norms of jets of $\mathcal R,(T+1)\mathcal R,A\mathcal R$, put $z_{-1}=0,\ z_i=r_i+z_{i-1}/\delta$; these bound $\|e_i\|_{\mathcal B}$ by the resolvent equation. With $*$ denoting jet convolution, bounds on the errors in $b_*$ through jet 3 and in its two shape expressions through jet 2 are
$$
 (r*z)_i,\qquad 2(s*z)_i+[1.70D(z*z)_i+1.34(z*z)_{i-1}]/\delta,\qquad
 2(u*z)_i+[.55D(z*z)_i+.50(z*z)_{i-1}]/\delta.                    \tag{3}
$$
This is `baseerror`. Additional scalar errors for computing $\mathcal B(U_*,U_*)$ are charged separately.

Here is the dual test. A residual on a variation $w$ has the representation
$$
 \int Xw_r+Yw_y-fw+\sum_{n\ge2} g_n w_n(0).
$$
For arbitrary polynomial fluxes $P_1,P_2$ we may replace $(X,Y,f,g)$ by
$(X-P_1,Y-P_2,f+\partial_rP_1+\partial_yP_2,g-P_1(0,\cdot))$, by integration by parts. On $\sigma\in[a_0',b_0']$, set $k=.37(a_0')^2$, $D_0=2.15+3k-2.8k^2$, $\delta_0=D_0-Q_c$. Round these four weights **up** to integers:
$$
 s_x=\frac{3.06D_0}{\delta_0(a_0')^6},\qquad
 s_y=2.5\left(1+\frac{1.53}{\delta_0}\left(\frac1{2k}+Q_c\right)\right),\qquad
 s_f=\frac{5(.371)^2}{(a_0')^2\delta_0},\qquad s_g=\frac{1.44}{(a_0')^3}.
$$
The squared dual norm is at most
$$
 s_x\|X\|^2+s_y\|Y\|^2+s_f\|f\|^2+s_g\sum_{n\ge2}\frac{|g_n|^2}{\pi n}.          \tag{4}
$$
Indeed use right Cauchy shares $.4,.4,.2$ with the $K,V,U$ controls above, $1/(2\pi^2\kappa)=k_0^2/\sigma^2$, and for the left trace use half-line minimization with constant potential, $\pi\sqrt{n^2-W}\ge\pi n/1.44$. The $s_y$ bound uses $\int u_y^2\le\int J u_y^2\le\mathcal B_R+W\int U$. Since $D$ increases and $D/\delta$ decreases with $\kappa$, (2)–(3) may use $D_0,\delta_0$ in the same expressions.

## 4. Finite fields; infinite edge Gram

Use tensor Chebyshev polynomials in the three affine coordinates $(\sigma,\chi,Q)$ normalized to $[-1,1]^3$. A bound for any field norm is the sum over its coefficients of that norm. Trial coefficients come from an untrusted floating-point proposal of degrees $(6,4,10)$, rounded to dyadics. An exact projection in the first trial basis direction enforces the first trace, including all nonconstant parameter coefficients. Flux and continued-fraction proposals are likewise untrusted; their defects are checked as continuous polynomials.

For clarity, the spatial basis in `basis` and `mulspace` uses
$$
 z=(y-r)/(1-r),\qquad
 (1-r)^{i+d}[z(1-z)]^{d/2}P_i^{(d,d)}(2z-1)P_j^{(2i+2d+1,0)}(2r-1).
$$
The trial uses $d=2,\ i+j\le N$, hence zero values on $y=r,1$; the two fluxes use $d=0,\ i+j\le N+2$. The latter orthogonal basis has squared mass $[(2i+1)(2i+2j+2)]^{-1}$. The derivative and inclusion matrices follow by expanding the polynomials and integrating $r^a y^b$ as $1/[(a+1)(a+b+2)]$. Multiplication by $r$ is the ordinary three-term Jacobi recurrence. Right residuals retain total spatial degree through $N+14$, sufficient for all degree-12 multipliers; no lower projection is used for their norm. In the scalar energy the higher components vanish by orthogonality against the trial.

For $d_n=\pi n$, the edge data consist of a polynomial flux, the trial trace multiplied by $d_n$ and by $d_n^{-1}$, and a finite correction through $n=28$. The full Gram weighted by $1/d_n$ is used in (4), with no neglected higher-frequency trace of these polynomials. Indeed an edge basis polynomial $p(z)=[z(1-z)]^{d/2}P_i^{(d,d)}(2z-1)$ has sine coefficient zero for $n+i$ even and otherwise
$$
 2\sqrt2\sum_{j\ge0}(-1)^j p^{(2j)}(0)d_n^{-2j-1}.
$$
This is finite by integration by parts. Thus every infinite Gram entry reduces to sums of powers of $d_n^{-1}$ over one parity for $n\ge2$. All exponents are $\ge2$ because $d=2$ vanishes at the endpoints. For the scalar energy, pair the same three boundary terms with the ordinary trace instead of using a flux.

The functions `zetas`, `harmonic`, `modes` use Euler's alternating transform for $\sum(-1)^{n-1}/n^s$, 700 outer terms with remainder at most $2^{-700}$ by the positive Laplace integral (the forward differences are between 0 and 1). The unsigned total weight of the retained transform is $350$. Convert by $1/(1-2^{1-s})$, then split parity and remove $n=1$. The Machin formula for $\pi$ uses 180 alternating terms in each arctangent. Before final conversion, rounding of the reciprocal powers and parity sums costs less than $2^{30}2^{-700}$ per factor: there are at most 769 unit truncations per power and the transform weights and conversion as above. Each edge endpoint derivative used is checked below $2^{164}$; the fewer than $2^{10}$ products per Gram entry, including their factor 8, still leave error well below $2^{-280}$. The fixed-point conversions there allow a further unit for truncation.

## 5. Analytic remainders for the cap and continuation

### Right multipliers

Set $\eta=\sigma^6,\ t=\chi r$. As a function of $t$, $J_\eta'=J_\eta^2+\eta,\ J_\eta(0)=1$. The three multipliers are
$$
 \sigma^6/J=\eta J_{1/\eta}(-\eta t),\qquad J=J_\eta(t),\qquad J\rho=J_\eta''(t)/[2(1+\eta)].
$$
These follow by differentiating $J$; $J'=(1+\eta)\rho$. Write $J=\sum A_n(\eta)t^n$. The recurrence has nonnegative coefficients and $\deg A_n\le n$; $A_n/(1+\eta)$ has nonnegative coefficients for $n\ge1$ by the same recurrence. Retain $n\le12$ and $\sigma$ Chebyshev degree through 12. The code computes the sum of the omitted absolute $\sigma$ coefficients with weight
$$
 10^{-n}\left(n+1+\frac{2 b_0'i^2}{3(b_0'-a_0')}\right)
$$
for Chebyshev index $i>12$, and checks $<10^{-11}$. This covers either shape derivative (including the $+1$) by $\|T_i'\|_\infty=i^2$, and costs $<10^{-13}$ without derivative by the weight itself.

For $n\ge13$ both first multipliers use the majorant $A_n(1)$, the third uses $(n+2)(n+1)A_{n+2}(1)/4$. The shape weights on these are at most $n+3$: on $\eta^j t^n$, $T+1$ has multiplier $n+1-2j$, $A$ has multiplier $n$. The sums at $t=.1$ are respectively $<3.38\cdot10^{-12},2.94\cdot10^{-10}$ and with weight $n+3$ are $<5.5\cdot10^{-11},4.8\cdot10^{-9}$. For example use the displayed recurrence through $n=28$ and $A_n(1)\le2^n$ by induction for the remaining geometric tails. Thus `op_tail` uses the following inclusive bounds:
$$
\begin{array}{c|cc}
 & \text{raw} & \text{either shape}\\\hline
 \sigma^6/J,\ J&6\cdot10^{-12}&3\cdot10^{-10}\\
 J\rho&4\cdot10^{-10}&8\cdot10^{-9}.
\end{array}
$$
Multiply the last row by the jet bounds $9.87(2.04,.742,0,0)$ of $\pi^2 W$. Both shapes fix $W$. Convolve the bounds with the corresponding trial field $u_r,u_y,u$ and include its derivative by the product rule. Multiplication by $\sqrt{s_x},\sqrt{s_y},\sqrt{s_f}$ respectively gives the additional dual errors. Pair with the trial fields themselves, again by convolution and product rule, for additional energy errors.

### Closed channels

For $n\ge2$, write $u_n$ for the prescribed higher trace and let $\nu=\pi/\alpha$. The decaying solution on $v<0$ is proportional to $J_{n\nu}(\nu\sqrt W e^{\alpha v})$; the argument is below the order, hence the normalization is nonsingular (also follows by left positivity). Its derivative at 0 is $d_nu_n-\pi H_{1,n}$ where
$$
 H_{j,n}=u_n W^{j/2}J_{n\nu+j}(\nu\sqrt W)/J_{n\nu}(\nu\sqrt W),\qquad
 2(n+j\alpha/\pi)H_{j,n}-WH_{j-1,n}-H_{j+1,n}=0\quad(j\ge1).
$$
At each fixed positive $\alpha$ the large-order series gives decay in $j$, or one can use positive descending ratios in this recurrence (the minimal branch has successive ratio $\le1$ by backwards induction since $W\le2.04,\ n\ge2$). Thus the recurrence may be inverted on the weighted space below. It and its bounded inverse give ordinary differentiated residual equations for positive aperture. In particular no estimate requires termwise absolute differentiation at $\alpha=0$.

Use trial $H_0=u$ exactly. For $2\le n\le28$ propose polynomials of degrees $(9,6,12)$ for $1\le j\le21$, then zero, computing the defects also at $j=22$. For $n\ge29$ take only $H_{1,n}=Wu_n/(2n)$ beyond $H_0$. This gives the boundary functional coefficients
$$
 \sigma^3\left[d_nu_n-\frac{\pi^2 W}{2d_n}u_n+
 \mathbf1_{n\le28}\pi\left(\frac{W u_n}{2n}-\widehat H_{1,n}\right)\right].
$$
Use the norm $\sum_{j\ge1}\gamma^{j-1}\|H_j\|_{\ell^2(n)}$ separately for the two blocks. The inverse defect estimate with zero initial data is
$$
 \Delta\|H\|+\|(2j\alpha/\pi)H_j\|\le\|\mathrm{defect}\|,
 \qquad \Delta\le2n_{\min}-1/\gamma-2.04\gamma.
$$
This is the triangle inequality on each diagonal followed by summation; use $(\gamma,\Delta)=(.41,.72)$ and $(.05,37)$ respectively. The trial tail defect is only at $j=1,2$, hence bounded by the jet product of $W(.032+.025W)/29$ with the trace norm, using $\alpha/\pi<.032$. For $A$ add the undifferentiated trace in that estimate; $T$ fixes $\alpha,W$. Bound the high trace norm including each parameter jet by the edge derivative norm divided by $29\pi$ from Parseval. The Euclidean norm of its shifted Legendre coefficients dominates that derivative norm.

If $r_i$ are the recurrence defect jet bounds, use
$e_i=(r_i+.742\gamma e_{i-1})/\Delta$ with $e_{-1}=0$. The $T$ equation has the same bound with differentiated defects. The $A$ equation adds $\Delta e_i$ of the undifferentiated problem to the numerator, because the displayed diagonal estimate also bounds $\|(2j\alpha/\pi)H_{j,i}\|$ by that quantity. This applies to the errors, not to the trial fields. Multiply by $\pi (b_0')^3\sqrt{s_g/(\pi n_{\min})}$ for additional dual errors. The $+1$ in $T+1$ cancels differentiation of $\sigma^3$. For energy errors use $\pi(b_0')^3$ and pair with the trace jets by the product rule. This is `bound` and `leftloss`; no cut in the number of closed channels is left unpaid.

## 6. Scalar pressure integral

In the compact-cap angular derivative formula change variables to write
$$
 I=\int_0^\infty e^{-t} K_0(\sqrt W t\,\mathrm{sinhc}(\alpha t/(2\pi)))\,dt .
$$
Here $\mathrm{sinhc}(z)=\sinh(z)/z$. At $\alpha=0$ direct integration using $K_0(x)=\int_0^\infty e^{-x\cosh y}\,dy$ gives
$I_0=\arctan(\sqrt{W-1})/\sqrt{W-1}=\int_0^1(1+(W-1)s^2)^{-1}ds$. Put $\epsilon=\alpha^2/(24\pi^2)$ and $\mathscr D=2W\partial_W$. The approximation is
$$
 I=I_0+\epsilon\mathscr D(\mathscr D+1)(\mathscr D+2)I_0+\mathcal E .
$$
Indeed $\epsilon t^2-(\epsilon t^2)^2/2\le\log\mathrm{sinhc}(\alpha t/(2\pi))\le\epsilon t^2$ from the series and $\log(1+s)\ge s-s^2/2$, and two integrations by parts generate the $t^2$ moment. The absolute errors in $\mathscr D^j\mathcal E$, $0\le j\le4$, are bounded by
$$
 10^{-9}(33,113,565,3710,30100).
$$
For detail, Taylor's integral remainder in the log argument costs $\epsilon^2(M_{j+1}+M_{j+2})/2$, where
$$
 M_i=\sum_{k=1}^i {i\brace k}(4+k)!\frac{k^k4^4}{(4+k)^{4+k}}
$$
and braces are Stirling numbers of the second kind. In the exponential integral, the argument factor $c(t)=\sqrt W\cosh y\,\mathrm{sinhc}(\alpha t/(2\pi))^\theta$ at any fixed $0\le\theta\le1$ is nondecreasing. For each Touchard term use $q=t(1+c(t))$, $dq/dt\ge1+c(t)$, to bound the integral of $t^4(tc(t))^k e^{-t(1+c(t))}$ by $(4+k)!$ times the supremum of $c^k/(1+c)^{4+k}$ divided by $1+\cosh y$; that last reciprocal integrates to 1. This proves the bounds, even with the varying intermediate argument. For $Q$ jets use $\partial_W=\mathscr D/(2W)$ and $\partial_W^2/2=(\mathscr D^2-2\mathscr D)/(8W^2)$, $2\kappa<1$.

The function `series` computes 74 terms of each required Taylor series at $W=3/2$ via $2W(W-1)I_0'+W I_0=1$ (here $'$ is ordinary $\partial_W$). The alternating center sum takes 512 terms; its error $<2^{-512}$ propagated through the recurrence by at most $5^{87}$, then through five Euler and two ordinary derivatives, is negligible ($<10^{-60}$). For an explicit Taylor tail, on $|W-1.5|=1.2$ the integral for $I_0$ has denominator of modulus $\ge.3$. Each $\mathscr D^j I_0$ through $j=5$ is bounded by $2^j\sum_{k=0}^j{j\brace k} k! 9^k/.3$, hence even the linear combinations here are $<10^{11}$. Since $|W-1.5|\le.54$, the tail after 74 terms including either of two ordinary divided derivatives is bounded by $10^{11}\sum_{i\ge74}(i+2)^2(.45)^i<10^{-10}$, with room for the center errors and the small $\epsilon$-weighted term.

## 7. Arithmetic and replay

After the initial rational and high precision sine matrices, the paired sources use coefficient balls in units $2^{-54}$. For a sum of products, the integer center accumulator is the sum of $m_1m_2$, its error accumulator the sum of $|m_1|r_2+r_1(|m_2|+r_2)$. The outgoing radius uses the ceiling after **adding the absolute discarded integer remainder**. Tensor Chebyshev multiplication uses $2T_jT_k=T_{j+k}+T_{|j-k|}$ directly on all three axes, including repeated indices. C++ accumulates in signed 128-bit integers with overflow guards. The weighted squared norms first bound each coefficient magnitude below $2^{56}$ and the weights below $2^{13}$, so each individual product is below $2^{125}$; accumulation is checked separately. Weighted mass terms round upward in (4); square roots are checked by integer squaring. The floating-point proposal and the displayed decimal diagnostics are not the tests. All strict comparisons use integer or rational bounds, including the last test $>1/10000$.

Scalar expressions in (1) use the same Chebyshev arithmetic with degree caps $(9,7,12)$ and an additional uniform radius. Each dropped coefficient is charged in absolute value, every input radius is propagated by the product inequality, and radii are never differentiated. Inverse powers of $\sigma$ through order 4 use the binomial series at the center through degree 18 with twice the first neglected absolute term (successive ratio $<1/2$). In particular the program feeds (3) into the scalar model only **after** computing the trial jets. Before multiplying out (1) it restricts the nine scalar entries of its matrix to each quarter of the $Q$ interval by two successive half-interval Chebyshev substitutions, retaining every error radius and charging substitution roundoff. These entries are still derivatives in the original variable $Q$. It then checks positivity by the constant coefficient minus the sum of all other absolute coefficients and the radius, applying exact half-interval Chebyshev substitutions cyclically if that bound does not exceed $.001$, to depth at most nine. The closed boxes actually verified include $\chi=0$ in the coefficient tests.

With both companion sources in the same directory, use Python 3 with NumPy, SciPy, GNU C++17 and assertions enabled:

```
OPENBLAS_NUM_THREADS=1 python3 thin_pointed_family.py
```

The first replay gave the following downward-shortened bounds for (1). The chart-specific $N$ denotes trial degree parameter and $Q_c$ the tested energy ceiling.
$$
 \begin{array}{c|cc|rr}
 \sigma&N&Q_c&\text{first}>&\text{curvature}>\\\hline
 [.87,1]&16&1.40&.41055&.02008\\
 [.80,.87]&16&1.40&.41263&.01358\\
 [.736,.80]&16&1.40&.35375&.01089\\
 [.69,.736]&16&1.40&.31792&.00855\\
 [.63,.69]&16&1.28&.28053&.00630\\
 [.57,.63]&16&1.28&.25213&.00375\\
 [.515,.57]&18&1.23&.23347&.00330\\
 [.46,.515]&20&1.20&.21881&.00257\\
 [.415,.46]&20&1.18&.20934&.00144\\
 [.365,.415]&22&1.17&.20069&.00105\\
 [.328,.365]&24&1.15&.19633&.00149
 \end{array}
$$
These numerical values document slack rather than define the test; proposal roundoff on different platforms need not reproduce the exact same last digits. This is a finite continuous-domain certificate with analytic spectral and residual control. It is not computationally free.

## Appendix. A third-tone envelope at every smaller scale

For the pointed charts $0<\chi=m\alpha\le.1$ and $0<\kappa=(2\pi^2m^2)^{-1/3}\le.20$, one has
$$
                       \boxed{Q_3<1.10+\kappa .}
$$
In particular the range $\kappa\le.04$ only needs $Q<1.14$. This value bound is independent of the curvature certificate.

Set $q=1.10+\kappa$, $W=1+2\kappa q$. Translate the comparison sector to $d=m\kappa$. At the right seam the cap contains $0<v<my$ since $g'(y)\ge m$. Write $l=1-v/m$ and use the trial $l^{p-1/2}\sqrt2\sin(\pi(1-y)/l)$ on this inscribed subcap, zero elsewhere, with $p=1/\kappa$. The trace at $v=0$ is the unit first sine. The derivative of the normalized moving sine costs $(\pi^2/3+1/4)/(m^2l^2)$ with zero mixed term by normalization. Thus its energy in the strip with $e^{2\alpha v}$ replaced by 1, an upper bound, is
$$
 \frac1m\left[\frac{p^2+\pi^2/3+1/4}{2p-1}
       +\pi^2m^2\left(\frac1{2p-1}-\frac{W}{2p+1}\right)\right].
$$
After multiplication by $m\kappa$ this is bounded above by
$$
 \frac{1+3.54\kappa^2}{2-\kappa}+
 \frac{1-2q+q\kappa}{4-\kappa^2}
 < .400.
$$
Indeed the numerator of the second term is $\le1-2.2+.26<0$. The matching sector on $[0,d]$ costs at least $z\cot z$, where
$$
             z^2=\frac{(1+2\kappa q)\exp(2\kappa\chi)-1}{2\kappa}.
$$
This is $<1.46$ by monotonicity of the positive power series, so $z\cot z>.45$. Thus the true cap accepts the whole first-sine plane of negative directions in the comparison sector.

For the third sector zero apply the pointed-window Airy test with $T=2\kappa\chi^{2/3}$ and $\sigma_{\rm test}=2\kappa z^2$. Jensen's inequality for its integral, using mean $3/5$, reduces the test to
$$
      \frac{z^2}{\chi^{2/3}(1+1.2\kappa z^2)^{2/3}}>5.523>5.521+T^2/16.
$$
At fixed $\kappa$ the left side decreases with $\chi$ since $\chi\partial_\chi\log(z^2)=\chi(1+2\kappa z^2)/z^2<.15$. At $\chi=.1$ we have $z^2\ge y=1.2+1.23\kappa+.2\kappa^2$ by the quadratic exponential bound. The test increases with $z^2$, and
$$
 y^3-.01(5.523)^3(1+1.2\kappa y)^2>0.
$$
For instance the seven degree-six Bernstein coefficients on $[0,.20]$ exceed respectively $.043,.058,.068,.070,.062,.043,.008$. This proves the envelope.
