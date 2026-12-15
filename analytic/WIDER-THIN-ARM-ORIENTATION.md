# Angular continuation to a shorter run of one tenth

This is a **computer-assisted** extension of the finite-height orientation note. The geometry, two full-space residual norms and paired transfer are retained. Each control applies to one continuous bivariate family, not a sample of spectra. No claim on the entire contour is intended.

Use the preceding physical-arm notation, after reflecting if necessary:
$$
 s=a-b,\quad \tau=(2h/\pi)^{2/3},\quad R=\lambda_2/\lambda_1,
 \quad N=\lambda_3/\lambda_1.
$$
The additional wedge is
$$
 \boxed{1/2\le s\le4/5,\qquad 0<\tau\le2/15.}                                       \tag{1}
$$
On (1) the first three levels are simple, $\det D_{\tau,s}(\log R,\log N)>0$, and $R>5/4$ on the outer height $\tau=2/15$.

Combining with the first wedge and independent global radial order, this gives the entire arc
$$
 1<R\le 5/4,\qquad \tan\psi\ge\sqrt3/19 .
$$
Indeed on such a ray the limiting shorter apex fraction $b_0=\sin\psi/\sin(\psi+\pi/3)$ is at least $1/10$. The actual $s$ decreases with $\delta$, and $\tau$ increases, as in §1 of the first wedge. If $s\ge1/2$ when $\tau=2/15$, a point at ratio at most $5/4$ must occur earlier. Otherwise the ray has entered the preceding wedge by then, and $R>5/4$ at $\tau=1/6$. Use the positively oriented map of that note on both sides of the join. Equality of the raw reflected derivative on the broad isosceles axis is only the symmetry factor; the even-coordinate derivative there is strict.

## 1. Analytic change of constants

Use the physical-gap proof with the same $0\le E\le10$ window but $\rho=.88$. The worst high margin in (4) of that proof is
$$
 22.5-10-(.88/.12)\cdot3.54(2/3)^2>.95.
$$
The phase lower bounds $e_i>1.60,3.57,5.08,6.39$ did not require $b\ge1/4$ (the upper bounds there did). The Liouville lower comparison still applies, giving $\Lambda_1>1.53$ and
$$
 \Lambda_4>D_4=6.12(1+.35p+.08p^2),\qquad p=6.12\tau
$$
exactly as before. No isolation of the lower spectrum is assumed in this use of the comparison.

The first proof's two residual norms in (3) are replaced by
$$
\begin{aligned}
 \Delta&=.89P_1+1.60|B_1|+.366\,b_{1/2}P_2+1.03\,b_{1/4}B_2^*,\\
 \Gamma&=.72P_1+1.30|B_1|+.44\,b_{1/2}P_4+1.11\,b_{1/4}B_4^*,
\end{aligned}                                                                       \tag{2}
$$
where $x=\tau/(8/3+\tau)$, $t=21x$, and $b_\alpha$ is the fifth Taylor polynomial of $t^\alpha$ at $1$. For $0\le t\le1$ its value is at least $t^\alpha\ge(15\tau/2)^\alpha$. To verify (2) the energy-unit bounds in §3 there become $\|U\|<.89$, $\|U_r\|_{[-1]}<2.865$, from $1/\Lambda_1+\tau<.89^2$ and $\pi\tau/(2\min l)\le2\pi/3$. The stronger dual argument gives
$$
 \|\sqrt{n^4-1}\,U_n\|\le\sqrt{\tau(2/1.53+\tau)}<.44\, b_{1/2},
 \qquad
 \|\partial_\eta U_r\|_{[-1]}/\pi<
 \sqrt{1/1.53+1/15}+(2\pi/3)\sqrt{4/3}(1/1.53+2/15)<2.76 .
$$
In the trace apply the square root to the original $\tau$-dependent bound, not to the degree-five majorant. All other steps are unchanged.

## 2. Trial and continuous norming

The code companions are `thin_arm_extended.py` and `thin_arm_extended.cpp`; the same replay requirements as for the first wedge apply. The proposal geometry and constants are:
* $q=8/3$, $p=42x-1$, $w=(20s-13)/3$, degree $(19,15)$. Each arm is proposed separately, with a common scalar polynomial $z$ and the exact seam equality checked coefficientwise. No symmetry quotient at $s=0$ is needed. High sine factors $21x$ are retained.
* Transverse modes $1$ through $25$, Laguerre degrees $0$ through $31$, bulk weights computed through degree $57$. In (11) of the first wedge the same differentiation and projection identities apply. The discarded longitudinal coefficients start at $\binom{58}{31}21^{-27}<6\cdot10^{-20}$, ratio below $.11$. The bound for $W/\tau$ needs a factor $7.5$, and dot derivatives cost at most $k+33$. With the bounds below on the trial and its first derivatives, this still costs less than $10^{-10}$ in each norm. The sine tail uses the identical weighted Gram with $K=2048$ and $m\le25$; the same row error estimates hold since $(25/2048)^2<.00015$.
* The scalar norming grid is $520$ in each variable. Use $Q=3(41-p)$, $I_*=8(1+p)$ and the same cleared columns except $\mathcal B_i=Q(z_i)_s$. Degrees are at most $(62,45)$ after clearing all scalar tests, hence the original $2/100$ control ratio suffices. $|\partial_s T_j(w)|\le(20/3)15^2$ still gives error below one unit on the $2^{28}$ scale. The determinant tolerance here is $5\cdot10^6$ units at that scale for the hundred-scaled cleared inequality. The edge test at $p=1$ is univariate and uses the same angular grid.
* The vector grid uses 364 and 144 nodes, respectively. Write $y=(s^2-.65^2)/(1-.65^2)$, with $-.299<y<.377$. Clear denominators and balance by multiplying by
$$
  (1-x)^2(1+2x+3x^2)(1-y)^2\sum_{j=0}^7(j+1)y^j.
$$
This lies in $[.997,1]$ by the geometric remainder $1-y^8(9-8y)$. For $l=(33+3w)/40$ or $(7-3w)/40$ use the degree-five inverse-square-root approximants of the first note at $w/11$ or $-3w/7$, multiplying by $l$ for the direct square roots. Relative factors lie in $[.998,1]$. In counting degrees, the largest mass polynomial has degree 89; add 20 for the field and 19 for $z$, one for a dot derivative, four for the balanced radial denominator and five for $b_\alpha$. The vector bounds thus have degrees at most $(138,55)$ and the norming factor is below $1.48$. The scalar defects $g,n$ and their first derivatives have degrees at most $(130,64)$ after balancing since only Laguerre output through 31 enters; their norming factor is below $1.60$.

## 3. Scalar controls

In the preceding proof use $Z_i=(z_i)_s/(1+\tau z_i)$ instead of the even-coordinate $v$ derivative. Then $\det D_{\tau,s}(\log R,\log N)=(\tau/2)\det(1,\widehat X,\widehat Z)$. The scalar controls from the replay are
$$
\begin{gathered}
1.60<z_1<2.20,\quad3.50<z_2<4.70,\quad4.95<z_3<7.10,\\
z_2>2.01z_1,\quad z_3>1.375z_2,\quad61D_4>71z_3,\qquad|\dot z_i|<3,\\
|X_i|<11,\quad |Z_i|<1.15,\quad \det(1,X,Z)>.17,\\
|X_2-X_1|<4.2,\quad|X_3-X_2|<3.4,\quad|X_3-X_1|<7.4,\\
|Z_2-Z_1|<.50,\quad|Z_3-Z_2|<.33,\quad|Z_3-Z_1|<.82.
\end{gathered}                                                                     \tag{3}
$$
On the upper edge $\tau=2/15$ the same trial satisfies
$$
 8z_2-10z_1-15>.025 .
$$
Thus $R>5/4$ provided the scaled levels are within $.001$ as proved next.

## 4. Refined derivative estimate

Here is one useful cancellation in the paired residual argument. Set $n=M(Y,Y)-1$, $l_*=\Lambda-z$, $e=\phi-Y$, so $\|e\|_A=\eta,\ \|e\|_M=\beta,\ |l_*|=d$, as before. In identity (7) of the first orientation proof combine *all* terms with $l_*$:
$$
 -2l_*M(\phi,Y')-l_*M'(\phi,\phi)
      =-l_*\big[n'+2M(e,Y')+M'(e,\phi+Y)\big].
$$
This gains an additional error factor, particularly helpful when $\min(a,b)$ is small. Since $|A_s|\le5A,\ |M_s|\le5M$, $|\dot M|\le\tau A$ and $|\dot A|\le4.8 A$ by the same calculation as before, (3) now gives
$$
\begin{aligned}
 |(l_*)_s| &\le |g_s|+d\left[|n_s|+2\beta\|Y_s\|+5\beta(2+\beta)\right]
       +2\eta\Delta_s+5\eta^2+(5z+2.3)\beta^2,\\
 |\dot l_*| &\le |\dot g|+d\left[|\dot n|+2\beta\|\dot Y\|+.14\eta(6+\eta)\right]
       +2\eta\Delta_{\log\tau}+(4.8+.14z)\eta^2+3\beta^2 .
\end{aligned}                                                                     \tag{4}
$$
Here $|z_s|\le1.15(1+7.1\cdot 2/15)<2.3$. There is no singular parity factor.

The certified upper inputs are
$$
\begin{array}{c|rrrrrr}
i&\Delta&\Delta_{\log\tau}&\Delta_s&\Gamma&\|\dot Y\|&\|Y_s\|\\\hline
1&.0184&.198&.0531&.00115&.26&1.40\\
2&.0179&.173&.0445&.00111&.33&2.37\\
3&.0168&.149&.0536&.00105&.45&3.27
\end{array}                                                                         \tag{5}
$$
and
$$
 |n|<10^{-8},\quad|\dot n|,|n_s|<10^{-6},\qquad
 |g|<10^{-7},\quad|\dot g|<10^{-6},\quad |g_s|<4\cdot10^{-6}.
$$
As before, (5) puts spectrum within $.055$ of each trial level since $\Delta^2<.055^2(1+n)/(z+.055)$. These three intervals are disjoint by (3) and strictly below $D_4$. This proves simplicity and identification. The nontarget multipliers are bounded by $C=2.1,3.8,7.1$ respectively (for row 3, $D_4/(D_4-z_3)<7.1$). Apply the paired estimate (6) of the previous wedge with $10^{-8}$ in place of $2\cdot 10^{-9}$ for the normalization defect, then (4) above. The resulting upper bounds are
$$
\begin{array}{c|rrrrrrr}
i&\beta&\eta&d& |(l_*)_s|&|\dot l_*| &|\widehat X-X| &|\widehat Z-Z|\\\hline
1&.00242&.01891&.000346&.00390&.00934&.0200&.0040\\
2&.00422&.02065&.000343&.00446&.00953&.0204&.0046\\
3&.00746&.02707&.000339&.00872&.01249&.0263&.0088
\end{array}
$$
Here rounding is after substitution; one may use $2|\dot l_*|+(2+.14\cdot11)d$ and $|(l_*)_s|+.2d$ for the last two columns.

Perturb $X$ first in (3). The determinant loss is at most
$$
 .0200\cdot .33+.0204\cdot .82+.0263\cdot .50<.037 .
$$
Then perturb $Z$; the additional loss is at most
$$
 .0040\cdot3.45+.0046\cdot7.45+.0088\cdot4.25<.086 .
$$
The positive margin in (3) survives, proving the stated determinant and outer interface.
