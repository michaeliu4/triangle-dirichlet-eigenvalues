# The eight-fifths continuation: tall sector beyond the third-tone switch

Regional result with substantive exact-arithmetic assistance. It extends the tall arm of the seven-fourths proof using one continuous chart. It is not a statement about the complementary broad arm or a global solution.

## 1. Domain and conclusion

Use the tall angle $\theta$ increasing from tall toward broad, $r=\rho\cos\theta$, $w=3\tan^2\theta$, $\sigma=r\sqrt{w/3}$, and $R=\lambda_2/\lambda_1,\ S=\lambda_3/\lambda_1$. The new region is
$$
 \boxed{\quad .78\le s\le.88,\qquad 0\le w\le2/3,\qquad r=s-.12w.\quad}         \tag{1}
$$
The first three levels are simple in (1), and
$$
 (\log R)_s<-.596,\quad
 \det D_{s,w}(\log R,\log S)>.010,\qquad
 R(.88,w)<8/5 .                                                              \tag{2}
$$
On the last left-hand side the first coordinate is $s$. The tall wall is included using even derivatives in the shear. This avoids the earlier third/fourth crossing: the three levels now all have even primary parity.

The inner edge overlaps the previous tilted tall continuation, since $.78-.12w\le .78-.09w$ and $.78-.12w\ge.70$. Thus the earlier union and (1) cover every radius up to $.88-.12w$ in the tall sector $0\le w\le2/3$. Strict global radial decrease of $R$ puts every fixed $R\ge8/5$ graph inside this cutoff on those rays. The sign in (2) means $S$ increases toward tall at fixed $R$ as before, since tall $\theta$ decreases in that direction. At $w=2/3$ this outer radius in the broad coordinates is $r_b=.80(1+\sqrt{2/3})/2$ and $w_b=((3-\sqrt{2/3})/(1+\sqrt{2/3}))^2$. For a complete eight-fifths conclusion a matching result through that angle on the other arm is needed. Equal outer radii at the split are not required if both one-sided outer values of $R$ are strictly below $8/5$.

## 2. Geometric spectral barriers

On $|x|<y<1$ use the tall operator and its axial part
$$
 A=H+rV+\sigma U=k\left[-(1+r)\partial_{xx}-(1-r)\partial_{yy}/3+
  2\sigma\partial_{xy}/\sqrt3\right],\quad
 k=9/(4\pi^2),\quad A_0=H+rV .
$$
Use the equilateral Schur test through energy 200 from the previous sector proofs. The rank-three penalty is $100LL^*$ with columns obtained by rounding the three lowest retained Ritz vectors at $(r,\sigma)=(.79,.20)$ to denominator $2^{36}$. We claim
$$
 \lambda_4(A)>\ell=6.9-13.5(s-.78),\qquad
 \lambda_{1,\mathrm{odd}}(A_0)>7.22-4(r-.70)\ge L_o=6.9-4(s-.78).            \tag{3}
$$
For the first bound let $u=.78,.88$, $T=.48$, and use the ten points
$$
 r_j=u-.36 T^2\binom j2/6,\qquad
 \sigma_j=uTj/4-.36 T^3\binom j3/4,\qquad 0\le j\le4.
$$
They are the degree-four Bernstein controls of $(r,\sigma)=(u-.36t^2,ut-.36 t^3)$ on $0\le t\le T$, including $t=\sqrt{w/3}$. Thus $(s,r,\sigma)$ lies in the convex hull of the ten triples $(u,r_j,\sigma_j)$, and the same affine lower comparison for $A+100LL^*$ at the controls suffices throughout. Restrict to the common codimension-at-most-three kernel. For the second bound use the odd restriction without penalty at $r=.70,.88,\sigma=0$ and affine interpolation. Explicitly, for $W=rV+\sigma U$, retained projection $P$, complementary projection $Q$, and desired lower comparison $l$, the script uses
$$
 \tau=\frac{1+\lfloor10^8\sqrt{r^2+\sigma^2}\rfloor}{10^8},\quad
 C=P(\tau H+W)P,\quad K=C+\frac{PWQWP}{(1-\tau)200-l} .
$$
The Schur lower bound is $(1-\tau)H_P-l+X^*C+CX-X^*KX$ plus the penalty if included, using a dyadic $X$ proposed from $K^{-1}C$. This follows by the same square-completion bound from $\tau H+W>0$ as in the tilted broad proof. After any parity restriction, positivity is checked by exact dominance after a dyadic congruence.

The same controls give $\rho<.894$, $\sigma^2<.64^2(1-r^2)$ and the form bound
$$
 A\ \ge\ (\partial_x)^*\partial_x/10+(\partial_y)^*\partial_y/200 .
$$
For the last bound test the two-by-two matrices at the vertices using $k>.2279$. The same bound holds for $A_0$ by reflection and averaging. It follows that
$$
 A\ge .6^2 A_0,\qquad
 \|A_0^{-1/2} U A_0^{-1/2}\|<2.11,\qquad
 \|A^{-1/2} A_s A^{-1/2}\|<10.5.
$$
Indeed the last two bounds use $1/\sqrt{1-r^2}$ and $\sqrt{11/9}/(1-.894)$ respectively. Also $\sigma<.378$ since $(s-.12w)\sqrt{w/3}$ increases with $w$ here, and $\sigma_s<.472$.

## 3. One polynomial trial family

Use the tilted tall proof's Jacobi bubbles and curl-improved dual flux, with the new weight
$$
 D(F)^2=10\left(\|f_x\|^2+20\|f_y\|^2\right),\qquad
 \partial_x f_x+\partial_y f_y=F .
$$
By the form comparison above $D(F)$ bounds $\|A^{-1/2}F\|$ and $\|A_0^{-1/2}F\|$. The flux map is linear and the parity mask makes the two parities orthogonal in its norm. Use even $p$, odd $q$ and trial pair $(u,a)$ with residual
$$
 u=p+\sigma q,\qquad B=(A-a)u=P+\sigma Q,\quad
 P=(A_0-a)p+\sigma^2 U q,\quad Q=(A_0-a)q+Up .
$$
In this section $P,Q$ are not projections. Set $g=\langle B,u\rangle,\ n_0=|\|u\|^2-1|$. The exact tape gives the following strict upper bounds. Each triple consists of value, $s$ derivative, $w$ derivative; use ordinary norm on $p,q$ and the flux norm on $P,Q$.
$$
 \begin{array}{c|ccc}
 &1&2&3\\\hline
 p&(1.01,2.66,.255)&(1.01,5.12,.4)&(1.01,7.29,.58)\\
 q&(.487,2.51,.228)&(.877,4.86,.38)&(2.11,20.2,1.2)\\
 P&(.0032,.05,.0063)&(.0026,.041,.0076)&(.001,.025,.009)\\
 Q&(.0084,.122,.031)&(.0069,.102,.032)&(.0036,.074,.024)\\
 (|a_s|,|a_w|)&(3.23,.09)&(9.44,.23)&(16.6,.32)
 \end{array}
$$
All three have $|g|<10^{-8}$, $|g_s|,|g_w|<10^{-6}$ and $n_0<2\cdot10^{-7}$. For the three trial levels $a,b,c$ in order,
$$
 \begin{gathered}
 2.16<a<2.46,\qquad3.43<b<4.28,\qquad4.79<c<6.24,\qquad
 b-a>1.2,\quad c-b>1.3,\\
 11c<10\ell,\quad11(c+.03)<10 L_o,\quad
 29a<19(b-.03),\quad38b<28(c-.03).                                           \tag{4}
 \end{gathered}
$$
Here and below the variable $a$ in a single-mode formula denotes that mode's trial level.

For replay, triangle_tall_eight_fifths.py uses the previous integer-ball formulas, scale $2^{390}$, bubble degree 16, and corrected flux from all curl potentials through degree 21, with the factor 20 on the second component in the correction Gram. Chebyshev roots in $s=.83+.05x$, $w=(1+v)/3$ propose trials of bidegree $(11,10)$, aligned by the axial vectors at $.83$, rounded to denominator $2^{42}$, and parity projected. These are only proposals: the proof uses exact Bernstein control bounds throughout the full rectangle. Derivatives in power coordinates use factors $20,3$; adjacent Bernstein differences use degree times $10,3/2$ respectively. For the outer edge use the last $s$ control row. Run with assertions enabled and preferably OPENBLAS_NUM_THREADS=1.

## 4. Isolation and parity transfer

For one mode use $P,Q,p,q$ also for the norm bounds in §3, with subscripts denoting derivative norms. Write $\delta=(P^2+.378^2 Q^2)^{1/2}$. The three bounds for $\delta$ are $.00451,.00369,.00169$. Each trial level within $.03$ must see spectrum: otherwise $\delta^2\ge .03^2\|u\|^2/(a+.03)$, contradicting these estimates. The three intervals are disjoint and below (3), so identify exactly the first three simple levels. In particular $\lambda_1(A)>2.13$ and also $\lambda_1(A_0)>2.13$ by reflection and averaging.

At a target level $\lambda$ align its unit vector $\phi$ to have nonnegative pairing with $u$. For every nontarget eigenvalue $\mu$, and respectively every odd wall eigenvalue $\nu$, (3) and (4) give
$$
 \frac{\mu}{|\mu-a|}\le C,\qquad \frac{\nu}{|\nu-\lambda|}\le C_o,\qquad
 C=(2.9,3.8,11),\qquad C_o=(1.65,3,11)
$$
in level order. The nontarget upper neighbors use (4), the lower neighbors use the trial differences minus $.03$. For the first two odd comparisons use $\nu>6.5$ against $2.49,4.31$; for the third use the moving $L_o$.

Set $E=\|\phi-u\|$, $\eta=\|\phi-u\|_A$, $d=|\lambda-a|$. The spectral expansion gives
$$
 \xi=.51(n_0+C^2\delta^2/2),\qquad
 \eta\le (C^2\delta^2+\xi^2(a+.03))^{1/2},\quad E\le\eta/1.45,\quad
 d\le1.011(|g|+C\delta^2).
$$
Indeed the squared off-target energy is at most $C^2\delta^2$, the squared off-target mass at most $C^2\delta^2/2$, and the aligned overlap exceeds $\sqrt{.99}$, differing from 1 by at most $\xi$. In $g$, the off-target contribution has absolute value at most $C\delta^2$. Finally
$$
 \eta_0=\|\phi-u\|_{A_0}\le\eta/.6,\qquad
 O=\|(\phi-u)_{\rm odd}\|_{A_0}/\sigma
 \le C_o(2.11\eta_0+.69 d q+Q).
$$
This follows by projecting $(A-\lambda)(\phi-u)=-B+(\lambda-a)u$ onto odd parity and dividing by $\sigma$.

## 5. Derivative and outer-edge checks

Use the same paired first variation as in the tilted broad proof:
$$
 (\lambda-a)'=g'-2(\lambda-a)\langle\phi,u'\rangle
 +2\langle\phi-u,B'\rangle+\langle\phi-u,(A'-a')(\phi-u)\rangle .
$$
Here
$$
 A_w=-.12 A_s+\frac{r^2}{6\sigma}U,\qquad
 \sigma_w=-.12\sigma_s+\frac{r^2}{6\sigma},\qquad r^2/3<.259 .
$$
For the regular terms combine the parities in quadrature by ordinary or dual flux orthogonality. For singular terms $U$ reverses parity, and $\|\phi_{\rm odd}\|/\sigma\le q+.69 O$. Thus
$$
\begin{aligned}
 |(\lambda-a)_s|\le{}&|g_s|+2d\sqrt{p_s^2+(.472q+.378q_s)^2}
 +2\eta\sqrt{P_s^2+(.472Q+.378Q_s)^2}+10.5\eta^2+|a_s| E^2,\\
 |(\lambda-a)_w|\le{}&|g_w|+2d\sqrt{p_w^2+(.12\cdot.472q+.378q_w)^2}
 +2\eta\sqrt{P_w^2+(.12\cdot.472Q+.378Q_w)^2}
 +1.26\eta^2+|a_w|E^2\\
 &+.259[d q(q+.69 O)+OQ+2.11\eta_0 O].
\end{aligned}
$$
The formulas extend by even analyticity at zero shear.

The scalar tape for $X_i=(\log a_i)_s,\ Z_i=(\log a_i)_w$ gives
$$
\begin{gathered}
 |X_i|<4,\quad |Z_i|<.1,\quad |X_i-X_j|<2.1,\quad |Z_i-Z_j|<.1,\\
 X_1-X_2>.6,\qquad
 (X_2-X_1)(Z_3-Z_1)-(X_3-X_1)(Z_2-Z_1)>.022,\\
 8a-5b>.10\quad\text{on }s=.88 .
\end{gathered}
$$
Direct substitution from §§3–4 into the derivative inequalities gives
$$
 \begin{array}{c|ccccc}
 &d&|(\lambda-a)_s|&|(\lambda-a)_w|&|(\log\lambda)_s-X_i|&|(\log\lambda)_w-Z_i|\\\hline
 1&.000060&.0043&.0019&.0022&.0010\\
 2&.000053&.0052&.0032&.0017&.0010\\
 3&.000032&.0086&.0147&.0019&.0032
 \end{array}
$$
The logarithmic losses use the derivative loss plus $4d$ or $.1d$ divided by the trial lower bound minus $.03$. In the determinant with leading column 1, perturb the radial column first and the angular column second. The loss is at most $.1\cdot.0058+2.104\cdot.0052<.012$. The boundary comparison survives with margin above $.099$. This proves (2).
