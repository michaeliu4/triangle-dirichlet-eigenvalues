# A welded finite-height slab and the entire comparable arm arc

This is a regional proof with substantive exact arithmetic. A single polynomial family on a two-dimensional parameter rectangle bridges the earlier finite thin wedge to the seven-fifths region. Its geometry uses the analytic welded two-space pencil and the one-arm seam flux. No assumption of a finite-dimensional spectral truncation is used.

## 1. Statement and global consequence

For longest side 1 and apex $(a,h)$ set $b=1-a$, and put
$$
 \omega=4h^2,\quad u=\log\omega,\quad Y=(a-b)^2/(ab),\quad
 R=\lambda_2/\lambda_1,\quad S=\lambda_3/\lambda_1 .
$$
Throughout the rectangle
$$
             .045\le\omega\le.069,\qquad 0\le Y\le4/3                           \tag{1}
$$
the first three tones are simple and
$$
 (\log R)_u>.049,\qquad \det D_{u,Y}(\log R,\log S)>.00025 .                     \tag{2}
$$
This includes the smooth quotient derivative at the symmetric wall. Here $0\le Y\le4/3$ is equivalent to $|a-b|\le1/2$.

In the angular convention of the physical-gap and finite thin arm notes, this gives **strict angular order on the whole arc $\tan\psi\ge\sqrt3/7$ of every fixed-$R$ contour**, with no lower cutoff on $R>1$. Thus two triangles on these rays with the same first three tones are congruent. No conclusion against arbitrary partners in the complementary rays is inferred.

Indeed put $\theta=\pi/6-\psi$, $\delta^2=(1-\rho)/(1+\rho)$ for the equilateral cometric radius $\rho$, $d^2=\cos^2\theta+\delta^2\sin^2\theta$. Projection gives
$$
 h=\frac{\sqrt3\delta}{2d^2},\qquad |a-b|=\frac{\sqrt3(1-\delta^2)\cos\theta\sin\theta}{d^2}.
$$
For $\tan\theta\le1/(2\sqrt3)$, equivalent to this arc, $d^2\ge12/13$ and $|a-b|\le1/2$. Thus $\rho\ge.962$ gives $\omega\le 3(19/981)(13/12)^2<.069$. The finite thin arm note covers $\omega\le\pi^2/216>.045$ with the same orientation: both $(u,Y)$ increase separately in its two arguments $(\tau,(a-b)^2)$. The Jacobian from $(\delta,\theta)$ to $(u,Y)$ is positive on open rays since $h$ increases in both, while $|a-b|$ decreases in $\delta$ and increases in $\theta$.

For the inner part, the previous broad-sector continuation through seven-fifths covers at least $\rho=.962$ on every such ray: its broad angle is $2\theta$, so $w=3\tan^2(2\theta)\le144/121<1.47$ and the outer radius is $.962 f(w)\sqrt{1+w/3}$, with $f=1-.16w+.027w^2$. On $[0,1.5]$,
$$
 f^2(1+w/3)-1\ \ge\ w(.01333-.02707w+.01466w^2)\ \ge\ 0
$$
by expansion and the negative discriminant. The sign there in $(\rho,2\theta)$ is negative, agreeing with (2). Use the independent strict global radial derivative for $R$ and the previous inner continuation to obtain at each admissible $R$ the continuous ray graph; $\log S$ increases strictly in $\theta$ along it. This uses orientation on the **whole** graph in these rays, not local overlap alone. The equilateral endpoint is separate by strict radial order.

## 2. The operator and a uniform fourth-tone barrier

In the rest of the proof rescale to altitude one. The runs are $a/h,b/h$. Set $t=\sqrt Y$, $P=\omega(1+Y/4)$. On the reference right arm $\Omega=\{0<y<x<1\}$ use the spaces $X,D$ of the welded arm note (zero trace on $y=0,x=y$, in $D$ also on $x=1$). The mass on $X\oplus D$ is the sum of squared norms and the energy, after labeling the difference component by the shorter arm first, is
$$
 A(p,q)=\|p_y\|^2+\|q_y\|^2+P\big(\|p_x+t q_x\|^2+\|q_x\|^2\big).                 \tag{3}
$$
The horizontal eigenvalues of this coefficient matrix are $h^2/a^2,h^2/b^2$, hence lie in $[.020,.276]$. The pencil is analytic locally in $\omega,t$, and reflection in $t$ is the sign reversal of the second component.

We use
$$
                        \lambda_4>\ell=18+120\omega .                          \tag{4}
$$
For this step work in the physical altitude-one triangle, with horizontal coordinate $X_0$ measured from the seam. Its height is $d_0=1-h\max(-X_0/a,X_0/b)$. Decompose vertically into $F(X_0)\sqrt{2/d_0}\sin(\pi y/d_0)$ and an orthogonal field $w$. Projection of the horizontal derivative as in the welded wall extension §2 gives the lower form
$$
 .89\|F'\|^2+\int \frac{\pi^2}{d_0^2}|F|^2+
 \left(4\pi^2-\frac{.89}{.11}\,3.54\cdot.276\right)\int d_0^{-2}\|w\|^2 .
$$
Here the last coefficient exceeds 31, since the squared horizontal height slope is at most $.276$. The scalar function $F$ is continuous at the seam and vanishes at either tip by the weighted estimate. With $M=\max(-X_0/a,X_0/b)$, use the tangent to $\pi^2/(1-hM)^2$ at $hM=s$ and extend $F$ by zero to the line. The scalar fourth level is at least
$$
 \frac{\pi^2(1-3s+z(1-s))}{(1-s)^3},\qquad
 z=e_4(.89\omega/\pi^2)^{1/3},
$$
where $e_4>6.39$ is the fourth level of $-\partial^2+M$ from the physical-gap note §2. At $s=z/(3+z)$ the bound is $\pi^2(1+z/3)^3>9.86(1+.945\omega^{1/3})^3>18+120\omega$. The last step follows by concavity and substitution at $.045,.069$ (lower bounds $23.51,26.34$ respectively). Since $31>\ell$, any nonpositive four-plane for $A-\ell$ would project injectively to a scalar one, proving (4).

## 3. Single-rectangle polynomial tests

The companion triangle_welded_finite_slab.py uses the graded arm spaces and exact seam flux from §3 of the welded wall extension. Here use angular and radial indices $i\le16,j\le24,\ i+j+1\le32$, again including the appended radial vector of index zero in $X$ only. The flux data degrees are now $(20,31)$. The flux Gram uses horizontal row weight $1/50$ and vertical weight one, by (3). Thus for residuals $B_X,B_D$ on the two spaces separately their squared dual bounds, computed by these Grams with the same arbitrary completion in the Dirichlet sector as before, can be **added** to bound the full squared $A$-dual norm. They also bound the separate dual norms with respect to the corresponding diagonal blocks of (3). The $X$ residual must include the horizontal seam derivative of **both** components, as in the function forms of the companion.

The mass-unit trial proposals (not assumed exactly normalized) are obtained by solving the retained pencil at product Chebyshev roots, aligning at $(.057,0)$ and interpolating the levels and components in bidegree $(7,11)$ for
$$
                   \omega=.057+.012\xi,\qquad Y=2(1+\chi)/3 .
$$
Strip the factor $t$ from the $D$ component in rows 1 and 3, and from the $X$ component in row 2, before interpolating. Write the result, in order of same and opposite blocks for each row, as
$$
 f=(p,tq),\quad \alpha\text{ the trial level},\quad
 B=(A-\alpha)f=(G,tH),\quad g=\langle B,f\rangle,\quad n=\|f\|^2-1 .
$$
Here $p,q$ are ordered by row, not necessarily as in (3). All polynomials after stripping are rounded to dyadic coefficients of denominator $2^{60}$. No spectral property of the proposals is assumed. The replay uses the same integer balls, denominator $2^{117}$ and checked 26-bit signed product limbs as the preceding note; NumPy and SciPy are needed with assertions enabled. Each scalar inequality is proved by Bernstein controls on the whole rectangle, using angular degree at least 30. For vector norms use the convexity bound on controls, and adjacent differences times degree with factors $23/8,3/4$ for $u,Y$ derivative bounds, since $\omega/.024\le23/8$.

Here are the strict bounds for value, $u$ and $Y$ derivatives. Use ordinary mass norms on the trial components and the above flux bounds on residual components:
$$
 \begin{array}{c|ccc}
              &0&u&Y\\\hline
 p,q&1.01&1&1\\
 G,H&.00035&.002&.002\\
 |g|&.000001&.00002&.00002\\
 \alpha&-&8&.6
 \end{array}\qquad |n|<.00001 .
$$
Writing $a,b,c$ temporarily for the three trial levels, the scalar bounds are
$$
 \begin{gathered}
 13<a<14,\quad 17.7<b<19.6,\quad21.8<c<24.9,\qquad
 b-a>4.4,\quad c-b>3.9,\quad 21c<20\ell,\\
 X_i=\partial_u\log\alpha_i,\qquad Z_i=\partial_Y\log\alpha_i,\quad
 |X_i|<.30,\quad |Z_i|<.022,\qquad
 |X_i-X_j|<.17,\quad |Z_i-Z_j|<.031,\\
 X_2-X_1,\ X_3-X_2>.05,\qquad \det[1,X,Z]>.00050 .
 \end{gathered}
$$
The logarithmic inequalities are tested after clearing positive denominators.

## 4. Singular angular derivative and true error

Put $\Delta=.00035\sqrt{7/3}$, bounding the full dual residual. As $\Delta^2<.03^2(1-|n|)/(\alpha+.03)$ each proposed level has spectrum within $.03$ by the inverse-energy residual estimate in the preceding note. These intervals are disjoint and below $\ell$, so (4) proves simplicity and indexing. At $Y=0$ the same residual forces each level in its specified sector, hence the order natural, Dirichlet, natural. The nontarget multipliers $\mu/|\mu-\alpha|$ are bounded by $21$ in all rows by §3 and (4). With aligned true mass-unit eigenvector $\phi$, error $e=\phi-f$, $l=\lambda-\alpha$, the same spectral decomposition as in the preceding note gives
$$
 \begin{aligned}
 \xi_0&=.51(.00001+21^2\Delta^2/12.9),&
 \|e\|_A&\le\eta=\sqrt{21^2\Delta^2+25\xi_0^2}<.0113,\\
 \|e\|&\le E=.28\eta,& |l|&\le d=1.011(.000001+21\Delta^2)<.0000071 .
 \end{aligned}
$$

For either derivative the paired identity is
$$
 l'=g'-2l\langle\phi,f'\rangle+2\langle e,B'\rangle+
                   \langle e,(A'-\alpha')e\rangle .                            \tag{5}
$$
Write $A=A_0+tU$ for the block diagonal and explicit off-diagonal parts. The regular derivative in $Y$ means holding only the **explicit** $t$ factors in $(p,tq),(G,tH),A_0+tU$ constant. Thus the regular form derivative is bounded by $1.25A$: it is the horizontal part of (3) divided by $4+Y$ plus $P\|q_x\|^2$ in the notation of (3). Also $0\le A_u\le A$. The regular derivatives of $f,B$ in either variable have norms below $2,.004$ in mass and actual dual energy respectively.

Keep $g_Y$ intact. The singular terms on the right in (5) combine to
$$
             -l\|q\|^2-T,\qquad
 T=\langle e_o/t,(A_{0,o}-\lambda)e_o/t\rangle ,
$$
with $o$ for opposite and $s$ for same block. Indeed $(A_{0,o}-\lambda)e_o/t=-H-Ue_s+lq$ by the opposite equation. Completing the horizontal square in either direction in (3) gives
$\|e_o\|_{A_{0,o}},\|e_s\|_{A_{0,s}}\le\sqrt{1+Y}\,\eta$.
For $Y\ge.05$ the upper part of $T$ therefore costs at most $21\eta^2$, the lower at most $25\eta^2/(12.9\cdot.05)$, so $|T|\le39\eta^2$.

For $0<Y\le.05$ the opposite multiplier $\mu/|\mu-\lambda|$ in $A_{0,o}$ is at most 25. In fact compare to its pure sector at $Y=0$ for this same $\omega$. The diagonal natural and Dirichlet operators grow in the form order by factors at most $1.0125,1.0125\cdot1.05$, respectively. The first Dirichlet level is between $17.67$ and $19.63\cdot1.0125\cdot1.05<20.88$, and the second is above $\ell$ by (4) on the wall. These control rows 1 and 3 since $c+.03<20\ell/21+.03$. For row 2 the first natural level is below $14.03\cdot1.0125$, and the second exceeds $21.77$. The claimed multiplier follows in each case. As the norm of $U$ between these two block energies is at most one, the opposite equation yields
$$
 |T|\ \le\ 25(.00035+1.025\eta+.28d\cdot1.01)^2.
$$
Both bounds give $|T|<.005$. The estimates extend to zero by simplicity and reflection of the eigenvalues.

Now (5) gives
$$
 \begin{aligned}
 |l_u|&\le.00002+4d+.008\eta+\eta^2+8E^2<.00036,\\
 |l_Y|&\le.00002+4d+.008\eta+1.25\eta^2+.6 E^2+.005+1.01^2d<.0054 .
 \end{aligned}
$$
Thus the changes in the trial logarithmic columns are below $.00003,.00043$, respectively, by adding $.30d,.022d$ in the numerators and dividing by $12.9$. The determinant loss is below
$3(.031\cdot.00003+.171\cdot.00043)<.00023$.
This proves (2).
