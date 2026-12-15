# A larger analytic Dirichlet margin and smaller three-sample window on the pointed cap

This sharpens the two-forcing cap test and the compact outer-cap reduction. Use their notation with $m\ge1$, acute aperture $\alpha$, $\chi=m\alpha\le.10$, $\kappa=(2\pi^2m^2)^{-1/3}<.371$, $W=1+2\kappa Q$. Write $b$ for the shorter base fraction. Then
$$
\begin{gathered}
 D=2.15+3\kappa-2.8\kappa^2,\\
 \boxed{\quad \mathcal A_D>0 \text{ on zero first trace}; \qquad
 0<Q_1<Q_2<Q_3<1.50,\qquad Q_3<1.40\text{ if }b\le.10.\quad}             \tag{1}
\end{gathered}
$$
Here $\mathcal A_Q$ is the retained form with prescribed first trace and all closed channels attached. In particular
$\mathcal A_Q\ge(D-Q)(-\partial_Q\mathcal A_Q)$ on zero first trace for $Q<D$ before minimizing the closed channels. This is a uniform resolvent bound, **not** yet a curvature sign.

## The Dirichlet margin

Use the scaled horizontal variable $\xi=v/(m\kappa)$ and inverse wall coordinate $r$, $g(r)=v$. As in the cap test, $r\le\kappa\xi\le H(r):=r+.112r^2$, and $\rho=e^{2\alpha v}\le(1-.105r)^{-2}$. The projected form on the right is bounded from below by the moving-sine estimate there, now retaining the fraction
$$
 L=\frac{3-2\kappa D}{3-2\kappa D+7.08\kappa^3}
$$
of the first longitudinal derivative square. Indeed, with $W_*=1+2\kappa D<3.14$ put
$$
 A(r)=\tfrac12\{(1-r)^{-2}-1-W_*[(1-.105r)^{-2}-1]\}.
$$
Then $A(r)\ge0$, and the first transverse potential is at least $A(r)/\kappa-D$. The cost on the higher modes is at most
$$
 \frac{L}{1-L}\frac{3.54\kappa^2}{(1-r)^2}
 =\frac{3/(2\kappa)-D}{(1-r)^2}.
$$
This is covered by their transverse reserve, strictly for each fixed shape, using $\pi^2/3+1/4<3.54$. The left closed modes are positive since $W_*<4$.

Take $r_0=1.4\kappa/(1+1.4\kappa)$,
$s=A'(r_0)/H'(r_0)$ and $P=[A(r_0)-sH(r_0)]/\kappa$. We have $0<s<3.6$ by $(1-r_0)^{-3}<3.6$, and $A''>2.89$, so $A-sH$ is strictly convex and minimized at $r_0$. Thus
$$
       A(r)/\kappa-D\ge s\xi+P-D.
$$
The first coefficient vanishes at zero and extends by zero past the tip. Its Dirichlet Airy energy is at least $2.337(Ls^2)^{1/3}$. This exceeds $D-P$ across the whole range. Here is one short polynomial check: multiply
$$
 2.337^3 Ls^2-(D-P)^3
$$
by $(1+1.7136\kappa)^3(1+1.253\kappa)^9(3-2\kappa D+7.08\kappa^3)/3$. After the removable factor in $P$ cancels, this has degree 21 and all Bernstein coefficients on $[0,.371]$ exceed $.285$. For transparency, the first three exceed $.285,.342,.437$ and the last three exceed $331,281,64$, respectively. This proves strict positivity and hence coercivity by ellipticity for fixed parameters. The resolvent bound follows by subtraction, since the full form is affine in $Q$.

## The virtual extension

Use the square trial of the pointed-map note with $d=.33$ and $W_0=1.30$. Fix $q$ equal to $1.40$ or $1.50$, $W=1+2\kappa q$, and let
$$
 \sigma=W e^{.66\alpha}-1,\qquad 0<\alpha=\pi\sqrt2\,\chi\kappa^{3/2}.
$$
The translation of the circular sector to $v=d$ lowers the eigenvalue threshold by the factor $e^{-.66\alpha}$. It transfers to the true triangle whenever
$$
 \pi\sqrt\sigma\cot(.33\pi\sqrt\sigma)>
                Z_\square(W_0)+Z_\square'(W_0)(W-W_0),
 \qquad
 Z_\square(u)=p\cot p+2/(2-u),\quad p=\pi\sqrt{u-1}.                      \tag{2}
$$
In fact the left side lower-bounds the energy of any sector solution restricted to $[0,d]$ per unit squared seam amplitude; the right side is the cost upper bound of the antisymmetric Helmholtz extension on $0<v<y<1$, contained in every such cap. This uses only the first transverse sine in the sector trials.

To check (2), take $\chi=.10$ as the worst case. The left side decreases concavely in $\sigma$ by minimization, before its first pole. Its argument increases convexly in $\kappa$; hence it is concave in $\kappa$ against the affine right side. At zero the margin exceeds $.012$. At $.371$ the two sides are respectively $>1.627$ and $<1.564$ for $q=1.40$, or $>1.523$ and $<1.461$ for $q=1.50$, with $\sigma<1.26$ in both cases. This proves transfer including dimension, as a negative test field cannot be replaced by zero.

## The third sector root

The exponential sector comparison with $T=2\kappa\chi^{2/3}$ in the compact-cap note gives three negative directions if
$$
 \frac{\sigma}{T}\left(\int_0^1\frac{(3/2)\sqrt t}{1+\sigma t}\,dt\right)^{2/3}
                 > 5.521+T^2/16.                                       \tag{3}
$$
Here $T^2/16<.0016$. The left side is increasing in $\sigma$ at fixed $T$, with logarithmic elasticity between $1/3$ and $1$. At fixed $\kappa$ and $\sigma=(1+2\kappa q)e^{.66\alpha}-1$ it therefore decreases with $\chi$: the positive contribution to the logarithmic derivative is at most
$.66\alpha(1+\sigma)/\sigma\le .066\pi\sqrt{2\kappa}\cdot 2.26/(2q)<.16$, against $2/3$.

Put $H_0=1+c\kappa^3$, using $(q,c)=(1.50,0)$ in general and $(1.40,1.63)$ in the physical range $b\le.10$. Then $\chi\le.10/H_0$; indeed in the latter case
$$
 \chi\le m\tan\alpha\le .1-.9\tan^2\alpha
       \le .1-1.8\pi^2\chi^2\kappa^3.
$$
If $\chi>.10/H_0$ then $1.8\pi^2\chi>1.63$, a contradiction. We can consequently test (3) at $\chi=.10/H_0$. There
$$
 \frac{\sigma}{2\kappa}\ge \frac{J}{H_0^2},\qquad
 J=q H_0^2+(1+2q\kappa)(.2407\kappa H_0+.0214\kappa^2),\quad U=2\kappa J
$$
by the three-term exponential lower bound, using $.66\pi/\sqrt{2\cdot .371}>2.407$. The integral in (3) admits the Gaussian lower bound at every $z\ge0$
$$
 \int_0^1 \frac{(3/2)\sqrt t}{1+zt}\,dt\ge
            \frac{1+(23/45)z}{1+(10/9)z+(5/21)z^2}.
$$
Indeed the monic orthogonal quadratic is $t^2-(10/9)t+5/21$. The cubic Hermite interpolant at its two roots is a minorant by the nonnegative fourth derivative; its integral is the rational expression by the first four moments.

Use $\sigma\ge U/H_0^2$ in the increasing left side of (3), then this minorant. Cubing, it suffices to check
$$
 J^3(H_0^2+(23/45)U)^2
       -.01\cdot5.523^3(H_0^4+(10/9)UH_0^2+(5/21)U^2)^2>0 .
$$
For $c=0$ this has degree 17 and all Bernstein coefficients on $[0,.371]$ exceed $.176$; for $c=1.63$ its degree is 32 and they all exceed $.067$. This proves (3) and hence (1), using the usual simplicity and lower-window arguments of the prescribed-trace reduction.

All three one-variable polynomial checks above use the single formula
$\sum_{j=0}^i [.371^j\binom ij/\binom nj]\,[x^j]p(x)$ for the $i$th coefficient of a degree-$n$ polynomial $p$. For the Airy checks, use the series and $.728<A<.730$ from the pointed-map note: $B(2.337)>.0016$ and $B(5.521)<-.0006$, using degree 84 with tail $<10^{-8}$. Together with the two intervening signs there this gives a third zero below $5.521$. The first zero is above $2.337$ since a second zero before $2.337$ is excluded by comparison with frequency $\sqrt{2.337}$ and the positive initial slope.
