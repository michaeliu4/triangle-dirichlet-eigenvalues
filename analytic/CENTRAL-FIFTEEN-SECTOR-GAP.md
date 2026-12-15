# A shorter virtual-sector comparison for the fourth tone

Analytic barrier for the further central fixed-tip continuation. It improves the pole comparison by not using the largest physical radius as the circular cutoff.

Write $k=\tan(\alpha/2)$, $T=k^{1/3}$ and $w=s^2$ as in the fixed-tip quarter proof, with
$$
                   .266\le T\le.301,\qquad 0\le s\le\sqrt{1.14}.
$$
For the quarter proof's scaled matrix $M$, the fourth eigenvalue satisfies
$$
             \boxed{\qquad \lambda_4(M)>\ell
                =2.466(1+2.65T^2)^3(1-.508 k).\qquad}                           \tag{1}
$$

## 1. A cut to the right of the center

Take the physical wedge $|x|<ky,\ y<1+sx$. The scaled eigenvalue for $M$ equals $k^2$ times its ordinary physical eigenvalue: the quarter chart map gives a base $y=1-k^2s^2+sx$ before rescaling, canceling the other factor $(1-k^2s^2)^2$ of its scaled energy. As in the fixed-tip Dirichlet cap, use logarithmic radius $v=\log r/\alpha$ and angle $\theta=\alpha(\eta-1/2)$, $0<\eta<1$. Then $v<g(\eta)=-\alpha^{-1}\log(\cos\theta-s\sin\theta)$ and the energy shifted by $\ell$ is
$$
          \int |\nabla U|^2-\Lambda e^{2\alpha v}|U|^2,\qquad
                         \Lambda=\alpha^2\ell/k^2.
$$
The bounds $k<.028,\ \alpha<.055,\ \ell<4.71$ give $ 16<\Lambda<20$ using $\alpha/k\ge 2(1-k^2/3)$ and $T\ge.266$.

Extend by zero to the right. Let $F(v)=\int_0^1U(v,\eta)\sqrt2\sin(\pi\eta)\,d\eta$. At $v\ge v_*=.007$ the support lies entirely in $\eta>1/2$, since $\max_{\eta\le1/2}g\le \alpha^{-1}\log\sec(\alpha/2)\le.126\alpha<.007$. Also $\max g<.56$: the maximum is attained at the right endpoint and
$$
      g(1)=\frac{\log(1+k^2)/2-\log(1-ks)}{\alpha}
        \le \frac{k/2+s/(1-ks)}{2(1-k^2/3)}<.56 .
$$
Thus $\Lambda e^{2\alpha v}<21.3$ on the support. By Dirichlet Poincaré on the half interval and Cauchy with sine projection norm $1/\sqrt2$, the shifted energy to the right of $v_*$ is at least
$$
          2\int_{v_*}^\infty |F'|^2+(4\pi^2-21.3)|F|^2
             \ \ge\ 2\sqrt{4\pi^2-21.3}\,|F(v_*)|^2
             \ >\ |F(v_*)|^2/.120
$$
when the trace is nonzero. For zero trace the right-hand energy is strictly positive unless the field vanishes there.

On $v\le v_*$ drop all angular modes but the first: the others cost strictly positive energy when nonzero. Continue $F$ linearly to zero at $v=.127$. This continuation costs at most $|F(v_*)|^2/.120$ in the first-channel shifted form because $\pi^2-\Lambda e^{2\alpha v}\le0$ there. Consequently a nonpositive four-plane for the shifted full energy would project injectively to a nonpositive four-plane of the first angular channel in the circular sector with radius $R_*=\exp(.127\alpha)$. Injectivity follows from the strict cost of the complementary modes and the part to the right.

## 2. A radial Airy lower bound

Set $\nu=\pi/\alpha$, $C=\nu^2-1/4$ and let $\zeta_4$ be the fourth positive zero of $\operatorname{Ai}(-x)$. In the first angular channel the ordinary radial change $\sqrt r$ gives the one-dimensional Dirichlet operator with potential $C/r^2$. The tangent to this potential at $r=r_0$ is $3C/r_0^2-2Cr/r_0^3$. Extend the interval to the left half-line ending at $R_*$ with this affine potential. Its fourth level is
$$
       \frac{3C+\zeta_4(2C)^{2/3}}{r_0^2}-\frac{2CR_*}{r_0^3}.
$$
The choice $r_0=R_*/(1+\zeta_4(4/C)^{1/3}/3)$ gives the lower bound $C R_*^{-2}(1+\zeta_4(4/C)^{1/3}/3)^3$ before multiplying by $k^2$.

For completeness $\zeta_4>6.78$. Use the elementary Airy constants of the pointed map proof: $B(x)=\operatorname{Ai}(-x)/\operatorname{Ai}(0)$ has coefficients $1,A,0$, $.728<A<.730$, $c_j=-c_{j-3}/(j(j-1))$ thereafter. At $x=6.78$ the sums through degree 99 at the two endpoints of $A$ are between $-.018$ and $-.016$, with tails below $10^{-20}$ by a geometric bound in each residue class. There is no zero through 2, since before the first zero $B\le1+Ax$ and hence $B\ge1+Ax-x^3/6-Ax^4/12>0$ there (concavity of the latter polynomial reduces it to endpoints). Consecutive zeros through $6.78$ have spacing at least $\pi/\sqrt{6.78}>1.20$ by the Dirichlet inequality between them. Thus there are at most four, and the negative sign precludes exactly four.

Finally
$$
 k^2C\ge(\pi^2-k^2)/4>2.466,\qquad
 \frac{\zeta_4}3(4/C)^{1/3}>
  \frac{6.78}3(16/\pi^2)^{1/3}(1-k^2/3)^{2/3}T^2>2.65T^2,\qquad
 R_*^{-2}\ge1-.254\alpha\ge1-.508 k.
$$
The radial fourth level in the scaled units is strictly above (1), ruling out the four-plane.
