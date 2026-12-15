# Finite fixed-tip cap: a pole-free Dirichlet chart and exact monotonicity of the virtual phase

Analytic comparison on actual triangles. The earlier finite virtual-wall criterion posited a force-normalized cap inverse, positive virtual phase derivative, a sample window and indexing. Here a **Dirichlet** normalization and a translation identity supply these facts without assuming that the first-trace force problem is invertible. The last angular curvature comparison remains separate.

## 1. A single cut for all bounded slopes

Take the angle $\alpha=2\arctan k$, $0<k\le.037$, and the triangle between the two rays $|x|<k y$ from the origin and the base $y=1+sx$ with $|s|\le1.1$. Write
$$
 (x,y)=e^{\alpha v}(\sin\theta,\cos\theta),\quad
 \theta=\alpha(\eta-1/2),\quad 0<\eta<1,\quad
 v<g(\eta)=-\alpha^{-1}\log(\cos\theta-s\sin\theta).
$$
Then the problem in conformal coordinates is
$$
              -\Delta U=\lambda e^{2\alpha v}U,\qquad
              \lambda=\alpha^2\lambda_{\rm physical}
$$
with Dirichlet conditions. By reflection take $s\ge0$ in the estimates. We have
$$
           s(\eta-1/2)\le g(\eta)<s(\eta-1/2)+.023 .
$$
Indeed $g''=\alpha(1+s^2)/(\cos\theta-s\sin\theta)^2<.179$ and the midpoint values of $g,g'$ are $0,s$. Put $c=-.56$, to the left of the entire cap boundary. Write $\mathcal B=\{c<v<g(\eta)\}$ and $\mathcal L=\{v<c\}$ within the strip. The weight is $W=e^{2\alpha v}$.

Use the **full** cap on $\mathcal B$ and on $\mathcal L$ only angular sines of index $n\ge2$. Impose Dirichlet conditions on the physical boundary, identify the high traces at $v=c$, and prescribe the first sine trace coefficient of the cap there to be one. Here $\phi_n=\sqrt2\sin(n\pi\eta)$. The admissible pair space is affine in $H^1$ and nonempty by a smooth cut lift of $\phi_1$ (the cap has length at least $.01$). In this space set
$$
 M(\lambda)=\min\left\{
       Q_\lambda(U)=\int_{\mathcal B\sqcup\mathcal L}(|\nabla U|^2-\lambda W|U|^2)
                      \right\}.                                              \tag{1}
$$
We will show:

1. Throughout $0\le\lambda\le21.1$ the tangent form in (1) is strictly coercive, uniformly, and the first three true levels are below $21.1$.
2. Let $p''+(\lambda W-\pi^2)p=0,\ p(c)=1,\ p'(c)=-M(\lambda)$, and let $D(\lambda)>c$ be its first zero. For $\lambda>0$, write $u=\log(\lambda/\pi^2)$ and $\mathcal H(u)=u+2\alpha D(\lambda)$. Then
$$
 \boxed{\quad
  p'(D)^2\,\mathcal H_u
     =\int_{v=g(\eta)}(\partial_n U)^2 n_v\,d\ell>0,\qquad
  \mathcal H(u_i)=\log\left(j_{\nu,i}^2/\nu^2\right),\
      \nu=\pi/\alpha,\quad 1\le i\le3 .\quad}                                   \tag{2}
$$
Here and below $U$ is the minimizer, not a full eigenfunction except at the actual sample values after restoring the first left channel. The three tones are simple.
3. The actual angular derivatives of the log levels have a single real analytic interpolation by normalized base pressure on this whole energy window.

## 2. Uniform cap coercivity and level window

On the tangent space the first trace at $c$ is zero. The left part has unweighted energy at least $4\pi^2$ times mass and $W\le1$. We prove that on the cap its unweighted energy is at least $23.25$ times mass. In fact, extend the field by zero toward larger $v$, let $z=v-c$, and decompose it at every $z$ as $F(z)\phi_1+w$ with $w\perp\phi_1$. Then $F(0)=0$ and $F$ is supported in $0\le z\le L=.583+s/2$ by the cap estimate. Thus the claimed mass bound for $s\le.55$ follows from the ordinary angular bounds $\pi^2,4\pi^2$ and the longitudinal bound $\pi^2/L^2$ for $F$, since $\pi^2(1+.858^{-2})>23.25$.

For $s\ge.55$ use a fraction $.52$ of the angular energy for the stronger bound $\pi^2 s^2/(L-z)^2$, because at that $z$ the field is supported in $\eta>1-(L-z)/s$ by the same estimate. Keep the other $.48$ for the ordinary angular bounds. Thus the $w$ coefficient is at least $(.52+.48\cdot4)\pi^2>24$; for $F$ the remaining scalar form besides $.48\pi^2$ has lower bound
$$
 \inf_{F(0)=0}\frac{\int_0^L |F'|^2+
          \int_0^L .52\pi^2 s^2(L-z)^{-2}|F|^2}{\int_0^L|F|^2}
 \ \ge\ \frac{[(.52\pi^2s^2)^{1/3}+\zeta\,4^{1/3}/3]^3}{L^2},
$$
where $\zeta$ is the first positive root of $\operatorname{Ai}(-x)$. Indeed take the tangent of the inverse square potential at an interior point and extend by zero to the Dirichlet half-line. If $C=.52\pi^2s^2$ and the tangency location is $rL$, the bound is $[C(1-3r)+\zeta(2C)^{2/3}(1-r)]/[L^2(1-r)^3]$; optimize at $r/(1-r)=\zeta(4/C)^{1/3}/3$. The bracket on the right with $\zeta$ replaced by $2.33$ is increasing on $[.55,1.10]$ since $2\cdot.583(.52\pi^2)^{1/3}>(2.33\cdot4^{1/3}/3)s^{1/3}$. Its value at $.55$ plus $.48\pi^2$ exceeds $23.28$. The elementary bracket $\zeta>2.33$ follows as in §2 of the welded wall extension: with the same Airy recurrence both endpoint Taylor sums at $2.33$ exceed $.015$, between the tested points $2.3,2.4$ which contain only one zero.

This proves the unweighted claim. On the cap $\lambda W\le21.1\exp(.148\cdot.573)<22.98$, so the shifted form is uniformly coercive on the tangent space. In particular the stationary field is unique and depends real analytically on the energy and local positive-angle parameters, after straightening the cap by its positive length $g-c$. On the left, analyticity of the weight as a bounded multiplier holds locally at every $\alpha>0$.

For the third level, a circular sector of radius $1/(1+k|s|)$ and the same tip is contained in the triangle. A short elementary estimate is
$$
               (j_{\nu,3}/\nu)^2<1.97,\qquad \nu\ge42 .
$$
Indeed on the first sector channel use the logarithmic radius $x=-\nu\log r$ for unit sector radius. The quotient is $\int_0^\infty(f'^2+f^2)/\int_0^\infty e^{-2x/\nu}f^2$, decreasing in $\nu$ on each trial. Use $f_i=x^i e^{-d x}$ for $1\le i\le6$, $d=3/4$. For $p=i+j$ the shifted Gram at $\nu=42$ is
$$
 \frac{(p-2)!}{(2d)^{p-1}}\left(ij+\frac{p(p-1)(1-d^2)}{4d^2}\right)
              -\frac{197}{100}\frac{p!}{(2d+1/21)^{p+1}} .
$$
Successive ordinary diagonal pivots, by rational elimination in the order displayed, lie in $(-.14,-.13),(1.54,1.55),(-.79,-.78),(28,29),(32,33),(-107,-106)$. There are three negative directions, as required. Since $\nu>\pi/.074>42$, the sector trial gives $\lambda_3<1.97\pi^2(1+.037\cdot1.1)^2<21.1$.

## 3. Translation, no missed poles, and exact indexing

The cap solution has first-channel derivative $-M$ in the positive $v$ direction at $c$ by the weak equation and outward orientation on the cap. Its high data match the left field by stationarity. Thus on a neighborhood of the cut one may restore the first channel on the left by $p(v)\phi_1$, obtaining an ordinary weak solution of the full equation. This justifies local smoothness at the cut, also at its two straight-side endpoints by odd reflection. At the cap vertices use local convex polygon regularity after mapping back to the physical triangle; the map is smooth and nonsingular there. Standard cutoff integration on the left is legitimate by finite energy, or integrate to a sequence $v\to-\infty$ with vanishing cross-sectional energy.

A zero of $p$ exists for every $\lambda>0$ since $\lambda W-\pi^2$ eventually exceeds one; all its zeros are simple. At $\lambda=0$ one has $M(0)>\pi$: extend the cap field by zero to the right half-strip from $c$, and use the first sine trace and $\int (|F'|^2+\pi^2|F|^2)\ge\pi |F(c)|^2$, strictly since the exponential optimizer is not compactly supported. The left energy is nonnegative. Hence even at zero $p$ crosses zero a finite distance to the right, by the hyperbolic solution. The first zero $D$ varies analytically and $\mathcal H\to-\infty$ as $u\to-\infty$.

Let $N=\int_{\mathcal B\sqcup\mathcal L} W U^2=-M_\lambda$. The equation for $p$ and its Wronskian derivative give
$$
 p'(D)^2 D_\lambda=N-\int_c^D W p^2,\qquad
 p'(D)^2-M^2-(\lambda W(c)-\pi^2)=2\alpha\lambda\int_c^D Wp^2 .
$$
It follows that $p'(D)^2\mathcal H_u=M^2+\lambda W(c)-\pi^2+2\alpha\lambda N$. For the field $U$ use the longitudinal stress
$$
 \partial_v(U_v^2-U_\eta^2+\lambda W U^2)
         +\partial_\eta(2U_v U_\eta)=2\alpha\lambda W U^2 .
$$
On adding the cap and left integrals, the high cut terms cancel by matching, the first cut term on the left is absent, and the first cut term on the cap has outward sign minus. The side fluxes vanish and the base flux is just the integral in (2). This proves its identity and strict positivity by Cauchy uniqueness on the open base. In particular the sign does not rely on $M$ being positive or on $\lambda W(c)>\pi^2$.

No eigenmode in the window has zero first cut trace: its cap and closed left part would then be a tangent stationary point of a strictly positive form and vanish, so the full eigenmode would vanish on an open set. Thus every level there is simple. At an eigenvalue, after normalizing the first trace to one, the regular first radial mode on the left must have the Cauchy data of $p$, so is proportional to $J_\nu((\sqrt\lambda/\alpha)e^{\alpha v})$, and $D$ is one of its zeros. Conversely if that radial Bessel function vanishes at $D$, its Cauchy line there is exactly the one through $p$; on returning to $c$ it can be normalized by the nonzero value $p(c)=1$ and glued to the stationary field. Consequently the eigenvalue condition is precisely $\mathcal H(u)=\log(j_{\nu,j}^2/\nu^2)$ for some $j$. Strict monotonicity from $-\infty$ and the third-level bound establish the indexing in (2).

## 4. Angular sample and remaining comparison

With $P=(\partial_n U)^2 n_v$ on the base, Dirichlet differentiation of (1) gives
$$
                 M_s=-\int_{v=g(\eta)}g_s P\,d\ell .
$$
Indeed the cut and its trace constraint are fixed, the velocity is vertical $g_s$, and stationary differentiation leaves only the boundary term. The pieces touching the horizontal sides have tangential velocity there. Equivalently pull the cap back by stretching from $c$ to the graph; the stress integration by parts is allowed by the regularity just noted. Differentiating $p$ at fixed $\lambda,\alpha$ yields $p'(D)^2D_s=-M_s$. Thus
$$
      -\frac{\mathcal H_s}{\mathcal H_u}
        =-2\alpha\,\frac{\int g_s P\,d\ell}{\int P\,d\ell},\qquad
        g_s=\frac{\sin\theta}{\alpha(\cos\theta-s\sin\theta)} .                    \tag{3}
$$
By (2), (3) interpolates the angular derivatives of **all** the actual sampled log levels, below a common, verified cap window. Reflection permits the squared-slope convention at zero. It leaves the relative curvature of this pressure response versus the axial sample of the finite virtual-wall note to be determined. Neither (2) nor strict positivity of the denominator in (3) asserts that curvature or angular order of the ratios.
