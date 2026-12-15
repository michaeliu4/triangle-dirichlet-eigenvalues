# A uniform 2.85 tangent gap on the central logarithmic cap

Elementary proof. In the angular strip $0<y<1$ put
$$
 g(y)=-\alpha^{-1}\log(\cos\theta-s\sin\theta),\quad
 \theta=\alpha(y-\tfrac12),\quad c=-\alpha^{-1}\log(1+.63\alpha),\quad
 z=v-c,\quad 0\le\alpha\le.054,\quad |s|\le1.07 ,
$$
with the continuous convention at $\alpha=0$. For the cap $0<z<g(y)-c$ with left strip $z<0$, use the same Dirichlet/tangent space as the fixed-tip Dirichlet cap: Dirichlet sides and top, first normalized sine trace zero at $z=0$, closed modes only on the left with matching traces. Then for every nonzero tangent field
$$
 \boxed{\qquad
          \int|\nabla U|^2> 2.85\pi^2\int e^{2\alpha z}|U|^2 .
       \qquad}                                                                \tag{1}
$$
The same strict estimate holds on the cap alone for tangent fields nonzero there. The left closed modes have the stronger bound $4\pi^2$ by ordinary sine Poincaré. Thus in the energy variable $A=\lambda/[\pi^2(1+.63\alpha)^2]$, with $\lambda=\alpha^2\lambda_{\rm physical}$, a shifted tangent form at $A\le1.76$ retains at least $1-1.76/2.85$ of the unshifted Dirichlet energy.

## 1. Geometry and projection

By reflection take $s\ge0$. The graph is convex with $g(1/2)=0$, $g'(1/2)=s$, and $g'\le1.14$ since $g'=(s+\tan\theta)/(1-s\tan\theta)$ and $\tan(.027)<.028$. Also $g(y)\le\alpha^{-1}\log\sec(\alpha/2)\le.126\alpha$ for $0<y\le1/2$ while $-c\le.63-.19\alpha$ by the cubic logarithm bound. These follow as well by integrating $\tan t\le t/(1-t^2/2)$ and $(1+t)^{-1}\le1-t+t^2$. The cap length remains positive everywhere by $g\ge s(y-1/2)$ and $-c\ge .63-.63^2\alpha/2$. At $z=.63+\xi$ for $\xi>0$ the field is therefore supported in
$$
                   y\ge y_*(\xi)=\tfrac12+\xi/1.14.
$$
In fact the support ends before $\xi=.57$ since $g'<1.14$.

Extend by zero beyond the top. Put $\phi(y)=\sqrt2\sin\pi y$, $F(z)=\int U(z,y)\phi(y)\,dy$ and $\Lambda=2.85$. The trace condition gives $F(0)=0$.

## 2. Cost to the left of the midpoint cut

On $0<z<.63$ the shifted energy is bounded below by the scalar form
$$
                  \int |F'|^2-\pi^2(\Lambda e^{.108 z}-1)|F|^2 ,
$$
with a positive angular reserve on the higher modes since $\Lambda e^{.06804}<4$. A lower estimate is obtained by replacing the subtracted coefficient by $q^2$ on $[0,.315]$ and $k^2$ on $[.315,.63]$, with $q=4.39,\ k=4.502$. Indeed $e^{.03402}<1.035,\ e^{.06804}<1.071$.

The minimum of this new scalar form at fixed $F(.63)$ is
$$
           \left[d-\frac{d^2+k^2}{a+d}\right]|F(.63)|^2>-13|F(.63)|^2
             \quad\text{if }F(.63)\ne0 ,
 \qquad a=q\cot(.315q),\quad d=k\cot(.315k).
$$
For each interval use the elementary sine interpolation of the two endpoint data, minimizing since its length times frequency is below $\pi$. Eliminate the middle value by the positive pivot $a+d$. For arithmetic, $.834<a<.836,\ .692<d<.694$ by the alternating sine and cosine series through powers 11 and 12. Exponential estimates here and below follow from the series through degree six with geometric remainder and $3.14159<\pi<3.14160$. For zero right trace the scalar minimum is zero only for the zero field.

## 3. Positive cost on the shrinking support

At $z=.63+\xi$ set
$$
 D(\xi)=\left(\int_{y_*}^1\phi^2\right)^{-1},\qquad
 V(\xi)=\pi^2\left[\frac{4}{(1-2\xi/1.14)^2}
                         -\Lambda e^{.06804+.108\xi}\right] .
$$
The angular Dirichlet inequality on the remaining interval gives the positive shifted potential $V$. Cauchy applied to the mass and to the longitudinal derivative now bounds the shifted cost below by
$$
                \int_0^{.57} D(F'^2+VF^2)\,d\xi
$$
with $F$ evaluated at $.63+\xi$. Here $D(0)=2$ and $D'/D\ge4/1.14>3.5$: the tail divided by the density $\phi^2(y_*)$ decreases in $y_*$, by integrating the decreasing likelihood ratios $\phi^2(y_*+r)/\phi^2(y_*)$ for $r\ge0$ from log concavity of sine, with zero extension beyond one.

Complete the square with $L=6.6+12\xi$. The retained potential is
$$
                        V+L'+(D'/D)L-L^2>0 .
$$
Indeed $4/(1-2\xi/1.14)^2\ge4+14\xi+36\xi^2$ and $e^{.06804+.108\xi}<1.071+.13\xi$ (its derivative is below $.13$ throughout). With $\pi^2>9.86$ the resulting constant, linear and quadratic coefficients after substitution are all strictly positive. Integrating $D(F'+LF)^2$ by parts thus gives at least $13.2|F(.63)|^2$ for this side; there is no upper boundary term since the field vanishes before $\xi=.57$.

Adding the two sides gives a strict positive cost unless $F=0$ everywhere, in which case the lower-interval high reserve and upper-interval strict angular potential give strict positivity for any nonzero cap field as well. This proves (1).
