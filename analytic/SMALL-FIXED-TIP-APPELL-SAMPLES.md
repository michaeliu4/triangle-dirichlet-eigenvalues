# An Appell current and the projective pressure curve for an actual triangle

This is an exact two-derivative reduction on the parameter window of **Finite fixed-tip cap: a pole-free Dirichlet chart and exact monotonicity of the virtual phase**. It bypasses the implicit Bessel zero derivative completely. It supplies both log-slope rows, not a proof of the final curvature sign.

## 1. The spectral arc

Use the physical wedge $|x|<ky,\ y<1+sx$, $0<k\le.037,\ |s|\le1.10$, with $\alpha=2\arctan k$. Put
$$
 v=\alpha^{-1}\log\sqrt{x^2+y^2},\qquad
 \theta=\alpha(\eta-1/2),\qquad
 g=-\alpha^{-1}\log(\cos\theta-s\sin\theta).
$$
As in the cap note, $0<\eta<1,\ v<g(\eta)<.573$ and
$$
 -\Delta U=\lambda WU,\qquad \lambda=\alpha^2\lambda_{\rm phys},\qquad
 W=e^{2\alpha v},\qquad q(v)=\lambda W-\pi^2.
$$
The first three levels are simple and lie in
$$
                         \pi^2<\lambda<21.1.                                   \tag{1}
$$
Only the lower bound is new. Extend any field by zero up to $v=.573$. At each $v$ the angular energy dominates $\pi^2$ times mass. The negative part of $\pi^2(1-W)$ is supported on $0<v<.573$ and has magnitude below $.88$ there. On this subinterval the mass is at most $.573^2/2$ times the longitudinal energy by integration from the right endpoint. This proves strict positivity of the shifted form.

Take $c=-.56$. Write $M=M(c,\alpha,s,\lambda)$ for the cap energy with first sine trace one at $c$ and only closed channels on $v<c$, as in (1) of the cap note. Derivatives of $M$ in a parameter hold **all** other variables, including $c$, fixed. Write $p''+qp=0,\ p(c)=1,\ p'(c)=-M$. At each true level $p$ is the regular first channel on the left. For all energies in (1),
$$
 P=M^2+q(c)-2\alpha\lambda M_\lambda
   =\int_{v=g}(\partial_n U)^2 n_v\,d\ell>0
$$
by the translation stress identity.

## 2. A nonoscillatory affine Appell equation

Put $\nu=\pi/\alpha,\ x=\sqrt\lambda\,e^{\alpha v}/\alpha$, and
$$
 K(z)=\int_0^\infty e^{-z\cosh r}\,dr,\qquad
 \beta(v)=2-4\nu\int_0^\infty e^{-2\nu t} K(2x\sinh t)\,dt.
$$
We claim
$$
                 \beta_{vvv}+4q\beta_v+2q'\beta=8\alpha q .                    \tag{2}
$$
Indeed $D=x\partial_x$ gives $D^2K=(2x\sinh t)^2 K$ on this integrand, by integrating $\partial_r(\sinh r\,e^{-z\cosh r})$. Then $\partial_t DK=4x^2\sinh t\cosh t\,K$ and
$$
             (D^3+4x^2D+4x^2)K=\partial_t^2 DK .
$$
For $t\downarrow0$, $K=O(1+|\log(2x\sinh t)|)$ and $DK\to-1$, since
$-zK'(z)=\int_0^\infty e^{-\sqrt{z^2+y^2}}dy$ via $y=z\sinh r$. Thus $\partial_t DK\to0$ there. Integrating by parts twice,
$$
 (D^3+4(x^2-\nu^2)D+4x^2)
           \left[4\int_0^\infty e^{-2\nu t} K(2x\sinh t)\,dt\right]=8\nu.
$$
Large arguments and all finite logarithmic derivatives except the zeroth at zero are harmless by exponential decay or the differential equation. Applying the same operator to $\beta$ gives $8(x^2-\nu^2)$; use $\partial_v=\alpha D$ to obtain (2). Also $\beta=O(1+|v|)$ and $\beta_v,\beta_{vv}$ are bounded towards the left end.

For any scalar solution $p$, define
$$
 A=p'^2+qp^2,\qquad
 Q=\beta A+(2\alpha-\beta_v)pp'+\tfrac12\beta_{vv}p^2.
$$
Direct differentiation and (2) give the pair of currents
$$
                     A'=2\alpha\lambda W p^2,\qquad Q'=2\alpha A .              \tag{3}
$$

## 3. Two exact measured slopes on one pressure curve

Set
$$
 \begin{aligned}
 N&=(\beta(c)-2\alpha c)(M^2+q(c))
           +(\beta_v(c)-2\alpha) M+\tfrac12\beta_{vv}(c)+2\alpha^2 M_\alpha,\\
 L&=-M_s/s,\qquad G=N/P,\qquad \Phi=L/P.
 \end{aligned}                                                               \tag{4}
$$
Use the even extension $L=-M_{ss}$ at zero. For **each** of the true levels in (1),
$$
 \boxed{\qquad
   \partial_{\log\alpha}\log\lambda_i=G(\lambda_i),\qquad
   \partial_{s^2}\log\lambda_i=-\alpha\Phi(\lambda_i).
       \qquad}                                                               \tag{5}
$$
Indeed, differentiating the regular solution along a true level with respect to $\alpha$, the Wronskian $p\dot p'-p'\dot p$ vanishes at the left end, has boundary value $-M_\alpha-M_\lambda\dot\lambda$, and has derivative $-(2\lambda v+\dot\lambda)Wp^2$. The left boundary assertion follows for instance from the regular Bessel series, whose leading exponential is $e^{\pi v}$ with smooth coefficient at each positive $\alpha,\lambda$. Hence
$$
 \dot\lambda\left(\int_{-\infty}^c Wp^2-M_\lambda\right)
      =M_\alpha-2\lambda\int_{-\infty}^c vWp^2.
$$
By (3) the coefficient of $\dot\lambda$ is $P/(2\alpha\lambda)$. Multiplying the right side by $2\alpha^2$ and integrating twice by (3) gives
$2\alpha^2M_\alpha-2\alpha c A(c)+Q(c)=N$; all boundary terms at $-\infty$ vanish. The same Wronskian in $s$ gives $\lambda_s P/(2\alpha\lambda)=M_s$ and proves (5).

There is an exact **common gauge**. If the cut moves to the right, still below $\min g$, its zero-trace tangent fields embed into the original tangent space by taking the first mode identically zero between the cuts. Thus coercivity persists. Continue the stationary solution across the intermediate full strip. The first coefficient cannot vanish at the new cut: if it did, the remaining cap and closed channels would be stationary on the positive tangent space and so vanish, contradicting Cauchy uniqueness. Normalizing by that coefficient at the new cut gives the new solution by stationarity. Thus
$$
                M_c=M^2+q(c),\qquad (P,N,L)_c=2M(P,N,L).                        \tag{6}
$$
The first identity is Riccati. For the second, differentiated Riccati gives
$(\partial_c-2M)P=q'-2\alpha\lambda q_\lambda=0$ and the same vanishing for $L$. For $N$, (3) applied to $Q/p^2$ gives
$(\partial_c-2M)N=-2\alpha c q'+2\alpha^2 q_\alpha=0$.
Consequently the entire **projective** vector $[P:N:L]$ is cut-independent at all energies, not only at the samples. If using an adaptive cut, subtract $c_\alpha(M^2+q)$ and $c_s(M^2+q)$ from total cap derivatives before (4).

## 4. The remaining sign, in homogeneous coordinates

For $R=\lambda_2/\lambda_1,\ S=\lambda_3/\lambda_1$,
$$
 \det D_{\log\alpha,s^2}(\log R,\log S)
     =-\frac{\alpha}{P_1P_2P_3}
               \det\begin{pmatrix}P_1&N_1&L_1\\P_2&N_2&L_2\\P_3&N_3&L_3\end{pmatrix}.
$$
Positive sample determinant is thus exactly the target sign in the fixed-tip chart. A stronger, sufficient pair of inequalities, primes now in $\lambda$, is
$$
             P N'-P'N>0,\qquad
             \det\begin{pmatrix} P& N& L\\ P'&N'&L'\\P''&N''&L''\end{pmatrix}>0 . \tag{7}
$$
Indeed these are $P^2G'>0$ and $P^3(G'\Phi''-\Phi'G'')>0$, so $\Phi$ against $G$ is strictly convex and the divided determinant has the right sign. Both signs are unchanged by any smooth positive common multiplier by triangular row operations.

Only elementary positive integrals enter the free radial factor. With $y=2\nu t,\ B_\alpha(y)=2\nu\sinh(y/(2\nu)),\ \sigma=\sqrt\lambda e^{\alpha c}/\pi$,
$$
 \beta(c)=2-2\int_0^\infty\int_0^\infty e^{-y-\sigma B_\alpha(y)\cosh r}\,dr\,dy,
 \quad \beta_v=2\alpha\lambda\beta_\lambda,\quad
 \beta_{vv}=4\alpha^2(\lambda\partial_\lambda)^2\beta.
$$
The positive-order $\lambda$ derivatives alternate starting with positive by
$K(z)=\tfrac12\int_0^\infty t^{-1}e^{-t-z^2/(4t)}dt$, obtained by $t=(z/2)e^r$ in the even integral over the line. At $\alpha\downarrow0$ this factor and its energy jets have limit
$$
     \beta(c)\longrightarrow 2\left(1-\int_0^\infty
                 \frac{dr}{1+\sqrt x\cosh r}\right)
         =2\left(1-\frac{\arctan\sqrt{x-1}}{\sqrt{x-1}}\right),
       \qquad x=\lambda/\pi^2\ge1
$$
by domination using $B_\alpha(y)\ge y$, then the substitution $\tanh(r/2)$. In particular the limiting free function has $-\beta_{xx}(1)/\beta_x(1)=6/5$. No sign of (7) or of the actual sample determinant is inferred from this radial limit alone.
