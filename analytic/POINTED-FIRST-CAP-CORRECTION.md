# The first cap correction reinforces intrinsic curvature

This refines the pole-free two-forcing cap test, not the verified finite triangle coverage. All variables $F,H,G,B,Z,\xi,\chi,\kappa,Q$ refer to that test. In the same uniform window $0<\chi\le .1,\ 0\le Q\le1.70$, put
$$
 \sigma=1-\chi,\quad \theta=\chi/\sigma,\quad
 x=Q/\sigma^{2/3},\quad \epsilon=\kappa\sigma^{2/3},
 \qquad X=\frac{3H}{2\sigma^{2/3}},\qquad
 Y=3\sigma^{1/3}F+2X .
$$
The shear by $2X$ and positive scalings preserve the desired orientation. For sufficiently small $\kappa$ the coordinate $X$ increases with $Q$. Uniformly to **second derivative in $X$**, we have
$$
                Y=g(X)+\epsilon j_\theta(X)+O(\epsilon^2),\qquad
                j_\theta''(X)<-.10                                   \tag{1}
$$
where $g$ is the ground Airy quotient in the cap test and the strict subleading bound holds for $0\le X\le1.83$. The leading curvature is already negative. In particular for all sufficiently small $\kappa$ the curvature is more negative than $g''(X)-.05\epsilon$, evaluated at the **same intrinsic radial coordinate**. This is not a statement about the unnormalized determinant differentiated in $Q$. Neither the sign of the higher-order terms nor a useful finite cutoff is asserted.

## 1. The first correction to the cap admittance

Write $u(\xi)$ for the decaying solution of
$-u''+(\sigma\xi-Q)u=0,\ u(0)=1$ and $Z_0=-u'(0),\ D_0=Q+Z_0^2$.
Then
$$
 Z=Z_0+\kappa Z_1+O(\kappa^2),\qquad
 Z_1=\frac{3+2\chi}{10}+\frac{2Q}{5}\left(Z_0+\frac{2QD_0}{\sigma}\right).       \tag{2}
$$
The error includes all fixed numbers of $Q,\chi\partial_\chi,\kappa\partial_\kappa$ derivatives.

To prove this, trial the moving first transverse sine $\varphi_r$ of the cap note times $u(\xi)$ and a fixed smooth cutoff $\psi(r)$ equal to one on $r\le1/2$ and zero on $r\ge3/4$. Take all closed left fields zero. Call this unit-trace trial $v_0$. As $g_{\rm wall}(r)/m=\kappa\xi$, the exact $J$ and $m^{-2}=2\pi^2\kappa^3$ give
$$
 r=\kappa\xi-\tfrac{\chi}{2}(\kappa\xi)^2+
       O((\kappa\xi)^3+\kappa^3(\kappa\xi)^2),
 \qquad
 V_1=\sigma\xi-Q+\kappa V_{11}+O(\kappa^2(1+\xi)^3),
$$
$$
 V_{11}=\sigma(3/2+\chi)\xi^2-2\chi Q\xi .
$$
These are uniform on the support: expand $J=1+\chi(1+m^{-2})r+O(r^2)$ and $V_1=((1-r)^{-2}-(1+2\kappa Q)e^{2\chi\kappa\xi})/(2\kappa)$. All expansions are differentiated at fixed $\xi$ as needed, since they come from Taylor expansions of smooth functions of $\kappa\xi,\chi,m^{-2},\kappa,Q$ before division by $\kappa$. Uniformity at $\chi=0$ follows from the removable expressions using $\tan(\alpha r)/(\alpha r)$. At fixed $r$ the relative derivatives of $\xi$ are $O(\xi)$, so the same polynomial error bounds hold there by chain rule.

For details on the error from the variational reduction, use the base norm $\|\cdot\|_*$ of the cap note on the fixed $(r,y)$ triangle and physical left channels. This norm controls $\|v\|_{L^2(d\xi\,dy)}$, $\|v_\xi\|_{L^2(d\xi\,dy)}$ and the $L^2$ seam trace by zero extension and the one-dimensional trace bound. On zero first trace the form and inverse are uniformly bounded relative to this norm and its dual, including each fixed number of relative derivatives, by the form estimates and relative disks of the cap note. Integration by parts against a homogeneous test gives the interior residual on the support where $\psi=1$:
$$
 (V_1-\sigma\xi+Q)u\varphi_r-2u'\partial_\xi\varphi_r-u\partial_\xi^2\varphi_r .
$$
Here the derivatives are at fixed $y$ inside the open section. They cost $O(\kappa)$ and $O(\kappa^2)$ respectively in section norm there; the moving Dirichlet edges have zero test value. The seam contributes only the order-$\kappa$ derivative of the moving sine, since the first trace of the test vanishes. The cutoff region is exponentially small. Indeed $u=\operatorname{Ai}(\sigma^{1/3}\xi-x)/\operatorname{Ai}(-x)$, where the denominator stays away from zero. Its fixed derivatives are exponentially decreasing at positive infinity by scalar comparison on the decaying line and the differential equation. Thus the residual costs $O(\kappa)$ in the dual norm. This remains so for derivatives on the fixed triangle: differentiate the integrated residual with volume weight $J/\kappa$ and $r$ held fixed; relative derivatives of this weight are bounded by a constant times the weight, and derivatives of the decaying factors lose at most polynomial factors in $\xi$. The transverse derivatives use $dr/d\xi=\kappa/J$ and the explicit sine on $r\le3/4$. The seam first-trace cancellation survives these derivatives.

Consequently the homogeneous correction $h-v_0$ has norm $O(\kappa)$ with the stated derivatives, by the bounded inverse. Stationarity gives $Z=\mathcal A(v_0,v_0)-\mathcal A(h-v_0,h-v_0)$. In the trial energy the mixed kinetic term vanishes by transverse normalization and the derivative square costs $O(\kappa^2)$. Therefore $Z_1=\int_0^\infty V_{11}u^2$. With $M_j=\int_0^\infty\xi^j u^2$,
$$
 M_0=D_0/\sigma,\qquad M_1=(2QM_0+Z_0)/(3\sigma),\qquad
 M_2=(4QM_1+1)/(5\sigma).
$$
These follow by integrating $(u'^2+(Q-\sigma\xi)u^2)'=-\sigma u^2$ against $1,\xi,\xi^2$ and using $(uu')'$ to eliminate derivative squares. Substitution proves (2).

## 2. The intrinsic graph

Set
$$
 p(x)=\operatorname{Ai}'(-x)/\operatorname{Ai}(-x),\quad
 S=x+p^2,\qquad g=p/S.
$$
In particular $p'=S,\ Z_0=-\sigma^{1/3}p,\ D_0=\sigma^{2/3}S$.
Define
$$
 f(x)=\frac{16x^2(x+2p^2)S-8xp(x+2p^2)-9x-3p^2}{10S^2},
 \quad h_\theta(x)=-\frac65 x^2+\frac{3\theta}{10S}.
$$
Then
$$
 3\sigma^{1/3}F=g(x)-2x+\epsilon f(x)+O(\epsilon^2),\qquad
 X=x+\epsilon h_\theta(x)+O(\epsilon^2).                               \tag{3}
$$
Here is an algebraic check. In (2) of the cap note use
$C=2Q/3-4\kappa Q^2/5+O(\kappa^2)$,
$I'=-1/3+2\kappa Q/15+O(\kappa^2)$ and $I''=1/15+O(\kappa)$ from its integral comparison (primes are log derivatives). For the order-$\kappa$ coefficients write
$$
 \begin{split}
 D_1&=2Z_0 Z_1,\qquad B_1=D_1-\chi((Z_1)_Q+2Q(Z_0)_Q),\\
 M_1^*&=\chi(Z_1)_\chi+\tfrac23 Q(Z_1)_Q-Z_1,\\
 N_1^*&=\tfrac23 Q D_1-\tfrac45 Q^2D_0-\tfrac4{15}\chi QZ_0
         -\tfrac2{15}\chi^2+\tfrac23\chi(Z_1-Q(Z_1)_Q).
 \end{split}
$$
Use $B_0=D_0/\sigma$ and $(Z_0)_Q=-D_0/\sigma$, $(Z_0)_\chi=-(Z_0+2QD_0/\sigma)/(3\sigma)$. The corrections to $F,H$ respectively are
$(M_1^*-B_1F_0)/B_0=\sigma^{1/3}f/3$ and
$(N_1^*-B_1H_0)/B_0=-4Q^2/5+\chi\sigma/(5D_0)$, proving (3).
Inversion at fixed shape gives (1) with
$$
                   j_\theta=f-(g'-2)h_\theta .                         \tag{4}
$$
The inverse and differentiations are uniform since $X_x\to1$ and (2) holds with differentiated error. The sign bound below extends to a neighborhood of $[0,1.83]$ by compactness, covering also a possible order-$\epsilon^2$ endpoint drift.

## 3. Scalar sign without an energy grid

Here is one rational certificate of $j_\theta''<-.10$ on the entire interval. It uses two Riccati barriers and one polynomial positivity, not signs sampled at individual energies. All decimals are rational.

For $0\le x\le L=1.83$, set
$$
 D=1-.43x,\qquad U=-.729+.86x-.136x^2,\qquad A=(-.73+x/2)D .
$$
Then $A/D<p<U/D$. Indeed $-.730<p(0)<-.729$ by the initial-slope bounds of THIN-AIRY-LOG-CONE.md. The lower barrier has derivative $1/2<x+(-.73+x/2)^2$. For the upper one, $E=U'D-UD'-xD^2-U^2$ is positive: the Bernstein coefficients of degree ten on $[0,L]$ are all $>.0021$. Riccati comparison proves the claim.

To verify the remaining single sign, treat $p$ as an indeterminate, set $\mathscr D=\partial_x+S\partial_p$, and form
$$
 P(x,p)=-10S^5\mathscr D^2 j_\theta-S^5 .
$$
It is polynomial of degree ten in $p$. For both $\theta=0,1/9$, the coefficients in the tensor Bernstein basis of degrees $(23,10)$ on $[0,L]\times[0,1]$ of
$$
                   D^{10} P\!\left(x,\frac{(1-v)A+vU}{D}\right)
$$
are all $>.00029$. Linearity in $\theta$ then gives the sign. Equivalently substitute $x=Lt/(1+t),\ v=s/(1+s)$ and multiply by $(1+t)^{23}(1+s)^{10}$ to obtain a polynomial with positive coefficients. For reproducibility, these are the floors of $10^6$ times the smallest Bernstein coefficient in each successive $v$ degree:
$$
\begin{array}{c|rrrrrrrrrrr}
 0&297&297&345&442&615&912&1421&2288&3667&5361&2555\\
 1/9&297&299&349&449&627&933&1457&2351&3772&5528&2708
\end{array}
$$
A short exact-arithmetic recipe is as follows. Start with $P_0=10S^3 j_\theta$ using (4), form
$P_{i+1}=S\mathscr D P_i-(3+i)(1+2pS)P_i$ twice, then $P=-P_2-S^5$. If $P=\sum c_n(x)p^n$, in column $b=0,\ldots,10$ take
$$
 T_b=\sum_n c_n D^{10-n}
 \sum_{k=0}^n\frac{\binom b k\binom{10-b}{n-k}}{\binom{10}n}
             A^{n-k}U^k .
$$
Row $a$ in that column is $\sum_{i=0}^a [x^i]T_b\,L^i\binom a i/\binom{23}i$; use the same rule at degree ten for $E$. This proves (1) with just elementary scalar polynomial arithmetic. The remaining obstruction to a finite bridge is control of the **higher** corrections in the graph norm.
