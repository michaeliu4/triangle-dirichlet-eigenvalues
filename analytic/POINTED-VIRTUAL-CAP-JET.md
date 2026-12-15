# Pointed cap: a pole-free two-forcing test and a uniform limiting margin

In the pointed coordinates this gives (i) a finite energy window containing all three actual samples, (ii) an exact, virtual-zero-free curvature test on that window, and (iii) strict margins as the short physical run goes to infinity. The finite comparison in (ii) is a **sufficient condition**, not yet verified throughout the finite window. The margin in (iii) gives no effective cutoff. No eigenfunction derivatives in triangle shape are needed.

## 1. Retained form and a finite window

Use the conformal strip of the finite virtual-wall comparison, with acute aperture $\alpha>0$, slope $m\ge1$, and
$$
 0<\chi=\alpha m\le .1,\qquad
 \kappa=(2\pi^2m^2)^{-1/3}<.371,\qquad
 w=1+2\kappa Q,\quad z=\log w,\quad \nu=\pi/\alpha .
$$
Here $\lambda_{\rm strip}=\pi^2w$; a common shape-dependent factor between physical and strip eigenvalues cancels from the ratios. On $0<y<1,\ v<g(y)$ put
$$
 g(r)=-\alpha^{-1}\log(\cos\alpha r-m\sin\alpha r),
 \qquad
 \rho(r)=e^{2\alpha g(r)},\quad J(r)=g'(r)/m.
$$
The shifted physical form, multiplied by $m\kappa$, is
$m\kappa\int(|\nabla u|^2-\pi^2w e^{2\alpha v}|u|^2)$
with Dirichlet exterior. Remove only the first transverse sine channel on $v<0$. Retain the full cap and all other left channels with traces matched at $v=0$. Call the retained form $\mathcal A$, and let $h$ minimize it at first sine trace **one**, with $\phi_n=\sqrt2\sin n\pi y$ throughout. Set $Z=\mathcal A(h,h)$. This need not be positive. The constrained minimizer is nonsingular even at a zero of $Z$.

**Finite window.** On zero first trace $\mathcal A$ is positive coercive up to $Q=1.90$. The first three true levels have $0<Q_i<1.70$.

To prove the cap assertion write $\xi=v/(m\kappa)$, so $g(r)=m\kappa\xi$ and the section is $r<y<1$. The right form is
$$
 \int\big\{|u_\xi|^2+(\pi^{-2}|u_y|^2-w\rho |u|^2)/(2\kappa)\big\}\,d\xi\,dy.
$$
Here $1\le J\le1+.224r$ directly from
$J=(1+\tan(\alpha r)/m)/(1-m\tan(\alpha r))$ and
$\tan(\alpha r)\le1.004\,\alpha r$. Thus $r\le\kappa\xi\le r+.112r^2$, and
$\rho\le(1-.105r)^{-2}$. For $0\le Q\le1.90$, $w<2.41$ and the first transverse potential satisfies
$$
 V_1=\frac{(1-r)^{-2}-w\rho}{2\kappa}
 \ \ge\ -Q+(1-.105w)\xi+1.06\kappa\xi^2
 \ \ge\ -Q+.895\xi-.038\kappa .                                      \tag{1}
$$
Indeed the quadratic coefficient in the first inequality is available since
$[1.5(1-2.41\cdot .105^2)-.112]/(1.112)^2>1.06$ and higher coefficients of the lower power series in $r$ are positive. Complete the square using $.21Q\le .399$.

Write $u=p(\xi)\varphi_r+u^\perp$ in the moving first normalized sine on the section. Its derivative norm squared is $(\pi^2/3+1/4)(dr/d\xi)^2/(1-r)^2$. Projecting $u_\xi$ on this sine and using Young gives
$$
 \|u_\xi\|^2\ge .78|p'|^2-
  \frac{.78}{.22}(\pi^2/3+1/4)\frac{\kappa^2}{(1-r)^2}\|u^\perp\|^2 .
$$
The loss coefficient is $<1.74$, versus a high-channel reserve
$3/(2\kappa)-1.90-.038\kappa>2.12$ with the same weight. The first channel has $p(0)=0$ and extends by zero past the tip (the estimates follow first on a core and then by continuity; the weighted transverse integral forces the endpoint trace to vanish). Its kinetic plus linear potential bottom is
$2.338(.78\cdot .895^2)^{1/3}>1.99$ as a strict lower bound, by the half-line Airy Dirichlet ground. This proves strict positivity with an $L^2$ margin on the cap; ellipticity then gives coercivity for each fixed shape. On the left, $n^2-w e^{2\alpha v}\ge n^2-2.41$ for $n\ge2$.

For $Q=0$ even the unrestricted original form is positive on nonzero functions by the transverse inequality: $V_1>0$ in the cap and the left open channel potential is positive for $v<0$. A Dirichlet cut at $v=0$ gives upper bounds via the three left first-channel levels. To see the third is below $Q=1.70$, apply the Liouville comparison of FIRST-ANGULAR-BESSEL-PHASE.md §1 to the regular first Bessel solution up to $\sigma=2\kappa\cdot1.70$ (only its Liouville estimate is used; $1+\sigma<20/7$). Its Airy coordinate there is
$$
 x=\left[\frac{3\nu}{2}(\sqrt{\sigma}-\arctan\sqrt{\sigma})\right]^{2/3},
 \qquad d=(2/\nu)^{2/3}=2\chi^{2/3}\kappa.
$$
Since $\nu^{-2}=2\chi^2\kappa^3$ and
$(\sqrt\sigma-\arctan\sqrt\sigma)/\sigma^{3/2}=\int_0^1 t^2/(1+\sigma t^2)\,dt$,
$x$ is bounded below by its value at $\chi=.1,\kappa=.371$, which exceeds $5.56$ (use $\arctan u\le\pi/4+(u-1)/(1+u)$ at $u=\sqrt{1.2614}$). Now $d^2/16<.0016$ and $x-d^2/16>5.521$, past the third Airy Dirichlet zero. Decaying-line comparison therefore gives three zeros strictly before the cut. This proves the window. Each actual level in it has nonzero first trace: if it vanished, coercivity would kill all retained fields and then transmission would kill both initial data of the left first mode. The retained solution and the first-mode continuation are unique at unit trace, hence each level is simple.

## 2. Two exact direction rows

Define
$$
 \begin{split}
 D&=Z^2+Q,\qquad B=D-\chi w Z_Q,\qquad
 T=\chi\partial_\chi-\tfrac23\kappa\partial_\kappa+\tfrac23 Q\partial_Q,\qquad
 T_*=\kappa\partial_\kappa-Q\partial_Q,\\
 I(x)&=2\nu\int_0^\infty e^{-2\nu t}K_0(2\nu e^{x/2}\sinh t)\,dt,\qquad
 C=(1-I(z))/\kappa .
 \end{split}
$$
Primes on $I$ differentiate its **log** argument, and below $I,I',I''$ are taken at $z$. Put
$$
 \begin{split}
 M&=TZ-Z/3,\\
 N&=CD-\chi(2/3+2I')Z-2\chi^2\kappa I''+(2\chi/3)T_*Z,\\
 F&=M/B,\qquad H=N/B,\qquad G=H+\chi F .
 \end{split}                                                         \tag{2}
$$
Here $B>0$ since $Z_Q<0$. At each of the three actual levels
$$
 m\partial_m z_i=2\chi\kappa F(Q_i),\qquad
 \alpha\partial_\alpha z_i=2\kappa G(Q_i)                              \tag{3}
$$
holding the other physical shape parameter fixed.

Here is a derivation independent of any order differentiation of Bessel zeros. In $\xi=v/(m\kappa)\le0$ the first channel $f$ solves
$$
 f''+q f=0,\qquad q=(w e^{2\chi\kappa\xi}-1)/(2\kappa),
 \qquad f(0)=1,\quad f'(0)=-Z,
$$
and decays on the left. Write $E=f'^2+q f^2$. Since $E'=q'f^2$ and $E(0)=D$, one has
$D=\chi w\int_{-\infty}^0 e^{2\chi\kappa\xi}f^2$.
The stationary total form has $Q$ derivative $Z_Q-D/(\chi w)=-B/(\chi w)$. In the derivative with respect to $\log m$ at fixed $\alpha,w$, the left form in physical $v$ changes only by the factor $m\kappa$ with log derivative $1/3$, and its value is $-Z$. Thus the total derivative is $TZ-Z/3=M$. In $\log\alpha$ at fixed $m,w$ the derivative is
$\chi Z_\chi-\int_{-\infty}^0\xi E'=\chi Z_\chi+\int_{-\infty}^0 E$.
Since $dz/dQ=2\kappa/w$ at fixed shape, (3) reduces to evaluating this integral.

For $K=K_0(2\nu e^{x/2}\sinh t)$,
$K_{xx}=\nu^2 e^x\sinh^2 t\,K$ and $K_x=\frac12\tanh t\,K_t$. Hence
$$
 \nu^{-2} I'''+e^x I'+\tfrac12 e^x I
 =\nu e^x\int_0^\infty e^{-2\nu t}\partial_t(\sinh t\cosh t\,K)\,dt
 =\int_0^\infty e^{-2\nu t}\partial_t K_x\,dt=\tfrac12+I'.
$$
The middle equality uses $K_{xt}=2\nu^2e^x\sinh t\cosh t\,K$; the last uses $K_x(0+)=-1/2$. Exponential decay and the logarithmic singularity of $K_0$ justify the integrals. Set
$$
 a(\xi)=\big[1-I(z+2\chi\kappa\xi)\big]/\kappa,\qquad
 U=aE+(\chi-a')ff'+a''f^2/2
$$
with primes on $a$ denoting $\xi$ derivatives. The displayed ODE gives
$a'''/2+2qa'+q'a=2\chi q$, so $U'=\chi E$. At $-\infty$, $a$ grows at most linearly and its first two derivatives are bounded, by the same $K_0$ integral. Consequently
$$
 \chi\int_{-\infty}^0 E=U(0)=CD-\chi(1+2I')Z-2\chi^2\kappa I'' .
$$
Adding $\chi^2 Z_\chi$ gives exactly $N+\chi M$.

The same rows equal the virtual-zero rows **between** samples. Indeed continue the initial data to the first positive zero $\Phi$ of $f$ (it exists by Sturm comparison), set $A=f'(\Phi)^2$, $\mathcal H=z+2\chi\kappa\Phi$, $J_0=\partial_z\mathcal H$. Wronskians give
$$
 A\Phi_Q=-Z_Q-\int_0^\Phi e^{2\chi\kappa\xi}f^2,\qquad
 A-D=\chi w\int_0^\Phi e^{2\chi\kappa\xi}f^2,\qquad J_0=B/A.
$$
Under the flow of $T$, $q_t(\xi)=b^2q(b\xi)$ with $b=e^{t/3}$. Rescaling the initial slope to $-Z_t/b$ therefore gives $A(T\Phi+\Phi/3)=-M$. Also
$\chi^2 A\Phi_\chi=-\chi^2 Z_\chi-\chi\int_0^\Phi \xi E'$.
Integrating by parts and using $U(\Phi)=A(1-I(\mathcal H))/\kappa$ gives
$$
 F=-(T\Phi+\Phi/3)/J_0,\qquad
 G=\big[(1-I(\mathcal H))/\kappa-\chi(\Phi+\chi\Phi_\chi)\big]/J_0 .
$$
The first-trace normalization, not a first-force normalization, allows a zero of $Z$ throughout.

## 3. A tangent-plane test with two forced solves

For each $Q$ set
$$
 L_H=B N_Q-NB_Q,\qquad L_F=B M_Q-M B_Q .
$$
When $L_H>0$ take $a=L_F/L_H,\ b=(M-aN)/B$ at this $Q$ only. The sufficient inequalities are
$$
 L_H>0,\qquad 1+\chi a>0,\qquad M_{QQ}-aN_{QQ}-bB_{QQ}<0 .             \tag{4}
$$
Indeed $H_Q=L_H/B^2$, $G_Q=(1+\chi a)H_Q$ and
$$
 F_{QQ}G_Q-F_QG_{QQ}
 =F_{QQ}H_Q-F_QH_{QQ}
 =\frac{H_Q}{B}(M_{QQ}-aN_{QQ}-bB_{QQ}).
$$
The last expression tests the second derivative in $Q$ of the following single row with $a,b$ held **constant**:
$$
 \begin{split}
 M-aN-bB={}&\chi Z_\chi-\tfrac23\kappa(1+a\chi)Z_\kappa+
 [\tfrac23 Q(1+a\chi)+b\chi w]Z_Q\\
 &+[-1/3+a\chi(2/3+2I')]Z-(aC+b)D+2a\chi^2\kappa I'' .
 \end{split}                                                         \tag{5}
$$
This is the tangent of $F$ as a function of $H$, tested in homogeneous coordinates, so direct subtraction of nearly equal quotients is not required. Under (4) on the interval through the samples, (3) gives
$$
 \det D_{\log\alpha,\log m}\big(\log(\lambda_2/\lambda_1),
              \log(\lambda_3/\lambda_1)\big)
 =4\chi\kappa^2\det(1,G(Q_i),F(Q_i))_{i=1}^3<0 .
$$
In fact the middle test in (4) is needed for $G_Q>0$ but unnecessary for the determinant alone: subtract $\chi F$ from $G$. A signed determinant at the three samples alone suffices in place of all these checks.

Here are formulas requiring **no shape differentiation of the solutions**. Use $v=g(r)$ on the fixed cap $0<r<y<1$, physical $v$ for the closed left channels. The form $\mathcal A$ is affine in $Q$; its cap terms are $K+V$, where
$$
 K=\kappa J^{-1}|u_r|^2,\qquad
 V=\frac{J}{2\kappa^2}(\pi^{-2}|u_y|^2-\rho w |u|^2),\qquad
 U=\frac{J}{2\kappa^2}\rho w |u|^2.
$$
Set $A_0=\tan(\alpha r)/(m+\tan(\alpha r))$ and $B_0=m\tan(\alpha r)/(1-m\tan(\alpha r))$. Then $T\log J=B_0-A_0$, $T\log\rho=2B_0$. With all quadratic forms evaluated at $h$, stationarity gives the particularly simple formula
$$
 M=\int_{\rm cap}(1+B_0-A_0)(V-K)-2B_0 U .                            \tag{6}
$$
**All left terms cancel** because $T\log(m\kappa)=1/3$ at fixed $\alpha,w$. For the other shape row, write $L=T_*\log J,\ P=T_*\log\rho$ directly from §1, where $T_*\log m=-3/2$, $T_*\log\alpha=3/2$, $T_*w=0$. Then
$$
 \begin{split}
 T_* Z={}&\int_{\rm cap}(1-L)K+(L-2)V-P U\\
 &+m\kappa\sum_{n\ge2}\int_{-\infty}^0
 \left[-\tfrac12\big(|u_n'|^2+\pi^2(n^2-w e^{2\alpha v})|u_n|^2\big)
              -3\pi^2 w\alpha v e^{2\alpha v}|u_n|^2\right]\,dv .
 \end{split}                                                         \tag{7}
$$
Analyticity at positive parameters follows on this fixed domain by the coercivity in §1 and bounded analytic perturbations. In (6),(7) the integrals are of the whole indicated sums.

Use $\mathcal B=-\partial_Q\mathcal A$ as mass form. Put $h_0=h$ and solve twice, with zero first trace, for $j=1,2$:
$$
 \mathcal A(h_j,v)=\mathcal B(h_{j-1},v)
 \quad\text{for all zero-first-trace tests }v .
$$
Then $h_j=\partial_Q^j h/j!$ and
$$
 Z_Q=-\mathcal B(h_0,h_0),\quad
 Z_{QQ}=-2\mathcal B(h_0,h_1),\quad
 Z_{QQQ}=-6\mathcal B(h_1,h_1).
$$
For either affine coefficient form $\mathcal R$ in (6),(7), the $Q^2$ Taylor coefficient of its value is
$\mathcal R(h_1,h_1)+2\mathcal R(h_0,h_2)+2\mathcal R_Q(h_0,h_1)$.
This supplies every cap jet in (4). One obtains useful automatic constraints on errors: if $X=-Z_Q,\ Y=-Z_{QQ}/2,\ W=-Z_{QQQ}/6$ then
$Y^2\le XW$ and $0\le W\le Y/(1.90-Q)$ for $Q\le1.70$, by Cauchy and
$\mathcal A(h_1,h_1)=Y\ge(1.90-Q)\mathcal B(h_1,h_1)$.

## 4. Uniform large-run face and strict margins

Let $\kappa\to0$, uniformly for $0<\chi\le .1,\ 0\le Q\le1.70$. Write $\sigma=1-\chi$, $x=Q/\sigma^{2/3}$,
$\mathfrak B(x)=\operatorname{Ai}(-x)/\operatorname{Ai}(0)$ and
$$
 g_0(x)=-\frac{\mathfrak B(x)\mathfrak B'(x)}
                   {\mathfrak B'(x)^2+x\mathfrak B(x)^2}.
$$
In this limit
$$
 Z\longrightarrow \sigma^{1/3}\mathfrak B'(x)/\mathfrak B(x),\qquad
 F\longrightarrow\frac{g_0(x)-2x}{3\sigma^{1/3}},\qquad
 H\longrightarrow 2Q/3 .                                              \tag{8}
$$
The row limits include two $Q$ derivatives. In particular the limiting values satisfy
$$
 H_Q=2/3,\qquad G_Q\ge5/9,\qquad
 F_{QQ}G_Q-F_QG_{QQ}=\frac{2g_0''(x)}{9\sigma^{5/3}}\le-1/18 .         \tag{9}
$$

Here are details of the convergence and bounds.

* On the real cap, $r\le\kappa\xi\le r+.112r^2$, $J\to1$ on compact $\xi$ intervals, and $V_1\to (1-\chi)\xi-Q$ there with uniform errors. A compactly supported trial $p(\xi)\varphi_r$ with $p(0)=1$ and zero closed modes converges in energy to the half-line functional
  $\int_0^\infty(|p'|^2+((1-\chi)\xi-Q)|p|^2)\,d\xi$.
  This gives the upper bound, by approximating its minimizer. For the lower bound use arbitrary convergent sequences of $\chi,Q$ in the closed window. In the real fixed-cap coordinates $r,y$ let
  $$
  \|u\|_*^2=\kappa\int |u_r|^2+
      \kappa^{-2}\int(\pi^{-2}|u_y|^2-|u|^2)+
      \kappa^{-1}\int|u|^2+
      m\kappa\sum_{n\ge2}\int_{-\infty}^0(|u_n'|^2+n^2|u_n|^2).
  $$
  The section Poincaré inequality controls $\int r|u|^2$ by half the unscaled transverse difference. For zero first trace the norm is controlled uniformly by $\mathcal A$ on the window: (1) and the projection estimate give a uniform lower bound on $\kappa^{-1}\int |u|^2$ and the closed norm. In $K+V$ the additional negative transverse potential $\rho-1\le .25r$ is absorbed by a fixed fraction of the transverse difference, and the $w-1$ term is controlled by the mass. This proves the norm bound; the reverse form bound follows directly. Subtract the compact trial above, which is bounded in this norm, to obtain a bounded norm for the minimizing fields.
* After scaling to $\xi,y$ and zero extending the cap at its sloped Dirichlet boundary, bounded norms give local $H^1$ compactness and tightness by the $\xi$ moment. The high vertical part vanishes in $L^2$ by the transverse gap. Thus the limit is $p(\xi)\phi_1(y)$ with $p(0)=1$ by weak trace convergence. Longitudinal lower semicontinuity, convergence of $V_1$ on compact intervals, nonnegative high and closed energies, and (1) on the tail give the claimed half-line lower bound. The limiting minimizer is the decaying Airy solution normalized at zero; its negative derivative there gives the first expression in (8).
* The same bounds give convergence with all fixed $Q,\chi\partial_\chi,\kappa\partial_\kappa$ derivatives, the last operator annihilating the limit. For clarity, around any real base triple use common complex variables $(Q+\delta,\chi e^\theta,\kappa e^s)$ on a small fixed polydisk. Use the base norm above, the same fixed cap $r,y$, physical left channels, and analytic continuation of the coefficient forms. Variations of $J,\rho$ are $O((|\theta|+|s|)r)$ by their elementary expressions, uniformly; this is controlled in the transverse term by the section inequality. The variation of $e^{2\alpha v}$ on $v\le0$ is uniformly $O(|\theta|+|s|)$ by $\sup_{x\ge0}xe^{-x}<\infty$ on relative aperture disks. These and the prefactors give a uniformly small form perturbation. Invert on the homogeneous space with the bounded trace lift above. Thus the analytically continued stationary value is locally uniformly bounded, without a disk of absolute radius in $\chi$. Along any convergent base sequence as above the real compactness proof is unchanged for small real shifts (e.g. for $\chi<.101,\ Q<1.72$; the coercivity margins persist by the same estimates). Normal families and uniqueness on the real product identify the holomorphic limit as the corresponding Airy formula, independent of $s$, proving the asserted derivatives. At $Q=0$ one may allow small negative $Q$ in this convergence argument.
* Substituting $u=2\nu t$ into $I$ gives
  $$
   I(z)=\int_0^\infty\frac{dt}{1+e^{z/2}\cosh t}+O(\nu^{-2})
       =\frac{\arctan\sqrt{e^z-1}}{\sqrt{e^z-1}}+O(\nu^{-2}) .
  $$
  The error includes each fixed number of $z$ derivatives: replacing $\sinh(u/(2\nu))/(u/(2\nu))$ by $1$ in the $K_0$ argument has log error $O(u^2/\nu^2)$, integrated with $e^{-u}$. Positive-order log derivatives of $K_0$ are bounded on the positive axis by its integral representation (each term is bounded by a constant times the first log derivative at half argument in absolute value). The initial integral follows by that representation and the elementary $u$ integral, then the half-angle substitution. Thus $C\to 2Q/3$, $I'\to-1/3$, with the needed $Q$ derivatives since $\nu^{-2}=2\chi^2\kappa^3$.
* In the limiting Airy formula $Z_Q=-D/\sigma$, $Z_\chi=-(Z+2QD/\sigma)/(3\sigma)$, $B=D/\sigma$. This denominator stays strictly positive including $Q=0$. Substitution into (2) gives (8). Since $x<1.83$, use $g_0'\ge-1$ up to the first Airy zero and $-g_0''\ge .25$ through $1.8$ from THIN-AIRY-LOG-CONE.md. For $1.8\le x\le1.83$, put $p=-\mathfrak B'/\mathfrak B,\ S=x+p^2$. Then $p'=S$ and $1.4<p<1.8$ by the endpoint series there ($.729007<\mathfrak B'(0)<.729012$ and the two series through index eight suffice). Thus
  $$
   -g_0''=\frac{1+4xp}{S}-\frac{6p^2}{S^2}-\frac{2p}{S^3}
    \ge\frac{11.08}{5.07}-\frac{6\cdot3.24}{3.76^2}-\frac{3.6}{3.76^3}>.74 .
  $$
  This proves (9).

Consequently the finite curvature test holds for all sufficiently small $\kappa$ **uniformly** in the indicated $\chi$ and $Q$. The unquantified cutoff is not a bridge to a prescribed ratio. What remains for this route at useful finite scale is (4), or the signed three-sample determinant, not the virtual-zero location or the opening of a spectral gap.
