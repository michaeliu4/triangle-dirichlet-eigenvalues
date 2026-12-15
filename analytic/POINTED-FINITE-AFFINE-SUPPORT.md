# A finite pointed orientation by opposite-sector affine support

This is a **local angular sign on an explicit outer wedge**. It does not establish global injectivity. It uses the pole-free cap jet, the intrinsic first correction, the opposite-sector trial, and the first-angular Bessel comparison. The estimates in the PDE are by hand. A short rational scalar-arithmetic replay is provided for the Airy Taylor bounds. There is no numerical PDE solution, angular truncation, or interpolation of sampled triangles.

## 1. Statement and strategy

Use the pointed chart of the cap jet, with
$$
 .09\le\chi=m\alpha\le .10,\qquad
 0<\kappa=(2\pi^2m^2)^{-1/3}\le .02,\qquad
 \mu=1/m=\sqrt2\pi\kappa^{3/2},\qquad \sigma=1-\chi .
$$
Here $m$ is the log-strip wall slope, **not** either of the runs in the physical altitude normalization. Let $R_2=\lambda_2/\lambda_1,\ R_3=\lambda_3/\lambda_1$. Then
$$
 \partial_{\log\alpha}\log R_2>0,\qquad
 \det D_{\log\alpha,\log m}(\log R_2,\log R_3)<0 .                       \tag{1}
$$
As usual the other physical parameter is held fixed in each derivative.

In the notation $w=1+2\kappa Q$, $Z$ prescribed-trace admittance, $D=Z^2+Q,\ B=D-\chi wZ_Q$ and $F,H,G=H+\chi F$ from the cap jet, use the fixed affine support
$$
 \lambda=.38/\sigma,\qquad
 Y=3\sigma^{1/3}(F+\lambda H),\qquad S=Y+.36\kappa+10\kappa^2 .
$$
The letter $\lambda$ here denotes a support coefficient only. We will show the actual levels lie respectively in
$$
                [.32,.38],\quad [.67,.76],\quad [.95,1.08]            \tag{2}
$$
as measured in $Q$. On those three windows $G$ is strictly ordered **between** windows, and $S$ is larger on the middle window than on either outer one. This suffices: the three-row determinant with columns $1,G,S$ is negative by the chord test and has the sign of the determinant with columns $1,G,F$ since $1-\chi\lambda>0$. Apply the cap jet's exact sample formulas. This approach avoids differentiating the high seam correction in energy more than once.

## 2. A recentered scalar model

Recall the short-sector solution of the opposite-tip trial, in coordinates $s,\tau$, with $\beta=\arctan\mu-\alpha$, short tip $B_{\rm tip}$ and radial solution $R(s)$. Set
$$
 \begin{aligned}
 \ell&=\frac13+\frac1{4\pi^2},\qquad s_0=-\mu\ell,\qquad
 \delta=m\beta,\qquad
 \Lambda=\log\left(\frac{\beta}{\sin\beta}\frac{\sin\alpha}{\alpha}\right)+\beta s_0,\\
 w_*&=w e^{2\Lambda}=1+2\kappa q_*,\qquad
 a=R_s(s_0)/R(s_0),\qquad A=m\kappa a,\qquad
 \widehat Z=A+\kappa/2 .
 \end{aligned}
$$
The shift is the mean to leading order of the logarithmic seam location with weight $\phi_1^2$, not a fitted phase. The term $\kappa/2$ comes from the seam normal tilt. Use
$$
 T=m\partial_m|_{\alpha,w},\qquad L=\alpha\partial_\alpha|_{m,w}
        =\chi\partial_\chi|_{\kappa,Q},\qquad \partial_Q|_{\chi,\kappa}.
$$
All three will be denoted by $\partial$ when giving a common bound. The **transfer estimate** proved below is
$$
 |Z-\widehat Z|\le .00019,\qquad
 |\partial(Z-\widehat Z)|\le .00077                                      \tag{3}
$$
on the union of (2).

For computations, let $I,C=(1-I)/\kappa$ be the Nicholson integral and coefficient of the cap jet at log argument $\log w$ and order $\pi/\alpha$. Use $I_*,C_*$ at log argument $\log w_*$ and order $\pi/\beta$. Primes always differentiate the **log** argument. The rows for any admittance value are
$$
 M=TZ-Z/3,\qquad P=CD-\chi(1+2I')Z-2\chi^2\kappa I''+\chi LZ,\qquad
 F=M/B,\quad G=P/B.
$$
Use hats when substituting $\widehat Z$ everywhere. Set $P_*=A^2+q_*$ and
$J_*=(1+2I_*')A+C_*P_*/\delta-2\delta\kappa I_*''$. The model gives exactly
$$
 \begin{aligned}
 \widehat Z_Q&=-P_*/(\delta w),\qquad \widehat B=\widehat D+\chi P_*/\delta,\\
 \widehat M&=-\frac{J_*}{(1+\mu^2)\delta}
              -\frac{P_*}{\kappa\delta}T\Lambda-\kappa/2,\\
 L\widehat Z&=-\frac{\chi J_*}{\delta}-\frac{P_*}{\kappa\delta}L\Lambda .
 \end{aligned}                                                          \tag{4}
$$
Indeed, with $\nu=\pi/\beta$, $X=\nu\sqrt{w_*}$ and
$\rho=XJ_\nu'(X)/J_\nu(X)$, $A=\delta\kappa\rho$. Its differential is
$$
 dA=A\,d\log(m\kappa)+J_*\,d\log\beta-\frac{P_*}{2\delta\kappa}d\log w_* .
$$
This is the log-order Riccati identity of the compact cap note, with $X\partial_X=2\partial_{\log w_*}$ in the integral. Equivalently use the scalar stress of the cap jet on the decaying short channel. Now $T\log\beta=-1/((1+\mu^2)\delta)$ and $L\log\beta=-\chi/\delta$.

## 3. Scalar bounds and actual sample identification

The following rational scalar enclosures are detailed in §6. No assertion of monotonicity inside a sample window is used.
$$
 \begin{array}{c|ccc}
 Q&\widehat B&\widehat G&\widehat S\\ \hline
 [.32,.38]&(.635,.691)&(.153,.212)&(-1.35,-1.252)\\
 [.67,.76]&(.804,.896)&(.367,.460)&(-1.238,-1.20)\\
 [.95,.99]&(1.043,1.103)&(.545,.602)&(-1.35,-1.252)\\
 [.99,1.08]&(1.086,1.225)&(.563,.670)&(-1.35,-1.252)
 \end{array}                                                            \tag{5}
$$
Throughout, $|\widehat Z|<.527$, $|A|<.517$, $|a|<.4,\ |\partial a|<1.1$.
For the regular first mode on the long side write $Z_{\rm long}$ for its outward scaled derivative $m\kappa f_v(0)$ at unit trace. The cap jet implies the eigenvalue equation $Z_{\rm long}+Z=0$ away from cut poles. At the ends of the windows:
$$
 \begin{array}{c|cc}
 Q&\text{long comparison interval}&Z_{\rm long}+\widehat Z\\\hline
 .32&(1.47,1.60)&(.11,.25)\\ .38&(1.75,1.90)&(-.43,-.10)\\
 .67&(3.07,3.34)&(.12,.55)\\ .76&(3.48,3.79)&(-1.18,-.17)\\
 .95&(4.34,4.74)&(.19,1.70)\\ 1.08&(4.92,5.38)&(-3.36,-.34)
 \end{array}                                                            \tag{6}
$$
The comparison intervals include both the Liouville coordinate and its lower shifted Airy comparison. They lie successively before the first Airy zero, between the first and second, and between the second and third. Thus there are no cut poles within any of (2), and exactly one between successive windows by Sturm comparison (none before the first). On every pole-free interval the true left side is strictly decreasing: $Z_Q<0$ and the regular long derivative is decreasing by the scalar Wronskian. There are no levels at cut poles by the nonvanishing first trace of the cap jet, or at $Q\le0$. The signs in (6) survive (3), giving exactly the three levels claimed.

Finally, $|D-\widehat D|<.000201,\ |B-\widehat B|<.000282$. In the numerator of $Y/(3\sigma^{1/3})$, namely $(1-\chi\lambda)M+\lambda P$, the derivative errors are a convex combination of those for $T,L$. The $Z$ coefficient in absolute value is at most $.334$ and the $D$ coefficient at most $.423\cdot.721$ by the scalar bounds of §6. Consequently the numerator error is $<.000896$. With $|\widehat Y|<1.37$ and $B>.634$ we get
$$
                     |S-\widehat S|<.005,\qquad |G-\widehat G|<.001
$$
(the $P$ numerator error is below $.000230$). Thus the strict orderings in §1 follow, proving (1) once (3) and the scalar bounds are supplied.

## 4. Transfer of the projected sector slope

We give the bounds in detail because a value-only approximation without its differentiated error would not suffice. Write $v_0=\mu^2\le.000158,\ \mu<.01257,\ \kappa\mu<.000252$. Let $b=1-y,\ \phi=\phi_1=\sqrt2\sin(\pi y)$, $l=y-y^2/2-\ell$ and $e=s-s_0$ on the seam. Then
$\int l\phi^2=0,\ \|l\phi\|<.093,\ \|(l\phi)'\|<.61$ by integrating the polynomial moments; in the last bound use
$\|(l\phi)'\|^2=\pi^2\|l\phi\|^2+\int b^2\phi^2$.
In this section norms without a subscript are ordinary $L^2(0,1)$ norms.

Here is the geometry ledger, with pairs giving absolute bounds on a quantity and on its derivative by any of $T,L,\partial_Q$:
$$
 \begin{array}{c|cc}
 &\text{value}&\partial\\ \hline
 -s_y/(\mu b)-1&2v_0&6v_0\\
 e+\mu l&\mu^3&4\mu^3\\
 \tau_y-1-v_0(1-\chi/2)(1/3-b^2)&4v_0^2&16v_0^2\\
 \tau_y-1&v_0&2v_0\\
 \tau-y&.2v_0&.4v_0
 \end{array}                                                            \tag{7}
$$
For verification put $D_0=\cos\alpha-m\sin\alpha$, $d_0=(1-D_0)/\chi=\operatorname{sinc}\alpha+\chi v_0 (1-\cos\alpha)/\alpha^2$, and
$z_0=v_0 D_0\,\operatorname{sinc}^2(\alpha b/2)b^2/d_0^2$.
From the seam logarithm one has
$$
 -\frac{s_y}{\mu b}=\frac{D_0}{\delta d_0^2}\,
        \frac{\operatorname{sinc}(\alpha b)}{1+z_0},\qquad
 \tau_y=\frac{D_0}{\delta d_0}-
 v_0 b^2\frac{D_0}{\delta d_0}\frac{1+D_0}{2d_0^2}
              \frac{\operatorname{sinc}^2(\alpha b/2)}{1+z_0}.
$$
Use $|\partial\mu|\le\mu,\ |\partial\chi|\le\chi,\ |\partial\alpha|\le\alpha$. The sine series give $(.05,.11)v_0$ for $d_0-1$; the arctangent series give $(.334,.67)v_0$ for $\delta-\sigma$. Hence $D_0/\delta-1$ costs $(.38,.83)v_0$ and $z_0$ costs $(.92,1.94)v_0$. The coefficient of $v_0 b^2$ in the subtraction differs from $1-\chi/2$ by at most $(2,4)v_0$ from these products. Eliminate the constant using $\int \tau_y=1$, and integrate from the endpoint (the mean-zero primitive of $1/3-b^2$ has absolute value $<.129$). This proves (7); in the first two rows the removable endpoint and the identity $s(0)=0$ are understood. In particular $|e|,|\partial e|\le .36\mu$.

Normalize the short radial solution to $r=R(s)/R(s_0)$ for the remainder of the proof (and renormalize $c,d,f,h$ of the opposite-tip note by the same factor). At displacement $u$ its equation is
$r''=-K(u)r,\ K(u)=\pi^2(w_* e^{2\beta u}-1)$.
For $u=\theta e,\ 0\le\theta\le1$, one has
$$
 (|K|,|\partial K|)\le(.44,.41),\qquad
 (|K'|,|\partial K'|)\le(.24,.28).
$$
Indeed $|\partial w|\le .04$, $|\partial\beta|\le\mu$, and
$\left|\partial\log(\beta |B_{\rm tip}|)\right|\le .35 v_0$ by the sine formula of §2. Integrating the scalar equation twice with $|a|\le.4,\ |\partial a|\le1.1$ gives
$$
 (|r|,|\partial r|)\le(1.002,.007),\qquad
 (|r'|,|\partial r'|)\le(.403,1.105).
$$
In particular, at $u=e$,
$$
 \begin{split}
 r&=1+a e+E,\qquad (|E|,|\partial E|)\le(.03,.11)v_0,\\
 r'&=a-K(0)e+J,\qquad (|J|,|\partial J|)\le(.03,.15)v_0 .
 \end{split}                                                            \tag{8}
$$
For example use $E=-e^2\int_0^1(1-\theta)(Kr)(\theta e)d\theta$ and the same formula with $(Kr)'$ for $J$; these estimates include motion of $e$.

Write $p=\phi(y)\phi(\tau)$. The first projection satisfies
$c=\int p r$ and
$d=\int p\tau_y r'-\int s_y\phi(y)\phi'(\tau)r$.
The following bookkeeping makes the low trace cancellation explicit:
$$
 \begin{array}{c|cc}
 &\text{value}&\partial\\\hline
 c-1&v_0&2v_0\\
 a\int p r(\tau_y-1)&.022v_0&.12v_0\\
 \int p\tau_y(r'-ar)&.06v_0&.35v_0\\
 -\int s_y\phi\phi'(\tau)r-\mu c/2&.17v_0&.69v_0
 \end{array}                                                            \tag{9}
$$
Here are details to reproduce the bounds. The seam trace is $\phi-\mu a l\phi+E_f$, where
$$
 \|E_f\|\le v_0,\quad \|\partial E_f\|\le2v_0,\quad
 \|(E_f)_y\|\le8v_0,\quad \|(\partial E_f)_y\|\le18v_0.
$$
Use $E_f=(E+a(e+\mu l))\phi+r[\phi(\tau)-\phi]$. For example $\phi(\tau)-\phi$ costs $(.89,1.78)v_0$ in sup norm and its $y$ derivative costs $(7.3,14.6)v_0$ in sup norm using $|\phi'|\le4.45,\ |\phi''|<14$. Also $E_y=(r'-a)s_y$ costs $(.17,.55)v_0$ by (7),(8). This proves the first row using the zero mean of $l$. For the second row replace $r\phi(\tau)$ by $\phi$ in the leading integral, using $\int(1/3-b^2)\phi^2=1/(2\pi^2)$; the trace replacement costs $(.4\cdot.093\mu+v_0,\ 1.5\cdot.093\mu+2v_0)$ before multiplication by $\tau_y-1$. For the third row (7) and $\int l\phi^2=0$ give $(1.7,10)\mu^3$ for $\int p\tau_y e$; multiply by $-(K(0)+a^2)$ and add the $J-aE$ terms of (8). For the last row first use $\mu\int b\phi\phi'=\mu/2$. The cost of $r-1$ against this weight is at most $(.074,.355)v_0$ via $\|b\phi'\|<1.95$ and (8). Changing $b\phi'$ to $(-s_y/\mu)\phi'(\tau)$ costs at most $(6.8,25)\mu^3$ after multiplication by $\mu$ and $r$, using (7). Add the $c-1$ term. These estimates prove (9). Summation, followed by division by $c$, yields
$$
 \left|m\kappa\,d/c-\widehat Z\right|\le .27\kappa\mu,\qquad
 \left|\partial(m\kappa\,d/c-\widehat Z)\right|\le1.32\kappa\mu .      \tag{10}
$$

## 5. Transfer of all high terms including derivatives

To avoid confusion with the affine support $Y$, denote the high diagonal $Y_n=\pi\sqrt{n^2-w}$ of the opposite-sector note by $\mathcal Y$. Use its exact identity (1) with $z,z_-$, differences $\Delta_R,\Delta_L$ and squared dual residual $\mathfrak E$. As in that note the strip trial fields are **before** multiplication of the energy by $m\kappa$.

First we have the seam data bounds
$$
 \begin{array}{c|cc}
 \text{norm}&\text{datum}&\text{differentiated datum}\\\hline
 \|f\|_{\mathcal Y}&.16\mu&.50\mu\\
 \|h\|_{\mathcal Y^{-1}}&.78\mu&.84\mu\\
 \|z\|_{\mathcal Y},\ \|z_-\|_{\mathcal Y}&.47\mu&.68\mu
 \end{array}                                                            \tag{11}
$$
For $f$ apply the high projection to $-\mu a l\phi+E_f$ and use
$\|P_\perp U\|_{\mathcal Y}^2\le\|U\|\|U'\|$. For $h$, before projection subtract $a\phi+\mu b\phi'$ from
$\tau_y r'\phi(\tau)-s_y r\phi'(\tau)$.
The $L^2$ remainder and derivative are at most $(.065,.18)\mu$: the $r'-a$ term costs at most $(.043,.085)\mu$ via $\|e\phi\|\le .094\mu$ and (8); the term $a(\tau_y\phi(\tau)-\phi)$ costs $(.77,3.7)v_0$ by (7), and the remaining tilt difference costs $(.006,.025)\mu$ by $|r-1|\le.145\mu,\ |\partial r|\le .55\mu$ and (7). For the projected leading term $\|P_\perp b\phi'\|_{\mathcal Y^{-1}}<.74$: use its coefficient $4/3$ at $n=2$, its total squared norm $<3.54$ and $\mathcal Y_2>5.4,\ \mathcal Y_3>8.85$. This gives the middle row. The last row follows from $|\partial\log\mathcal Y_n|<.007$.

Here are bounds on the derivatives of the high forms; they are included to specify the role of the moving domain. Use the fixed straightened $t,\eta$ of the opposite-sector note. Write $J_{\rm met}$ for its coefficient $J$, $\Pi$ for its exponential weight, and $j(t)=\min(\mu t,1)$. The elementary expressions there give
$$
 |\partial J_{\rm met}|\le .3j,\qquad
 |\partial\Pi|\le3.5j,\qquad
 |\partial[\pi^2w(1-J_{\rm met}\Pi)]|\le5\pi^2\mu t .
$$
For instance $r_{\rm cut}=1-e^{-\mu t}$ and its derivatives are bounded by $j$. Differentiate $J_{\rm met}=(1+\tan(\alpha r_{\rm cut})/m)/(1-m\tan(\alpha r_{\rm cut}))$, or replace $m\tan(\alpha r_{\rm cut})$ by $\chi r_{\rm cut}\tan(\alpha r_{\rm cut})/(\alpha r_{\rm cut})$. This gives the first bound. Similarly
$|\partial(\alpha g(r_{\rm cut}))|\le .25j$, and the exponential decay $\Pi\le e^{-1.77\mu t}$ absorbs $\mu t$ on the tail.

In the homogeneous energy metric $A=A_R+A_L$,
$$
             |\partial A(u,u)|\le200 A(u,u).
$$
In detail normalize the latter energy to one. By (4) and the final norm comparison of the opposite-sector note, writing $u_R=p\phi+V$ with $V$ high, one has
$$
 \|(u_R)_t\|\le1.94,\quad \|V_\eta\|\le1.46,\quad \|V\|\le.233,\quad
 \int j|p|^2\le2.06,\quad \kappa\|p\|^2\le2.59 .
$$
For the last bounds retain the coefficients $.06\pi^2(1-e^{-1.77\mu L_{\rm met}})$ and $.04\kappa\pi^2 e^{-1.77\mu L_{\rm met}}$ in the coordinate $L_{\rm met}=\int_0^t J_{\rm met}$; $1-e^{-1.77x}\ge.829\min(x,1)$. In particular $\mu\|(u_R)_\eta\|\le.46$. The right kinetic derivative costs at most $.3(1.94+.46)^2+2(1.94+.46)\cdot.46<4$. Differentiating the $J_{\rm met}$ of the transverse part costs at most $.3(1.46^2+\pi^2\cdot2.06+\pi^2 w(2.06+.233^2))<14$. The remaining potential costs at most
$1.114\pi^2[2(2.59+.02\cdot.233^2)+3.5w(2.06+.233^2)]<145$.
The left derivative costs less than one by $\mathcal Y_2>5.4$ and the exponential bound. Polarization gives the operator estimate.

For clarity the following generous strip bounds give the rest of the derivative calculation:
$$
 \begin{split}
 |\partial(\Delta_R(Ez)+\Delta_L(Ez_-))|&\le10\mu^3,\\
 \|\partial\mathcal R\|_{A^{-1}}&\le20\mu^2,\qquad
 |\partial\mathfrak E|\le240\mu^4.
 \end{split}                                                            \tag{12}
$$
Each of $Ez,Ez_-$ and their derivatives is bounded in the unweighted and $t$-weighted norms of the opposite-sector table by **$\mu$ times** the corresponding table entry. This follows from (11): differentiating $e^{-t\mathcal Y}$ adds at most $(1+\sqrt3)\cdot.007$ times the unperturbed bound for a given datum, by integration of $t^{2k} e^{-2t\mathcal Y_n}$, $k=0,1$. In a paired difference, the five coefficients of $U_tV_t,U_\eta V_\eta,UV$, the two mixed terms together, and the shear square have respective absolute bounds, also covering their differentiated coefficients,
$$
 .3\mu t,\quad .3\mu t,\quad 5\pi^2\mu t,\quad
 1.3\mu,\quad 2.3\mu^2.
$$
Here the last two coefficients omit factors $1-\eta$ of magnitude at most one. On the left only a potential coefficient occurs, bounded by $5\pi^2\mu t$ as well. With two table-bounded fields the absolute right pairing costs less than $2\mu^3$ and left less than $.15\mu^3$, so the product rule gives the first bound of (12). For the dual pairing, use the unit-test norms above. The first three diagonal terms ignore the first test channel by orthogonality; in the mixed and square terms use $\|U\|\,\|V_\eta\|$ for the high test and
$2\pi\|tU\|\,\|p_t\|$ for its first channel, with $U$ the indicated differentiated field. The latter inequality is the one-dimensional Hardy bound $\|p/t\|\le2\|p_t\|$. Thus a right dual pairing costs less than $7\mu^2$: the coefficient is at most
$$
 .3(.097\cdot1.94+.117\cdot1.46)+5\pi^2\cdot.0186\cdot.233+
 1.3(.856\cdot1.94+.708\cdot1.46+2\pi\cdot.097\cdot1.94)
 +2.3\mu(.856\cdot1.46+2\pi\cdot.117\cdot1.94).
$$
A left dual pairing costs less than $.2\mu^2$. The two differentiated terms on each side prove the second bound. Finally $\|\mathcal R\|_{A^{-1}}\le\mu^2$ by the opposite-sector estimate (2) and (11); differentiate $\mathfrak E=\langle\mathcal R,A^{-1}\mathcal R\rangle$ to obtain the last bound.

In total, the correction in (1) of the opposite-sector note after subtracting $cd$ costs at most $.32\mu^2$ and its derivative at most $.92\mu^2$. Indeed the half-difference of squared norms costs $(.305,.75)\mu^2$ by (11), the two self terms cost at most $.305\mu^3$ in value, and $\mathfrak E\le\mu^4$; use (12) for the derivatives. Multiplying by $m\kappa/c^2$ costs at most $(.325,1.05)\kappa\mu$ for the resulting value and derivative. With (10) this proves (3).

## 6. Reproduction of the scalar inequalities

Here are details of the short arithmetic check in (5),(6). The companion Python file uses only rational outward-rounded intervals. Its 32 short interval operations groups (eight equal energy intervals for each row) enclose scalar remainders; they do not approximate the spectrum of any triangle. Each group covers the **whole** stated $\chi,\kappa$ rectangle.

Write $k=\kappa$ in this section. A triple $(u_0,u_1,u_2)$ encloses $u_0+ku_1+k^2u_2$ with the first two coefficients of the Taylor expansion and a remainder coefficient, not an asymptotic truncation. Products use
$(uv)_2=u_2v+u_0v_2+u_1(v_1+kv_2)$. The code denotes a triple by T and an ordinary interval by I. It rounds operations outward on a $10^{-32}$ scale, brackets cube roots by adjacent scaled integers, and uses $9.86960<\pi^2<9.86961$. Constants in the proof below can all be rounded as in the replay.

For the geometry, $\delta=\sigma-\mu^2 r$, $.333<r<.334$, and
$$
 -.191<\Lambda/\mu^2<-.188,\qquad
 .376<T\Lambda/\mu^2<.402,\qquad
 .001<L\Lambda/\mu^2<.004 .
$$
For example $\log(x/\sin x)=x^2/6+O(x^4)$ and
$1-x\cot x=x^2/3+O(x^4)$ with both error constants below $.05$ on this window by the sine and cosine series. The centers of the three expressions are respectively
$(1-2\chi)/6-\sigma\ell$,
$-\sigma/3+(1+\sigma)\ell$,
and $\chi(\ell-1/3)$, with errors below $.0003$. Thus $q_*=Q+k^2(2\pi^2)w[-.191,-.188][.9999,1]$. The simple triples for $1/\delta$, $(1+\mu^2)^{-1}$ and powers of $\delta$ follow by the mean value theorem.

For the short Liouville comparison let $u=2kq_*$ and
$$
 p^{-3}=\tfrac32\int_0^1\frac{\sqrt t}{1+ut}\,dt,\quad
 d=2k\delta^{2/3},\qquad \xi=q_*/(\delta^{2/3}p^2).
$$
The first-angular Bessel phase note §1 gives
$$
 A=\delta^{1/3}p\,[V-d\eta],\qquad
 V=\mathfrak B'(r)/\mathfrak B(r)
 \text{ for some }r\in[\xi-d^2/16,\xi],\quad
 \frac1{10p}\le\eta\le\frac1{10},
$$
with $\mathfrak B(x)=\operatorname{Ai}(-x)/\operatorname{Ai}(0)$; here $q_*>0$ and this entire interval is before the first zero. Use
$$
 p=1+.2u+[-.071,-.051]u^2,\qquad
 p^{-2}=1-.4u+[.230,.253]u^2 .
$$
These follow by writing $p^{-3}=1-.6u+u^2[3/7-u/3,3/7]$ and using the ordinary second-derivative remainder for its two powers, since $0\le u\le .044$. Thus $\eta=.1+k[-.021,0](2q_*)$. Expand $V$ at $x=Q/\sigma^{2/3}$ with $V'(x)=-x-V(x)^2$, $V''(r)/2=-1/2+V(r)(r+V(r)^2)$, using the hull of the argument intervals for the latter derivative. The ratio is decreasing on each interval used, so the endpoint values suffice. Evaluate $\mathfrak B,\mathfrak B'$ by the two residue-class series at degrees $3n,3n+1$ through $n=23$ with
$\mathfrak B(0)=1,\ .729007<\mathfrak B'(0)<.729012$ as in THIN-AIRY-LOG-CONE.md; on $0<x\le5.43$ the omitted tails are below $10^{-11}$ by the recurrence $a_n=-a_{n-3}/[n(n-1)]$.

For either integral row, write $b=\chi$ or $\delta$, $q=Q$ or $q_*$ respectively, $u=2kq$, $\nu^{-2}=2b^2k^3$. The limiting integral at the same log argument is $I_\infty=\arctan(\sqrt u)/\sqrt u$. Its difference from $I$ is between $0$ and $1/(12\nu^2)$ and each of the first two log derivatives differs absolutely by at most that same bound. Indeed put $t=v/(2\nu)$ in the integral, use
$0\le\log(\sinh t/t)\le t^2/6$ and integrate with $e^{-v}$. For the derivative estimates the needed bounds for $D=s\partial_s$ are $|DK_0(s)|\le1$, $|D^2K_0(s)|=s^2 K_0(s)\le4e^{-2}$ and $|D^3K_0(s)|\le8e^{-2}+27e^{-3}$ by the integral representation (log-argument derivatives bring factors $1/2$). The alternating series, with log derivative $(1+u)\partial_u$, now give the enclosures in function nh of the replay:
$$
 \begin{split}
 C&=\tfrac23 q-\tfrac45 kq^2+k^2\left[
     \tfrac87 q^3[.96,1]+[0,b^2/6]\right],\\
 I'&=-1/3+2kq/15+u^2[-.02858,-.027]+k^3[-b^2/6,b^2/6],\\
 I''&=1/15+u[-.04,.04].
 \end{split}
$$
In the last bound the finite-order error has been absorbed using $q>.31$.

These rules yield triples for (4), $\widehat B$, $\widehat P$ and the numerator $\widehat N=3\sigma^{1/3}[(1-\chi\lambda)\widehat M+\lambda\widehat P]$. To preserve the low-order cancellation compute
$$
 \widehat Y=V_0+kV_1+k^2V_2,\qquad
 V_2=\frac{\widehat N_2-V_0\widehat B_2-
             V_1(\widehat B_1+k\widehat B_2)}{\widehat B},
$$
using the exact first two coefficients
$$
 V_0=g(x)-1.24x,\qquad
 V_1=\sigma^{2/3}(f(x)+.76 h_{\chi/\sigma}(x))
$$
from the intrinsic correction note §2 (its $x$, not its shifted $X$). Indeed (10) and the high bound are $O(k^{5/2})$ with the needed derivatives so they change neither coefficient. Alternatively the scalar short-sector potential at $s_0$ has first correction $-\sigma^2\xi^2+2\sigma Q\xi$ in the coordinate $(s_0-s)/(m\kappa)$; integrating against the squared Airy decayer and adding $1/2$ gives exactly the $Z_1$ of that note by its moment identities. This use of the first two coefficients is not circular: the bounds on $A,a,\partial a$ in §§3–4 use the direct, uncombined scalar triples only. In particular the replay encloses $T a$ from $(\widehat M+\widehat Z/3-A/3+k/3)/(m k)$, and $La$ and $\partial_Q a$ from (4).

For additional audit the enclosures in successive rows of (5) are
$$
 \begin{array}{c|ccc}
 &V_0&V_1&V_2\\\hline
 1&(-1.276,-1.262)&(-.492,-.368)&(-14.6,-5.4)\\
 2&(-1.2333,-1.229)&(-.457,-.229)&(-15.4,-4.7)\\
 3&(-1.275,-1.2615)&(-.209,0)&(-15.5,-5.7)\\
 4&(-1.308,-1.2724)&(-.190,.245)&(-17.8,-4.4)
 \end{array}
$$
The $V_0$ bounds use concavity of $g$ in this range: use endpoints for the minimum, monotonicity by derivative at the nearer endpoint in the two outer windows, and the tangent at $.72$ for the middle upper bound. These bounds imply the last column of (5) on adding the common shifts. The $A$ and derivative bounds use $1/(m k)=\sqrt{2\pi^2 k}\le.629$, $|\widehat M+\widehat Z/3-A/3|<.95$, $|L\widehat Z|<.095$ and $|\widehat Z_Q|<1.225$.

Finally for (6) use the same Liouville formula as for $A$ with $\delta$ replaced by $\chi$, $q_*$ by $Q$, and the interval
$$
 [\,Q\chi^{-2/3}(1-.8kQ)-k^2\chi^{4/3}/4,\ Q\chi^{-2/3}\,]
$$
for its shifted and unshifted Airy comparisons. The values in (6) result by monotonicity of the logarithmic derivative between consecutive zeros. The estimates are all scalar and uniform down to zero scale; no conclusion on the missing part of the pointed contour follows merely from this wedge.
