# A standalone fourth-tone comparison

All finite decimals below are rational numbers. The small companion
`../scalar/largeropening-self-contained-check.py` checks every rounded constant using
exact rational arithmetic. It uses only the Python standard library. The
analytic proof is supplied below rather than inferred from that check.
The rational bounds `3.14159<pi<3.14160` are checked using Machin's identity
and alternating arctangent series.

## 1. Standalone statement

Let a triangle have vertices `(0,0),(1,0),(a,h)`, where
`a+b=1`, `0<b<=1/2`, and `0<h<=.165`. No longest-side assumption is needed.
Let its Dirichlet eigenvalues be ordered with multiplicity and put

\[
 \tau=(2h/\pi)^{2/3},\qquad T=(4h^2)^{1/3},\qquad
 E_b=\begin{cases}15^{2/3},&b<.099,\\15.12^{2/3},&b\ge.099.\end{cases}
\]

Then

\[
 h^2\lambda_4>\pi^2(1+E_b\tau/3)^3
   >9.86(1+.945T)^3.                                      \tag{1}
\]

For `b>=.099`, the final coefficient can be increased to `.95`.
Thus the `.95` bound applies on the whole welded rectangle
`T in [.28,.45]`, `t=(a-b)/sqrt(ab) in [1.15,2.67]`.

The only general tools used are one-dimensional ODE uniqueness, the
Dirichlet Poincare inequality on an interval, elementary Hilbert-space
projection, and the variational principle with multiplicities.

## 2. The single Airy phase fact actually needed

Let `U` be the positive decaying solution of `U''(x)=xU(x)` on `x>=0`,
normalized by `U(0)=1`, and continue it by the ODE to the real line.
It can be constructed as the unique minimizer of
`integral_0^infinity (|u'|^2+x|u|^2)` with trace `u(0)=1`.
Replacing a minimizer by its absolute value and using ODE uniqueness shows
that `U>0`; convexity and decay imply `U'<0` on the positive half-line.
Write `A=-U'(0)>0` and `B(z)=U(-z)`.

For `p=2z^(3/2)/3`, define the continuous lifted phase

\[
 \Theta(p)=\arg\big(B'(z)+i\sqrt z B(z)\big),\qquad \Theta(0)=0.
\]

The two components never vanish simultaneously. We require only

\[
                  \Theta'(p)>0,\qquad \Theta(p)<p+.89
                  \quad(p>0).                            \tag{2}
\]

Here is a proof using only the definitions just given.

**One first-zero lower bound.** Let `F,G` solve `y''=xy` with initial data
`(1,0),(0,1)`. Their positive-axis series are

\[
 F(x)=\sum_{n\ge0}\frac{x^{3n}}{\prod_{j=1}^n(3j)(3j-1)},\qquad
 G(x)=\sum_{n\ge0}\frac{x^{3n+1}}{\prod_{j=1}^n(3j)(3j+1)}.
\]

Since `U=F-AG` and `U'(3)<0`,
`A>F'(3)/G'(3)`. Sum through `n=8`. The omitted positive derivative terms
of `G` have successive ratios at most `27/(28*30)<1/2`, so twice the first
omitted term bounds their sum. Exact rational arithmetic gives

\[
 F'(3)>18.621389,\quad G'(3)<25.589390,\quad A>.727.
\]

The alternating series on the negative axis show that `B(z)>0` for
`0<=z<=1.015`: its two fundamental parts are bounded below by
`1-z^3/6` and `z-z^4/12`, respectively. At `z=1.015`, the derivative obeys

\[
\begin{split}
 B'(z)&\ge H(z)+A J(z)> H(z)+.727J(z)>.004,\\
 H(z)&=-z^2/2+z^5/30-z^8/1440,\\
 J(z)&=1-z^3/3+z^6/72-z^9/4536>0.
\end{split}
\]

The omitted alternating terms have decreasing absolute values and favorable
sign. Since `B''=-zB<0`, its derivative is positive throughout that interval.
Consequently the first positive zero `z_1` of `B'` exceeds `1.015`.

**The phase and its successive maxima.** Direct differentiation gives

\[
 \Theta'=1+\frac{\sin(2\Theta)}{6p},\qquad
 (\Theta-p)'=\frac{\sin(2\Theta)}{6p}.                    \tag{3}
\]

The phase is in the first quadrant through `z=1.015`, so its derivative
is positive there. For `p>1/6`, positivity follows directly from (3).
These intervals overlap; moreover `Theta'>=1/2` for `p>=1/3`, so the
phase increases to infinity. The local maxima of `Theta-p` occur exactly
at successive zeros of `B'`, where `Theta=(j-1/2)pi`.

Set `v(p)=z^(-1/4)B'(z)`. A direct substitution in `B''+zB=0` gives

\[
             v''+\left(1-\frac7{36p^2}\right)v=0.
\]

Between two successive zeros `p_j<p_{j+1}`, integration by parts and
Poincare give

\[
 \frac{\pi^2}{(p_{j+1}-p_j)^2}\int v^2
 \le\int(v')^2
 =\int\left(1-\frac7{36p^2}\right)v^2<\int v^2.
\]

Thus `p_{j+1}-p_j>pi`, and the successive maxima of `Theta-p` strictly
decrease. The first one is less than

\[
          \pi/2-\tfrac23(1.015)^{3/2}<.89.
\]

Between successive extrema the sign in (3) is fixed, and the initial
value is zero. This proves (2). In particular neither a lower bound on
`Theta-p` nor a first Dirichlet-zero bracket is required.

## 3. The scalar two-speed operator

Fix the triangle parameters and put

\[
 D=.39h^2,\quad L_l=\sqrt{l^2+D},\quad
 \mu_l=l^2/L_l^2\quad(l=a,b),\qquad
 V(X)=\max(-X/a,X/b).
\]

Consider on the line the positive self-adjoint operator associated to

\[
       q(F)=\int\mu_l|F'|^2+V|F|^2,
\]

with its usual `H^1` form domain and finite potential integral. Its
coefficients switch at zero. The form requires **one continuous trace**;
the eigen-equation then imposes continuity of `mu_l F'`. No derivative
matching is imposed on arbitrary form-domain trial functions. Since
`V(X)` tends to infinity, its spectrum is discrete.

At a positive energy `e`, the decaying solution on each half-line is the
corresponding scaled `U`. Its seam Airy variable is
`z_l=e L_l^(2/3)`. With `p=2e^(3/2)/3`, write

\[
 \phi_l=\Theta(pL_l),\qquad
 r=\sqrt{\mu_b/\mu_a}\in(0,1].
\]

Let `Psi` be the increasing lift determined by

\[
 \Psi(\phi)=\arg(r\cos\phi+i\sin\phi),\qquad \Psi(0)=0.
\]

Continuity and flux matching are equivalent to

\[
                \phi_a+\Psi(\phi_b)=j\pi.                 \tag{4}
\]

To include seam zeros without dividing by the function value, the matching
determinant is proportional to
`cos(phi_a) sin(phi_b)+r sin(phi_a) cos(phi_b)`.
One isolated seam zero cannot satisfy it; simultaneous zeros do satisfy it
and allow the nonzero amplitudes to be matched by their derivatives.
Thus (4) includes all eigenvalues, including eigenfunctions vanishing at
the seam. At a matching energy the two recessive amplitudes span a
one-dimensional nullspace (the matching matrix cannot be the zero matrix),
so these scalar levels are simple. Its left side increases strictly from
zero to infinity by (2).
Consequently its fourth positive root is exactly the fourth scalar level.
It suffices to bound that left side strictly below `4pi` at `e=E_b`.

If `b>=.099`, convexity and symmetry of
`sqrt((1-b)^2+D)+sqrt(b^2+D)` give

\[
 L_a+L_b<1.050,\qquad 1/r\le L_b/b<1.444.
\]

Dividing `r cos(phi)+i sin(phi)` by `exp(i phi)` gives a circle with
positive center and radius/center `(1-r)/(1+r)`. Hence

\[
 |\Psi(\phi)-\phi|
 \le\arcsin\frac{1-r}{1+r}<.183.
\]

At `e=15.12^(2/3)` we have `p=10.08`, and (2) now gives

\[
        \phi_a+\Psi(\phi_b)
        <10.08(1.050)+1.78+.183=12.547<4\pi.              \tag{5}
\]

If `b<.099`, take `e=15^(2/3)`, so `p=10`, and set `x=pL_b<1.44`.
Then `0<phi_b<x+.89<pi`. If `phi_b<=pi/2`, also `Psi(phi_b)<=pi/2`.
Otherwise `x>.68` and

\[
\begin{split}
 \Psi(\phi_b)-\pi/2
 &=\arctan\big(r\tan(\phi_b-\pi/2)\big)\\
 &\le r\tan(x-.68)\le .8rx<10b.
\end{split}
\]

For the middle inequality use convexity of tangent on `[0,.76]`,
`tan(.76)<1`, and `(x-.68)/.76<=.8x`. The last inequality follows from
`rx=10b L_a/a` and `L_a/a<1.007`. Finally
`L_a<=a+D/(2a)<a+.006`, so

\[
       \phi_a+\Psi(\phi_b)
       <10(a+.006)+.89+\pi/2+10b
       =10.06+.89+\pi/2<4\pi.                            \tag{6}
\]

Equations (5)--(6) prove that the fourth scalar level is strictly above
`E_b`. The argument includes `a=b`, simultaneous seam zeros, and the
boundary `b=.099`; it is uniform for arbitrarily small positive `b`.

## 4. From slices to the triangle, including the switching seam

Scale the triangle to altitude one. Its horizontal interval is
`I=(-a/h,b/h)` and its height is `d(X)=1-hV(X)`. In each vertical fiber use

\[
 \phi_X(y)=\sqrt{2/d(X)}\sin(\pi y/d(X)),\qquad
 f=F(X)\phi_X+w,\quad \langle w,\phi_X\rangle=0.
\]

For a smooth compactly supported field, differentiation of the moving
integral gives

\[
 \langle f_X,\phi_X\rangle
       =F'-\langle w,\partial_X\phi_X\rangle,
 \qquad
 \|\partial_X\phi_X\|^2
       =(\pi^2/3+1/4)(h/l)^2d^{-2}.                     \tag{7}
\]

There is no moving-endpoint term because both the Dirichlet field and the
sine vanish there. At `X=0`, `d` and `phi_X` are continuous, while their
first derivatives can jump. Formula (7) holds almost everywhere on the
two arms. A jump of a first derivative produces no delta in this first
weak derivative calculation. In particular the same `F(0)` is obtained
from both sides: there is no extra seam trace or seam energy.

For completeness this persists for every `H^1_0` field. The vertical
energy bounds `integral d^(-2)(|F|^2+||w||^2)`. Formula (7) and Cauchy
then bound `F'` in `L^2` for each fixed positive `a,b,h`. Thus `F` is in
`H^1(I)`, is continuous across zero, and has zero endpoint traces: a
nonzero endpoint trace would contradict `integral d^(-2)|F|^2<infinity`.
It extends by zero to an `H^1` function on the line. The general formula
and inequality follow by density, or by weak convergence of these bounds.

The elementary square inequality

\[
 |u-v|^2\ge\mu_l|u|^2-\frac{\mu_l}{1-\mu_l}|v|^2
\]

and the first/second transverse Poincare levels now yield

\[
\begin{split}
 \int_{\Omega}|\nabla f|^2
 &\ge \int_I\left(\mu_l|F'|^2+\pi^2d^{-2}|F|^2\right)\\
 &\quad+\left(4\pi^2-3.54/.39\right)
                      \int_I d^{-2}\|w\|^2.             \tag{8}
\end{split}
\]

Here `pi^2/3+1/4<3.54` and
`mu_l/(1-mu_l)=l^2/(.39h^2)`. The final coefficient exceeds `30.40`,
whereas the proposed level `Lambda=pi^2(1+E_b tau/3)^3` is below `30.33`
for `h<=.165`, including the stronger branch.

For any `s in (0,1)`, convexity gives

\[
       \pi^2d^{-2}\ge
       \frac{\pi^2(1-3s+2hV)}{(1-s)^3}.
\]

After extending `F` by zero, dilation on the whole line gives the fourth
level of this scalar tangent form strictly above

\[
       \frac{\pi^2[1-3s+E_b\tau(1-s)]}{(1-s)^3}.
\]

The dilation preserves the switching point and both half-line coefficients:
the fourth level of `-partial_X(mu_l partial_X)+qV` is `q^(2/3)` times
that for `q=1`. Taking `s=E_b tau/(3+E_b tau)` makes the displayed lower
bound exactly `Lambda`.

If the triangle had fourth level at most `Lambda`, its first four
eigenfunctions would span a four-plane nonpositive for energy minus
`Lambda` times mass. By (8), its map to `F` is injective: an element with
`F=0` has strictly positive shifted energy unless it is zero. Its image
would then be a scalar nonpositive four-plane, contradicting the scalar
fourth-level bound. This proves (1) with multiplicities and without any
assumption on smooth dependence, simplicity, or absence of crossings.

Finally, `pi^2>9.86` and

\[
 (15/3.14160)^2>(3\cdot.945)^3,\qquad
 (15.12/3.14160)^2>(3\cdot.95)^3
\]

give the stated decimal forms. In the welded rectangle,
`h^2=T^3/4<=.45^3/4<.165^2` and
`b=(1-t/sqrt(4+t^2))/2>.099`, verified at `t=2.67` by squaring.

