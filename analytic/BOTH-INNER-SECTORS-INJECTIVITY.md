# Broad companion sector, angular sign, and union across the seam

Regional proof extending the paired tall-sector comparison. The finite-moment replay is triangle_broad_sector.py. The result is regional and computer-assisted, not a determination theorem outside the specified set.

## 1. Conclusion

Use the tall-sector notation $H,V,U,\lambda_i,R,S,T,P_{\log},r,w,z,\rho$ and the same rectangle $1/4\le r\le1/2$, $0\le w=3\sigma^2/r^2\le1$, $\sigma\ge0$. For the **broad** sector reverse the diagonal spin:
$$
 A_0=H-rV,\qquad A=A_0+\sigma U,\qquad
 \rho=r\sqrt{1+w/3},\quad \theta=\pi/3-\arctan\sqrt{w/3},\quad c=\cos(3\theta).
$$
Indeed the spin argument $\pi-\arctan(\sigma/r)$ is reduced modulo $2\pi/3$ by the equilateral symmetry. Thus this covers $\pi/6\le\theta\le\pi/3$, with exactly the same shapes as the tall chart at $w=1$ and the same $r$. Again $r$ derivatives hold $w$ fixed; $z$ derivatives hold $r$ fixed.

The broad chart satisfies
$$
 (\log R)_r<0,\quad (\log S)_r>0,\quad(\log R)_z<0,\quad
 T_r<0,\qquad \boxed{\det D_{r,z}(\log R,\log S)<-.005}.              \tag{1}
$$
The sign changes because $c$ now increases with $w$. Both charts have the same negative determinant in $(\rho,c)$ in their interiors. Moreover, at fixed polar radius, both satisfy
$$
                    (\log R)_c<0.                                   \tag{2}
$$
At the symmetry walls the quotient is used. The seam is not singular.

**Injective region.** The ratio pair is injective on the entire polar disk $\rho\le1/2$ and more precisely on
$$
 0\le\theta\le\pi/3,\qquad
 0\le\rho\le \frac{1/2}{\cos(\min(\theta,\pi/3-\theta))} .            \tag{3}
$$
In particular the seam reaches $\rho=1/\sqrt3$. After determining shape, scale follows from $\lambda_1$. No exclusion of remote partners outside (3) follows here.

To see this, the radius-.30 disk can be glued to **each** sector by the $T,P_{\log}$ argument of the tall-sector note, since its radial signs and the same boundary radius $r_b(w)=.30/\sqrt{1+w/3}$ are available in either rectangle. Each sector is separately injective by the fixed-$R$ graph argument: at any such level the graph is defined on a single interval cut out by the two decreasing endpoint functions $R(.25,w),R(.50,w)$, and along it $\log S$ decreases with $w$ on the tall side and increases on the broad side.

It remains to compare two exterior points on **opposite** sides. Assume they give a common $R$. For the tall point at $w_1$, its radial comparison with the inner boundary, then (2) at fixed $\rho=.30$ along that boundary, give
$$
 R<R_{\rm tall}(r_b(w_1),w_1)
 \le R_{\rm tall}(r_b(1),1)<R_{\rm tall}(.25,1).
$$
All these comparisons stay in the tall rectangle. Also $R\ge R_{\rm tall}(.50,1)$ by the rectangular monotonicities. The seam value range is the same in both charts, so **both** fixed-$R$ graphs include $w=1$, with the same unique radial coordinate there. It is harmless if a graph enters the inner disk: the monotonicities hold on the entire rectangles. We conclude
$$
              S_{\rm tall}\ge S_{\rm seam}\ge S_{\rm broad}
$$
with strict inequality for each point off the seam. Equality of $S$ therefore forces both shapes to be the same seam point. This extra comparison is essential; separate gluing to the disk alone would not justify (3).

## 2. Spectral separation and optimized flux

The common fourth-level test of the tall-sector note applies at the three vertices
$(0,0),(.50,0),(.50,.29)$ in $(r,\sigma)$. Use the rounded first three equilateral Ritz columns at $(.45,.22)$ as the same penalty $20LL^*$, without parity projection. The other vertices both use the Schur test with $W=-.50V+\sigma U$, $C=P(.58H+W)P$ and $\delta=.42\cdot127-8.5$. The script reverses the sign of $V$ in the core and of its coefficient in the omitted Gram. The checks certify $\lambda_4>8.5$ on the full rectangle.

For the bubble trial columns on $\Omega=\{|x|<y<1\}$ keep the same normalization and basis but replace the pure horizontal primitive by a two-component flux. With $k=9/(4\pi^2)$ the form density on gradients $(X,Y)$ is
$$
 k[(1-r)X^2+(1+r)Y^2/3-2\sigma XY/\sqrt3]\ge (X^2+Y^2)/14,
$$
as is immediate at the three vertices (at the last one use $.50-.29/\sqrt3$ before multiplying by $k$). The same bound holds for $A_0$. For any polynomial vector flux $f(F)$ of divergence $F$, integration by parts therefore gives
$$
 \|A^{-1/2}F\|,\ \|A_0^{-1/2}F\|\le D(F):=\sqrt{14}\,\|f(F)\|_{L^2(\Omega;\mathbb R^2)}.
$$
No boundary restriction on the flux is necessary. The relative estimates (2) of the tall-sector note are unchanged.

Here is the construction used for $f$. On monomials $F=x^iy^j$ of degree $\le17$, take $Z(F)=(x^{i+1}y^j/(i+1),0)$. Subtract an arbitrary combination of the vector polynomials
$$
 L_{ab}=(\partial_y\psi_{ab},-\partial_x\psi_{ab}),\qquad
 \psi_{ab}=y^a2^a P_a^{(0,0)}(x/y)P_b^{(0,2a+1)}(2y-1),\qquad
 1\le a+b\le19 .
$$
These are divergence-free. Write $F_0,T_0,J_0$ for the inner-product matrices of $Z$ with $Z$, $Z$ with $L$, and $L$ with $L$, using the indicated rows. The squared flux norm is computed with the Gram
$$
 W_f=F_0-T_0t^*-tT_0^*+tJ_0t^*                                       \tag{4}
$$
for the chosen dyadic coefficient matrix $t$ of the subtraction. This construction approximates a least-norm flux while keeping the divergence **exact**. The replay proposes $t$ by rounding an approximate $T_0J_0^{-1}$: take a floating inverse seed rounded at $2^{-45}$ and iterate $E\mapsto2E-EJ_0E$ three times in scaled integers. Only the resulting center entries of $T_0E$ are used as a dyadic witness. No assumption on inverse precision is made, since (4) is re-evaluated directly for that fixed witness. With $M=\operatorname{lcm}(1,\ldots,39)$, ordinary products of vector components of degree at most 18 have common denominator $M^2$ before the factors $1/(i+1)$, so $M^4,M^3,M^2$ suffice for $F_0,T_0,J_0$ respectively. The repeated use of $D$ below is with this fixed **linear** choice. No asserted parity of the rounded flux is needed.

## 3. Transfer to actual levels

Use exactly the trial and residual definitions in §3 of the tall-sector note with $V$ reversed. The assigned parities are now even, odd, even. Use the same tensor degrees and dyadic scales. The Bernstein tests with (4) give
$$
\begin{array}{c|ccc}
 &\text{value}&\partial_r&\partial_w\\\hline
 \|p\|&1.1&2.3&.12\\
 \|q\|&2.3&8.5&.31\\
 D(P)&.00028&.005&.00005\\
 D(Q)&.0004&.0067&.00009\\
 |g|&.000002&.00027&.000006\\
 |a|&-&5&.35
\end{array}                                                        \tag{5}
$$
Again $|\|u\|^2-1|<10^{-5}$ and
$$
 2.72<a_1<2.96,\quad 5.28<a_2<6.43,\quad 7.27<a_3<7.48 .
$$
In particular $\delta_B\le D(P)+.29D(Q)<.0004$. The same three disjoint intervals $a_i\pm.01$ each contain precisely one simple level by §2, and the same spectral multipliers are at most 10 both on the nontarget space and on the opposite-parity wall space: the only bracket change is $\lambda_2<6.44$.

Retain the notation of the tall-sector §4. The nontarget energy norm is below $.004$, and $|1-\langle\phi,u\rangle|\le.51(10^{-5}+.004^2/2.7)$. Thus
$$
 \eta<.0041,\quad \|e\|<.0025,\quad \|A_0^{1/2}e\|<.0051,\quad
 d\le1.011(2\cdot10^{-6}+10\delta_B^2)<.000004 .
$$
The divided opposite-parity estimate is
$$
 \|A_0^{1/2}e_-\|/\sigma\le10(1.16\cdot.0051+.000004\cdot2.3/\sqrt{2.7}+.0004)<.064.
$$
For the radial derivative $\|u_r\|<6.1$ and $D(B_r)<.0072$ by (5), $\sigma_r<.578$ and the triangle inequality. The paired formula (6) of the tall-sector note gives
$$
\begin{aligned}
 |(\lambda-a)_r|&\le.00027+2d\cdot6.1+2\eta\cdot.0072+2.75\eta^2+5\cdot.0025^2<.0005,\\
 |(\lambda-a)_z|&\le48[.000006+2d(.12+.29\cdot.31)+2\eta(.00005+.29\cdot.00009)+.35\cdot.0025^2]\\
 &\quad+d\cdot2.3(2.3+.064/\sqrt{2.7})+.064\cdot.0004+1.16\cdot.0051\cdot.064<.001 .
\end{aligned}
$$
These errors are smaller than needed for the same allowances $.0004,.0016$ on log derivatives in the tall-sector §5. The tests (7) there pass with the determinant sign reversed, i.e. the trial determinant is strictly **less** than $-.018$. This yields (1) with the same error budget.

## 4. Angular order and exact replay

For $X_i,Z_i$ the trial log derivatives as before, and $\varepsilon=+1$ on tall, $-1$ on broad, both replays check the additional cleared polynomial inequality
$$
 \varepsilon[2r(1+w/3)(Z_2-Z_1)-(X_2-X_1)]>.01.
$$
The error is at most $(4/3)\cdot2\cdot.0016+2\cdot.0004<.006$. At fixed $\rho$, $dr/dw=-r/[6(1+w/3)]$, so the bracket with the actual log-level derivatives equals $6(1+w/3)/r$ times the derivative of $\log R$ in $w$ at fixed $\rho$. Since $c$ decreases with $w$ on tall and increases on broad, this proves (2).

Run each standalone replay with NumPy and assertions enabled, preferably with OPENBLAS_NUM_THREADS=1. All accepted inequalities use integer enclosures as described in the tall-sector §6. As before the numerical proposals are not assumed accurate; the argument is by full-rectangle polynomial bounds.
