# From the tall wall into the chamber: a paired sector and an enlarged injective set

Regional proof, with a substantive finite exact-arithmetic replay in triangle_tall_sector.py. This is a regional result, not a solution of the unrestricted problem. The construction uses one bivariate variational comparison and a common three-column constraint for a whole sector. No inference from a mesh of individual triangles is used. The key estimate pairs the residual with the error **after** dividing the odd equation by the shear; this does not cost the inverse distance to the symmetry wall.

## 1. Sector and conclusion

Work on the equilateral reference with unit horizontal base, centered horizontally. In physical reference variables use
$$
 H=-\Delta/\kappa,\quad V=(-\partial_{xx}+\partial_{yy})/\kappa,\quad
 U=-2\partial_{xy}/\kappa,\quad \kappa=16\pi^2/9,\qquad
 A_0=H+rV,\quad A=A_0+\sigma U .
$$
The dimensionless Dirichlet levels of $A$ are $\lambda_i$. Set
$$
 R=\lambda_2/\lambda_1,\quad S=\lambda_3/\lambda_1,\quad
 T=\sqrt R+\sqrt S,\quad P_{\log}=\log S/\log R .
$$
The cometric has diagonal $1+r,1-r$ and off-diagonal $\sigma$. We take $\sigma\ge0$ by reflection. Use the closed rectangle
$$
 \mathcal K:\qquad 1/4\le r\le 1/2,\qquad 0\le w=3\sigma^2/r^2\le1,
 \qquad z=\sigma^2=r^2w/3.
$$
In polar cometric variables this means $\rho=r\sqrt{1+w/3}$, $\theta=\arctan\sqrt{w/3}\in[0,\pi/6]$, $c=\cos(3\theta)\in[0,1]$. This is the tall half of the angular chamber. Unless indicated otherwise subscript $r$ holds **$w$ fixed** (a radial derivative), and subscript $z$ holds $r$ fixed: $\partial_z=(3/r^2)\partial_w$.

We prove throughout this sector
$$
 \boxed{\quad (\log R)_r<0,\quad(\log S)_r>0,\quad
         (\log R)_z<0,\quad T_r<0,\quad
         \det D_{r,z}(\log R,\log S)>.005 .\quad}                   \tag{1}
$$
All three levels are simple. In the determinant the radial derivative can equivalently hold $z$ fixed, since the columns then differ from those used here by an elementary shear. The determinant in $(r,w)$ is $r^2/3$ times that in (1). The wall at $w=0$ uses the even analytic quotient.

The signs give **injectivity on the entire sector**, not merely local inversion: at fixed $R$, the admissible $w$ are cut out by $R(1/2,w)\le R\le R(1/4,w)$, an interval since both endpoint functions are strictly decreasing. On this interval $r$ is a unique graph, and $\log S$ along it is strictly decreasing by the determinant divided by $(\log R)_r$. The graph argument is on the full rectangle even if a graph crosses into the inner disk.

The sign agrees with the longest-base orientation. With shorter base 2 the apex height and nonnegative offset satisfy
$$
 h=\frac{\sqrt3\sqrt{1-r^2-z}}{1-r},\qquad s^2=\frac{3z}{(1-r)^2},
 \qquad h^2+s^2=3(1+r)/(1-r).
$$
Here $s\le r/(1-r)$, so $(1-s)^2+h^2>4$. The change $(r,z)\mapsto(h,s^2)$ is positively oriented. The longest-base coordinates $(a,b)=2(1+s,h)/((1+s)^2+h^2)$ have positive Jacobian in $(h,s)$, and the change $s^2\mapsto s$ preserves orientation off the wall. In $(\rho,c)$ the sign is negative, since $\rho_r>0$ and $c$ decreases with $w$.

**Gluing to the whole inner disk.** Use the angular-order result through radius $3/10$ (revision 2), with signs $T_\rho<0$, $T_c>0$, $(P_{\log})_\rho>0$, $(P_{\log})_c>0$ away from the center. These signs give injectivity there directly by comparing two radii and angles, including the center by continuity. The same radial signs hold on $\mathcal K$ by (1). Every ray of $\mathcal K$ meets $\rho=.30$ at
$$
 r_b(w)=.30/\sqrt{1+w/3}\in[.15\sqrt3,.30]\subset[.25,.50].
$$
Thus the entire segment from any sector point exterior to the disk back to that boundary stays in the sector at the same $c$. Write $T_b(c),P_b(c)$ for the boundary values, both strictly increasing. An exterior point at $c_1$ has $T<T_b(c_1)$ and $P_{\log}>P_b(c_1)$. A disk point at $c_2$ has $T\ge T_b(c_2)$ and $P_{\log}\le P_b(c_2)$, assigning any $c_2$ at the center. Equality of $T$ would force $c_2<c_1$, contradicting equality of $P_{\log}$. Hence the map is injective on the **union** of the whole radius-.30 disk with the tall half up to $\rho=.5/\cos\theta$. The scale then follows from $\lambda_1$. This does not exclude a partner outside the union.

## 2. A single fourth-level bound

The sector lies in the triangle with vertices $(r,\sigma)=(0,0),(.50,\pm .29)$. Use $P$ now for projection onto equilateral modes of $H$ with energy $\le127$, $Q=I-P$. Fix three rounded trial columns $L$ supported in $P$, two even and one odd under horizontal-coordinate reversal. The replay proposes them from the first three Ritz vectors at $(.42,0)$ and projects the assigned parities exactly. It checks
$$
 A+20LL^*>8.5
$$
at the center and the positive outer vertex; the negative vertex follows by reflection. Convexity of the inequality for the same penalty and restriction to $\ker L^*$ give $\lambda_4>8.5$ everywhere.

Here are the outer vertex verification details. Let
$$
 W=.50V+.29U,\quad C=P(.58H+W)P,\quad
 Y=PWQWP,\quad \delta=.42\cdot127-8.5>0.
$$
Since $.58>\sqrt{.50^2+.29^2}$, the positive form $.58 H+W$ has $C>0$ and lower-right block at least $QWPC^{-1}PWQ$. Completing the square in $Q$ gives the Schur lower bound
$$
 .42H_P-8.5+20LL^*+C(C+Y/\delta)^{-1}C .
$$
For $K=C+Y/\delta$ replace the last term by $X^*C+CX-X^*KX$ with any rounded trial $X$ (the difference is positive semidefinite). Positivity is tested by a rounded congruence and strict diagonal dominance. At the center the omitted block is already positive. The trigonometric equilateral basis and the full-product formulas for $V^2,VU,U^2$ **as Gram matrices** are the ones in the pre-crossing tall-wall note: subtracting the retained Gram gives the three omitted products. No high-mode derivative is truncated in $Y$.

## 3. Trial columns, dual norm and finite inequalities

For the rest of the proof pull the equilateral reference back to $\Omega=\{|x|<y<1\}$ by $(x/2,\sqrt3(1-y)/2)$, with ordinary area measure on $\Omega$ of mass 1. Write $k=9/(4\pi^2)$. Then
$$
 H=k(-\partial_{xx}-\partial_{yy}/3),\quad
 V=k(-\partial_{xx}+\partial_{yy}/3),\quad U=2k\partial_{xy}/\sqrt3 .
$$
For a polynomial $F$ define $D(F)=\sqrt{3.7}\|\mathcal P_x F\|$, where $\mathcal P_x$ is the zero-mean primitive on $-y<x<y$. Completing the square leaves an $x$-energy coefficient
$$
 k(1+r-\sigma^2/(1-r))\ge k(1+r-r^2/(3(1-r)))>1/3.7
$$
by concavity and the two endpoints. Integrating by parts against any Dirichlet test gives
$$
 \|A^{-1/2}F\|,\ \|A_0^{-1/2}F\|\le D(F).
$$
The squared $D$-norm is additive on opposite parities. Also
$$
 A\ge (1-\sigma/\sqrt{1-r^2})A_0\ge (2/3)A_0,\qquad
 \|A_0^{-1/2}UA_0^{-1/2}\|\le1/\sqrt{1-r^2}<1.16 .                 \tag{2}
$$

For each target $i=1,2,3$ use the trial function $u=p+\sigma q$, level $a$, with $p$ of assigned parity (even, even, odd respectively) and $q$ of opposite parity. These $p,q,a$ are polynomial in $(8r-3,2w-1)$ of bidegree at most $(8,6)$. Put
$$
 B=(A-a)u=P+\sigma Q,\qquad
 P=(A_0-a)p+zUq,\qquad Q=(A_0-a)q+Up,\qquad g=\langle B,u\rangle .
$$
Here $P,Q$ denote the two residual polynomials, not the earlier projections. The replay gives the following simultaneous strict bounds on norms of the quantities and their indicated derivatives:
$$
\begin{array}{c|ccc}
 &\text{value}&\partial_r&\partial_w\\\hline
 \|p\|&1.1&1.7&.15\\
 \|q\|&2.1&8.2&.23\\
 D(P)&.00035&.0053&.00064\\
 D(Q)&.0023&.0191&.00226\\
 |g|&.000002&.00027&.0000072\\
 |a|&-&5&.3
\end{array}                                                       \tag{3}
$$
Moreover $|\|u\|^2-1|<10^{-5}$, and
$$
 2.72<a_1<2.96,\qquad 5.28<a_2<6.42,\qquad 7.27<a_3<7.48.          \tag{4}
$$

## 4. Paired error and the removable wall singularity

From (3), $\delta_B=\|A^{-1/2}B\|\le D(B)<.0008$ by opposite parity and $\sigma<.29$. Each open interval $a\pm.01$ must contain an eigenvalue: otherwise spectral expansion gives $\delta_B^2\ge .01^2\|u\|^2/(a+.01)$. They are disjoint and below 8.5, hence contain exactly the first three simple levels in order by §2. At $\sigma=0$ the same residual test in each assigned parity identifies the parity exactly. In particular
$$
 2.71<\lambda_1<2.97,\qquad 5.27<\lambda_2<6.43,\qquad
 7.26<\lambda_3<7.49.
$$
For all nontarget levels $\mu$ of $A$ the brackets give $\mu/|\mu-a|\le10$. For each current $\lambda$ they also give $\mu/|\mu-\lambda|\le10$ for all levels $\mu$ of $A_0$ **of parity opposite to the assigned one**. The latter comparison uses the wall brackets and the fourth-level bound, not a small-shear Taylor series.

Align the exact normalized eigenfunction $\phi$ with $u$. Put $e=\phi-u$, $d=|\lambda-a|$. The component of $u$ orthogonal to $\phi$ has $A$-energy norm at most $10\delta_B<.008$ by spectral expansion. Its squared ordinary norm is at most $.008^2/2.7$, whence $|1-\langle\phi,u\rangle|\le.51(10^{-5}+.008^2/2.7)$. Thus
$$
 \eta=\|A^{1/2}e\|<.0081,\qquad \|e\|<.005,\qquad
 \|A_0^{1/2}e\|<.010.
$$
The nontarget contribution to $g$ has absolute value at most $10\delta_B^2$, so $d\le1.011(2\cdot10^{-6}+10\delta_B^2)<.000009$.

Write $e_+,e_-$ for parts of assigned and opposite parity respectively. For $\sigma>0$ the exact opposite equation gives
$$
 (A_0-\lambda)e_-/\sigma=-Ue_++(\lambda-a)q-Q .
$$
By the wall opposite resolvent estimate and (2),
$$
 \frac{\|A_0^{1/2}e_-\|}{\sigma}
 \le 10(1.16\cdot.010+.000009\cdot2.1/\sqrt{2.7}+.0023)<.140.     \tag{5}
$$
This is the estimate that permits taking the shear derivative across the entire rectangle.

For either derivative, differentiation of $g$ and the identity $(A-a)e=(\lambda-a)\phi-B$ give exactly
$$
 (\lambda-a)'=g'-2(\lambda-a)\langle\phi,u'\rangle+
              2\langle e,B'\rangle+\langle e,(A'-a')e\rangle.         \tag{6}
$$
For the radial derivative $\sigma_r\le.578$, the relative form norm of $A_r$ is at most $\sqrt{1+1/3}/(1-1/\sqrt3)<2.75$. Also $\|u_r\|\le1.7+.578\cdot2.1+.29\cdot8.2<5.3$ and $D(B_r)\le.0053+.578\cdot.0023+.29\cdot.0191<.0124$. Therefore
$$
 |(\lambda-a)_r|\le .00027+2d\cdot5.3+2\eta\cdot.0124+2.75\eta^2+5\cdot.005^2<.0009 .
$$
For $z$, write $u_z=(3/r^2)(p_w+\sigma q_w)+q/(2\sigma)$ and similarly for $B$. Now $A_z=U/(2\sigma)$ and $\|\phi_-\|/\sigma\le2.1+.14/\sqrt{2.7}$. Use (5) on the opposite terms and the off-diagonal parity of $U$ on the last quadratic form in (6). This gives
$$
\begin{aligned}
 |(\lambda-a)_z|\le{}&
 48[.0000072+2d(.15+.29\cdot.23)+2\eta(.00064+.29\cdot.00226)+.3\cdot.005^2]\\
 &+d\cdot2.1(2.1+.14/\sqrt{2.7})+.14\cdot.0023+1.16\cdot.010\cdot.14
 <.0041 .
\end{aligned}
$$
Simplicity and reflection make each eigenvalue even analytic in $\sigma$ at the wall, hence analytic in $z$. These estimates extend to $z=0$.

## 5. Signed comparison

Let $X_i=a_{ir}/a_i,\ Z_i=(3/r^2)a_{iw}/a_i$. The exact polynomial tests give
$$
\begin{gathered}
 |X_i|,|Z_i|<1,\qquad X_1-X_2>.2,\quad X_3-X_1>.05,\quad Z_1-Z_2>.25,\\
 (X_2-X_1)(Z_3-Z_1)-(X_3-X_1)(Z_2-Z_1)>.018,\\
 (a_2-.01)(X_1-X_2-.001)^2-(a_3+.01)(X_3-X_1+.001)^2>0 .         \tag{7}
\end{gathered}
$$
In the second line the test is the determinant with rows $(a_i,a_{ir},a_{iw})$ minus $.018(r^2/3)a_1a_2a_3$. All other denominators in (7) are likewise cleared by positive factors. The true log-level derivatives differ from $X_i,Z_i$ by less than $.0004,.0016$, respectively, by §4 and $\lambda_i>2.7$. Expanding the determinant with first column 1 into six products, the error is at most $6(.0004+.0016+.0004\cdot.0016)<.013$. This proves the strict determinant in (1). The first and third lines of (7) give all other signs: for the last one, $\sqrt{\lambda_2}(X_1-X_2-.001)>\sqrt{\lambda_3}(X_3-X_1+.001)$ suffices for $T_r<0$.

## 6. Reproduction of the input inequalities

Run OPENBLAS_NUM_THREADS=1 python triangle_tall_sector.py with NumPy, assertions enabled. The file is standalone. Floating point proposes trial columns and congruences only; on another platform the dyadic proposal can differ slightly, but any passing run certifies the stated strict inequalities.

* The equilateral mode construction, trigonometric Gram and integer enclosures for §2 are as in the tall-wall pre-crossing note. Matrices are enclosed entrywise by $(v\pm e)/2^{240}$; in a product with inner dimension $m$ the propagated integer radius is the ceiling of $m(\max|v|f+e(\max|w|+f))/2^{240}$ plus one for flooring, where the inputs are $(v,e),(w,f)$. The proposed penalty, Schur tangent and congruences use denominator $2^{36}$. Strict dominance is checked after charging every entry its enclosure radius. A positive definite square congruence also certifies invertibility of its witness.
* On $\Omega$ take the 120 normalized bubble polynomials
$$
 (1-y)(y^2-x^2)y^i2^i P_i^{(2,2)}(x/y)
                 P_j^{(2,2i+5)}(2y-1),\qquad i+j\le14 ,
$$
with Jacobi polynomials before normalization. Their diagonal mass is checked directly. For monomials $x^iy^j,x^ky^\ell$ let $b=i+k+j+\ell+4$. Both ordinary and primitive Grams vanish if $i+k$ is odd; otherwise their entries are
$$
 \frac{2}{(i+k+1)(b-2)},\qquad
 \frac{2}{(i+1)(k+1)b}
 \left(\frac1{i+k+3}-\frac{\mathbf1_{i\ {\rm odd}}}{(i+2)(k+2)}\right).
$$
These follow by one-dimensional integration and subtraction of the primitive slice mean. With $M=\operatorname{lcm}(1,\ldots,39)$ common denominators $M^2$ and $M^5$ suffice. Use the ordinary matrices for $g$ and the trial mass. For $D(P),D(Q)$ apply the **strong** derivatives in the full monomial space of degree $\le17$, then the primitive Gram; no residual projection onto bubbles is permitted.
* To propose $p,q,a$, use first three normalized Ritz columns at the tensor Chebyshev roots of orders 9 and 7 in $8r-3,2w-1$, aligning signs with the Ritz columns at $(.375,0)$. Assign the matching components to $p$ and divide opposite components by the nonzero sample $\sigma$ to propose $q$. Interpolate in powers and round each coefficient to a multiple of $2^{-42}$, projecting the assigned parities exactly. Only the resulting polynomials, not their sampled accuracy or interpolation error, enter any test.
* For each polynomial convert each variable separately to Bernstein controls on $[-1,1]$. For degree $n$ the control at $j$ of power $k$ is
$$
 \binom nk^{-1}\sum_{i=0}^k(-1)^{k-i}\binom ji\binom{n-j}{k-i}.
$$
This is just the Bernstein expansion of $(t-(1-t))^k$ elevated to $n$ for $t\in[0,1]$. Every value lies in the convex hull of the tensor controls. Norms are bounded by the largest control norm, with adjacent differences multiplied by $4n$ or $n$ in the respective $r,w$ derivative. Ordinary power convolution is used before conversion for products, including (7) and the mass tests. All comparisons are strict integer or rational inequalities on these full-rectangle controls.
