# Jacobi spectral barriers on the tall seven-fifths arm

Separate spectral input with exact arithmetic. This uses the Jacobi lower hierarchy and the gradient matrix formulas of the broad Jacobi barrier. No claim about shape derivatives.

On $|x|<y<1$ let $A=-\operatorname{div}M\nabla$ with Dirichlet boundary conditions, $A_0=A|_{\sigma=0}$, and
$$
 M=k\begin{pmatrix}1+r&-\sigma/\sqrt3\\-\sigma/\sqrt3&(1-r)/3\end{pmatrix},
 \quad k=\frac9{4\pi^2},\qquad
 .93\le s\le.962,\quad 0\le w\le2/3,\quad t=\sqrt{w/3},\quad r=s-.132w,\quad \sigma=rt .
$$
The companion triangle_tall_jacobi_barrier.py proves
$$
 \lambda_4(A)>\ell=4.81-35(s-.93),\qquad
 \lambda_{1,\rm odd}(A_0)>5.6 ,
$$
where parity refers to $x\mapsto-x$. It also proves
$$
 r^2+\sigma^2<.970^2,\quad \sigma^2<.85^2(1-r^2),\qquad
 M>\operatorname{diag}(1/18,1/710).
$$

## 1. Support polygon and Jacobi slack

For each of the two endpoint values of $s$, take the curve $r=s-.396t^2$, $\sigma=t r$, $0\le t\le T=.472$. This covers the needed $t$. The curve is the graph of a strictly concave function of $\sigma$: its second derivative has the sign of
$$
 r''\sigma'-r'\sigma''=-.792(s+1.188t^2)<0,\qquad \sigma'=s-1.188t^2>0 .
$$
Use the two endpoints and the four intersections of successive tangents at $t=jT/4$ ($0\le j\le4$). These six points contain the curve in their convex hull: each subarc lies between its chord and the two endpoint tangents, and the interior tangent contacts belong to the adjacent tangent segments by strict concavity. The normal at $t$ in $(r,\sigma)$ coordinates is $(s-1.188t^2,.792t)$. Affine dependence on $s$ gives the joint hull of the twelve triples $(s,r,\sigma)$. The three matrix and ellipse tests above are convex and made on these vertices. The zero-shear odd bound uses just $r=.842,.962$ and interpolation on that fixed odd space.

For the covariance lower form $cB$ from the broad Jacobi proof, the longest edge in the $M^{-1}$ metric is a slant: $M_{11}+M_{22}+2|M_{12}|\ge4M_{22}$ since $r,\sigma\ge0$. Thus the sharp upper limit on $c$ by the directional variance formula there is
$$
 \frac{4\det M}{M_{11}+M_{22}+2|M_{12}|}
   =\frac{4k(1-r^2-\sigma^2)}{4+2r+2\sqrt3\,\sigma}.
$$
At each control use the strictly smaller $c=.99\cdot4(.2279)(1-r^2-\sigma^2)/(4+2r+3.465\sigma)$. This includes the two odd controls.

## 2. Lower-form comparison

Use the gradient-only test through $K=24$ (325 scalar moments). All matrices, the congruence test, ball denominator $2^{96}$ and dyadic denominator $2^{44}$ are as in §§2–3 of the broad Jacobi barrier, changing the cometric and the choice of $c$ as above. For the common rank-three penalty take the first three dyadic columns proposed by the lower form at $s=.946,t=.245$, again with coefficient 100. The exact diagonal-dominance test is performed at the twelve vertices and $c(K+1)(K+3)>\ell$ is checked there. As in the broad proof, this compares the original forms with **the same penalty**, which is what permits interpolation before applying min–max.

For the two odd controls use no penalty, replace $\ell$ by $5.6$, and restrict the retained scalar coefficients to odd Legendre index. All gradient test rows are retained, so the lower-form argument applies on the odd subspace without any modification. The same tail threshold also applies. The script requires NumPy and assertions enabled. Floating-point arithmetic only proposes dyadics and prints diagnostics.
