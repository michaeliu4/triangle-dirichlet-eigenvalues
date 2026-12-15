# Welding two arms at fixed product: strict first- and second-tone order

## 1. Exact two-space pencil

The common reference arm is $\Omega=\{0<y<x<1\}$ with coordinate $x$ from the base tip toward the altitude, scaled by its own run. Use the spaces $X$ of $H^1$ functions with zero trace at $y=0$ and $x=y$, and $D=H^1_0(\Omega)$, so that $D$ has zero trace at the seam $x=1$ as well. Set
$$
 K(u,v)=\int_\Omega u_x v_x,\qquad
 L_\lambda(u,v)=\int_\Omega(u_yv_y-\lambda uv).
$$
Write one argument for the corresponding quadratic form. The contributions on run $l$ are $l^{-1}K+lL_\lambda$. By reflection take $b\ge a$. For the two fields $u_a,u_b$ with matching seam, use the weighted coordinates
$$
 p=\frac{a u_a+b u_b}{a+b}\in X,\qquad
 q=\frac{\sqrt{ab}}{a+b}(u_a-u_b)\in D .
$$
This is a bijection onto $X\oplus D$ by the trace gluing condition. The mass divided by $a+b$ is $\|p\|^2+\|q\|^2$; the similarly normalized shifted energy is precisely
$$
 \mathcal Q_\lambda(p,q)
  =L_\lambda(p)+P K(p)+2\sqrt{PH}K(p,q)+L_\lambda(q)+(P+H)K(q).                   \tag{2}
$$
Indeed the horizontal coefficient matrix is the orthogonal rotation of $\operatorname{diag}(a^{-2},b^{-2})$ induced by the weighted mean and difference; the first diagonal entry is $1/(ab)$ and its determinant is $P^2$.
