# A one-variable continuation of the true broad-wall orientation

## 3. Graded arm coordinates and the natural seam flux

The graded construction uses a one-sided variant of the doubly graded Duffy lift from the tall seven-fifths note. Take
$$
 0<r,z<1,\quad v=2r-r^2,\quad d=v'=2(1-r),\quad x=1-z^2,\quad y=xv,\quad J=2zxd.
$$
Use trial products $f=x A(r)B(z)$ with
$$
 A=r(1-r)^2 P_i^{(5,2)}(2r-1),\quad B=z^2 B_j^*(z),
$$
where $B_j^*$ is the degree-$j$ orthogonal polynomial for $z^5(1-z^2)^3$ on $[0,1]$, as in that note. Normalize $A,B$ in $d$ and $2zx^3$. In the natural case append to the radial system the normalized component of $1$ orthogonal to all $z^2 B_j^*$ through $j=30$. It is constructed by exact integer projection before normalization. Use $i\le20$, $j\le30$, with $i+j+1\le39$; the appended column counts as $j+1=0$. Its derivative vanishes at $z=0$, like the others.

Put $E=A'/d,\ F=E',\ H_1=-xB'/(2z),\ L_1=-xH_1'/2$. Then
$$
 f_y=E B,\qquad f_x=(A-vE)B+A H_1,
$$
and the scaled expressions are polynomials
$$
 J f=d A(2zx^2 B),\qquad -J f_{yy}=-F(2zB),\qquad
 -J f_{xx}=-v^2F(2zB)+(2vdE-dA)(2zH_1)-dA(2L_1).
$$
For $\alpha$ a proposed level, the weak residual therefore has bulk data
$J(-P f_{xx}-f_{yy}-\alpha f)$ of bidegree at most $(p,q)=(24,37)$, with trace at $z=0$ divisible by $d$, and natural seam data $P f_x|_{z=0}$ of degree at most $p-1$ in $r$, paired in physical measure $dy=d\,dr$. For the Dirichlet case the seam data are irrelevant. The formulas and integration by parts hold first away from corner endpoints, with bounded first derivatives and integrable scaled second derivatives giving the boundary limits. Equivalently integrate on interior rectangles in $(r,z)$ and pass to the limit with smooth bounded Dirichlet tests; the shrinking apex cross section has zero limiting contribution. The resulting bounded dual identity follows from the flux representation below and density. In the retained stiffness matrices the natural seam term must be included even on trials: the last two terms in the return expression for the horizontal matrix in the script are exactly this term.

For vector fields $G=(G_x,G_y)$ represented in these coordinates choose bidegrees $(p-1,q-1)$ and $(p+1,q-1)$. The flux data map is
$$
   G\longmapsto\left(xd\,\partial_zG_x+2zv\,\partial_rG_x-2z\,\partial_rG_y,\
                           G_x(r,0)\right).                                  \tag{3}
$$
The first output is $-J\operatorname{div}G$. Both data spaces above are attained: choose the constant and linear terms in $z$ of $G_x$ to match its trace and the bulk value at $z=0$ divided by $d$, then integrate the remaining bulk discrepancy divided by $-2z$ in $r$ to get $G_y$. For output coordinates take unweighted shifted orthonormal Legendre products for the bulk, **omitting** $(p,0)$, and the unweighted shifted Legendre coefficients through degree $p-1$ for the seam. The omission is exact because the missing basis element is nonzero at $(r,z)=(1,0)$ whereas the bulk output must vanish there. The unweighted seam coordinates represent equality of functions, not the duality measure.

The input bases are orthonormal for $d$ and $2zx$, as in the tall proof. Write $\mathcal L$ for the Gram of the data map, weighting the $G_x$ rows by $1/1000$ and $G_y$ rows by one in forming the sum of outer products. The minimum of $1000\|G_x\|^2+\|G_y\|^2$ at given data equals the inverse Gram quadratic form and bounds the squared residual norm in the dual of the actual arm energy since $P\ge.001$. The script checks $\|\mathcal L Q-I\|_\infty<.01$ for a symmetric dyadic proposal of denominator $2^{64}$; use $W=(100/99)Q$ as an upper inverse form as in the tall proof. For the Dirichlet sector the bulk data may be completed by **any** seam data. The script uses a fixed dyadic linear map $U$ of denominator $2^{56}$ proposed by minimizing the upper form over these data and takes the congruence by $(I,U)^T$ in block column notation (bulk vector $b\mapsto(b,Ub)$). No accuracy of that proposal is assumed.
