# A twelve-control Jacobi fourth-tone barrier for the broad arm

Independent spectral input to the broad continuation; exact arithmetic is used. The comparison is one affine matrix inequality on a convex hull, not pointwise testing of the trial levels. There is no angular derivative claim here.

In the broad coordinates on $|x|<y<1$ use
$$
 M=\frac9{4\pi^2}\begin{pmatrix}1-r&-\sigma/\sqrt3\\
                              -\sigma/\sqrt3&(1+r)/3\end{pmatrix},\qquad
 A=-\operatorname{div}M\nabla
$$
with zero Dirichlet conditions. Let
$$
 .93\le s\le.962,\quad 0\le w\le1.47,\quad t=\sqrt{w/3},\quad
 f=1-.16w+.027w^2=1-.48t^2+.243t^4,\qquad (r,\sigma)=s(f,tf).
$$
Then
$$
                       \boxed{\ \lambda_4(A)>26.9-24s .\ }                    \tag{1}
$$

## 1. Geometry and the scale of the Jacobi comparison

Take the two endpoints in $s$ and at each the six pairs $(r,\sigma)=s(a,b)$ with
$$
 (a,b)=(1,0),(1,.101),(.964,.288),(.908,.427),
      (.83415,.56),(.8231443,.57620101).
$$
The last point is exactly the curve at $t=.7$. The triples $(s,r,\sigma)$ of interest lie in their convex hull. For clarity the elementary planar inclusion is checked in the replay: each successive directed side of the hexagon has all vertices and the whole normalized curve $(f,tf)$ to its left or on it. For the curve, the six signed-area polynomials have degree at most five; their Bernstein controls on each of sixteen equal pieces of $[0,.7]$ are nonnegative by rational arithmetic. This subdivision is only for the scalar hull calculation. Affinity in $s$ finishes the inclusion.

Use the covariance tensor $B$ of the Jacobi lower hierarchy, with $d=0$, so the comparison is simply $cB$. The proof of the finite comparison there includes this case since $c>0$ still controls all degree layers. A sharp pointwise criterion is
$$
 M-cB>0\ \text{uniformly}\qquad\Longleftrightarrow\qquad
 c\max_{j,k}(v_j-v_k)^T M^{-1}(v_j-v_k)<4 .
$$
Indeed $\xi^T B\xi$ is the variance of the three values $\xi\cdot v_j$ with barycentric weights. The largest variance over weights is one quarter the squared range, attained by putting equal weight on the extremes. Use this in every direction and the rank-one form comparison. In this chart the horizontal edge is longest in the $M^{-1}$ metric, since $3M_{22}\ge M_{11}+2|M_{12}|$ by $\sigma^2<3r^2$. Thus the condition becomes
$$
 c<\frac9{4\pi^2}\left(1-r-\frac{\sigma^2}{1+r}\right).
$$
At the six controls with $s=.93$ take $c=.014$ and at $s=.962$ take $c=.0074$. These strict tests use only $9/(4\pi^2)>.2279$.

## 2. Gradients alone and explicit matrices

The lower hierarchy allows any finite polynomial vector fields. To keep the dimension small take **only gradients** of the orthonormal triangular polynomials
$$
 E_{ni}=g_{ni}^{1/2} y^i P_i(x/y)P_{n-i}^{(0,2i+1)}(2y-1),
 \qquad g_{ni}=(n+1)(2i+1),\qquad 1\le n\le K=25,\ \ 0\le i\le n.
$$
For the scalar space include the constant. Let $D_x,D_y$ act on row coefficients, so $(D_x)_{jk}=\int (\partial_x E_j)E_k$ with a single subscript denoting a pair. Write $W=\operatorname{diag}(c n(n+2))$. The matrices of the lower hierarchy are
$$
\begin{aligned}
 Q&= M_{11}D_xD_x^T+M_{12}(D_xD_y^T+D_yD_x^T)+M_{22}D_yD_y^T-W,\\
 L&=-M_{11}D_x^2-2M_{12}D_xD_y-M_{22}D_y^2-W.
\end{aligned}
$$
Delete the constant row and column of $Q$ and constant row of $L$. Indeed the fields are $F_j=\nabla E_j$, the Gram uses $N=M-cB$, and the divergence output is $-\operatorname{div}(N\nabla E_j)$, using $-\operatorname{div} B\nabla E_{ni}=n(n+2)E_{ni}$. These outputs do not leave the scalar space through degree $K$. Therefore
$$
 A\ \ge\ W+L^TQ^{-1}L
$$
on its first 351 scalar moments, plus a decoupled lower bound $c(K+1)(K+3)>26.9-24s$ on the rest. This means a lower bound on the **full form** by the sum of these two terms, not a Ritz restriction.

For the exact derivative matrices, when $n_j\le n_k$ the entry vanishes by degree. Otherwise integration by parts reduces it entirely to the boundary since $\partial E_k$ has smaller degree than $E_j$. Removing the factor $\sqrt{g_j g_k}$, put
$$
 h_{ni}(y)=y^i P_{n-i}^{(0,2i+1)}(2y-1),\quad V_{jk}=\int_0^1 h_j h_k,\quad
 p=(-1)^{i_j+i_k}.
$$
The entries after removal are $(1-p)V_{jk}$ for $x$ and
$2\mathbf1_{i_j=i_k}/(2i_j+1)-(1+p)V_{jk}$ for $y$. Indeed the two slants have normal times $dy$ equal to $(\pm1,-1)dy$ and the top gives the angular Legendre norm. Their common denominator divides the least common multiple of $1,\ldots,51$.

## 3. Common penalty and exact check

Use the **same** three dyadic columns $U$ of scalar moments at every vertex. They are proposed from the lowest three eigenvectors of the finite lower matrix at $s=.95,t=.48,c=.010$, with denominator $2^{44}$. Write $\ell=26.9-24s,\ H=W-\ell I+100UU^T$. At each vertex the replay proves
$$
             R H R^T+T^T L R^T+R L^T T-T^T Q T>0                             \tag{2}
$$
for explicit dyadic proposals $R,T$. Here $R$ is square, proposed as the inverse Cholesky factor of $H+L^TQ^{-1}L$; $T$ is proposed by solving $QT=LR^T$. Use the same denominator $2^{44}$. No accuracy assumption is needed. Square completion gives the true congruence $R(H+L^TQ^{-1}L)R^T$ at least (2), so positivity also proves $R$ nonsingular. Thus $A+100UU^T>\ell$ holds in the full coefficient space, with columns extended by zero above degree 25. The penalty is fixed even though the lower forms at different vertices need not be. Interpolate **the original forms plus that common penalty** by affinity in $(s,r,\sigma)$ and restrict to $\ker U^T$. The min–max principle now proves (1).

The companion triangle_broad_jacobi_barrier.py uses Python and NumPy with assertions enabled, preferably OPENBLAS_NUM_THREADS=1. Ball centers and entrywise radii have denominator $2^{96}$. In forming products of two derivative matrices, keep the unnormalized rational numerators, inserting the integer $g$ on the summed index. For the outside factor $\sqrt{g_jg_k}$ use the integer square root at that scale; a raw product numerator bounded by $m$ before this outside factor, with denominator $d^2$, needs radius only $1+\lceil m/d^2\rceil$. The scalar factors use the earlier 100-term Machin enclosure and integer $\sqrt3$, with radius 100. Ordinary upper bounds after products use the inner dimension times the largest entrywise product uncertainty and one unit for truncation. All large integer matrix products are accelerated by signed limbs of magnitude below $2^{26}$: each signed 64-bit inner sum has absolute sum below $351\cdot 2^{52}<2^{63}$, and the shifted recombination uses arbitrary-precision integers. The check is strict diagonal dominance with diagonal surplus above $1/2$, subtracting a full row of entrywise errors. Floating-point calculations only propose the dyadic data or print diagnostics.
