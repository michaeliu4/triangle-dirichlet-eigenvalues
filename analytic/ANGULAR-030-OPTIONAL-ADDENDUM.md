# Removing the inner-disk majorant argument

Addendum to Angular order through radius 3/10, revision 2. This gives the **same** injectivity result, not an enlarged region. Its benefit is one proof for the full disk, using only the fixed equilateral moments through energy 342. The earlier radius-1/5 series majorants can be omitted. Retain §§1–6 and §8 of revision 2, with the following modifications. All notation refers to that note.

## 1. Inputs for the full disk

Use $0\le z=r/.3\le1$ throughout. The ground and doublet at 3 and 7 remain separated from the rest by $(1\pm r)H$ and the inherited bound $\lambda_3<7.552$ (also $(1+r)7\le9.1$ alone is not enough near $.30$). For clarity the graph recursion on the fixed space through 342 is as follows. At either energy $E$, with $P$ the inclusion of its eigenspace, $Q=I-PP^*$, restrict the following blocks to the retained modes for the recursion:
$$
D=|H_Q-E|,\quad J=\operatorname{sgn}(H_Q-E),\quad A=P^*WP,\quad
B=D^{-1/2}QWP,\quad C=D^{-1/2}QWQD^{-1/2}.
$$
Write $p=\sum_{i=1}^9r^ip_i$, $K=rA+rB^*p$. Put $p_1=-JB$ on the retained modes and for $2\le n\le9$ use
$$
p_n=-J\left(Cp_{n-1}-D^{-1}\sum_{i=1}^{n-1}p_i K_{n-i}\right)
$$
with $K_j$ the coefficient of $r^j$. After this, use the **full** blocks with $p$ extended by zero. This is only a choice of a trial polynomial; no convergence theorem is invoked.

Extend (2) to $z\in[0,1]$, removing the powers of $r$ by polynomial division at zero. The exact same arithmetic gives
$$
\begin{array}{c|ccc}
X& X/r^2& X_r/r& X_c/r^3\\
\mathsf M_p&[-.2023,-.0458]&[-.5687,-.0490]&[.2244,.2633]\\
G_p&[.9357,1.0223]&[1.7613,2.0565]&[.1188,.1460]\\
d_p&[.7208,.7594]&[1.4396,1.5741]&[.0527,.0553].
\end{array}
$$
In §3 split $T=T_0+T_+$ into its linear and remaining parts. In this addendum $T_0$ means the linear term, not the connection matrix in §5. Two extra Frobenius rows for the first three components of the jet are
$$
\begin{array}{c|cc}
E&T_0/z&T_+/z^2\\
7&(.02731,.02731,.02731)&(.017,.0202,.0417)\\
3&(.00827,.00827,.00827)&(.0046,.0056,.0113).
\end{array}
$$
The replay of this addendum differs from the previous one only in using the full interval for (2) and adding these split rows (labels t0 and trem).

## 2. Subtract the invariant quadratic error

The original estimates (1)–(6) already hold at all $z\in[0,1]$ with §3's operator inputs. They yield the value, radial and $G$ angular errors needed everywhere, since the $G$ jet already has order $z^3$. For the trace errors (6) gives only order $z^2$. In the range $5/8\le z\le1$ the wall conversion in §7 gives
$$
|\operatorname{tr}(\Delta_7)_c|/r^3<.338,\qquad
|(\Delta_3)_c|/r^3<.0093
$$
by using $z^2/r^3\le(8/5)/.3^3$. We prove these bounds on the remaining disk by exploiting an exact cancellation.

For $z\le t=5/8$, use **ordinary** jets through two angular derivatives and the unweighted Frobenius norm on graph columns. Put
$$
R_0=r\Pi B,\qquad L_0=\mathcal L_F-J,\qquad Y=y+R_0.
$$
Since $JR_0=R_0$, (1) gives
$$
(J+L_0)Y=-(R-R_0)m-R_0(m-I)+L_0R_0,\qquad
\Delta+R_0^*R_0=R^*p\,m-(R-R_0)^*R_0+R^*Y .
$$
Crucially, $\operatorname{tr}(R_0^*R_0)$ is an invariant homogeneous quadratic in the two spin coordinates, hence independent of the direction. The second equation therefore computes the angular trace derivatives from errors of order $z^3$, with no passage through an infinite sequence of higher angular moments.

Here are explicit checks. Use the product $*$ of §1 restricted to the first three entries, $e=(1,1,1)$, $e_0=(1,0,0)$. In the order 7, 3, the jet constants of $R,R_0,R-R_0$ after removing powers $z,z,z^2$ are respectively
$$
\begin{array}{c|ccc}
&b&b_0&b_+\\
7&(.0314,.0349,.0508)&.02731 e&(.0171,.0202,.0418)\\
3&(.0092,.0102,.0142)&.00827 e&(.0046,.0056,.0113).
\end{array}
$$
These follow by the split $T$ table and orthogonality to $R_l$. The constant $h$ for $m-I$ after removing $z^2$ is $(.066,.049,.125)$ or $(.018,.0058,.0176)$, using $m-I=-m(M-I)$ for the value, and the inverse jet from §6 for derivatives. Let $i=e_0+t^2(0,h_1,h_2)$. Let $a$ be the first three §3 constants for $u$, and $f=(\rho,f_1,f_2)$ as in §5. The latter bounds the jet of $F$ **times $z$** by §3 and (6).

Using $H_c,N$ of §4, an operator jet constant for $L_0/z$ is
$$
l=.3\bigl(\|C\|e+2t\|B\|e*a+t^2\|A\|e*a*a\bigr)
+(.25 e_0+t^2a*a)*f.
$$
This is bounded by $(.897,.971,1.266)$ or $(.440,.447,.500)$. Thus the right side of the $Y$ equation has jet bounded by $z^2 j$ where
$$
j=b_+*i+t\,b_0*h+l*b_0
\le (.0428,.0736,.1605)\quad\text{or}\quad(.00834,.0131,.0268).
$$
Using the latter displayed bounds and $d_0=1-t l_0>0$, the ordinary jet of $Y$ is bounded by $z^2 q$ with
$$q_0=j_0/d_0,\qquad q_1=(j_1+t l_1q_0)/d_0,\qquad q_2=(j_2+t l_2q_0+2t l_1q_1)/d_0.$$
Indeed $J$ is isometric, and the derivative formulas follow successively from the first equation. Taking $D_0$ as in §6 for the retained nuclear jet, the second equation gives the ordinary nuclear jet
$$
z^3 (t^8 D_0*i+b_+*b_0+b*q)
\ \le\ z^3(.00354,.01392,.0720)\quad\text{or}\quad z^3(.000145,.000410,.00140).
$$
The wall conversion in §7 now gives angular trace bounds $.315$ and $.0067$ times $r^3$, as desired.

## 3. Comparison without an inner breakpoint

It follows that $|(\mathsf M-\mathsf M_p)_c|/r^3<.191$, and the bounds on the full disk yield
$$
\begin{aligned}
-.214&<\mathsf M/r^2<-.034,&\mathsf M_r/r&<.022,& .0334&<\mathsf M_c/r^3<.455,\\
.933&<G/r^2<1.026,& G_r/r&>1.738,&.072&<G_c/r^3<.1921,\\
0&<d/r^2<.761,&d_r/r&>1.434,&.043&<d_c/r^3<.065 .
\end{aligned}
$$
In §7 use the same value and radial bounds for $m_0,J_0$ and replace only the two angular bounds by
$$.032<(m_0)_c/r^3<.466,\qquad .072<(J_0)_c/r^3<.206.$$
Since $.032>.126\cdot.206$ and $.072>.063\cdot.466$, all four strict coordinate signs hold throughout the punctured disk. This yields the same conclusion as revision 2 without invoking the inner-disk series argument.
