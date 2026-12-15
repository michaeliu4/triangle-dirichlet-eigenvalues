# Equilateral reference modes and moment integrals

For clarity, the equilateral products in the replay can be reconstructed as follows. With $m\ge n\ge1$, energy $m^2+mn+n^2$, take the real/imaginary parts of
$$
a_{mn}\sum_{(k,l,d)} d e^{iku}\sin(lv),\qquad
(k,l,d)\in\{(m-n,m+n,1),(-2m-n,n,-(-1)^m),(m+2n,m,-(-1)^n)\},
$$
where $u=2\pi x/3$, $v=2\pi y/\sqrt3$ on $|u|<(\pi-v)/3$, $0<v<\pi$. The normalization for uniform probability measure is $a_{mn}^2=4/3$ if $m>n$, $2/3$ otherwise; omit the zero odd mode and reverse the odd sign when $m-n\equiv2\bmod3$. On the V-axis multiply terms by $(k^2-3l^2)/4$ for each application of the spin form. Use product-to-sum and
$$
\langle\cos(ku)\cos(lv)\rangle=
\begin{cases}
1&(k,l)=(0,0),\\
0&3\mid k,\ (k,l)\ne(0,0),\\
27(-1)^l/[\pi^2(k^2-9l^2)]&3\nmid k
\end{cases}
$$
for the same-parity frequencies encountered. Subtract the projected products to form the tail Gram matrix $\Gamma=(WP_{\le67})^*Q_{>67}(WP_{\le67})$. The rotation-adapted transformation of $W$ and $\Gamma$ is the same as in the radial proof; the replay gives its complete entry rule. In particular the even and odd sectors are $A_+,E_+$ and $A_-,E_-$, where $A$ means $3\mid(m-n)$; within each species order by energy then by $(m,n)$.

