# Optional elementary Airy inputs for other regional proofs

15 December 2026. This appendix is not needed for the two-speed theorem in
`largeropening-self-contained.md`. It independently supplies all three phase
inequalities cited from §2 of the inward-parallelogram source, and the fourth
Dirichlet Airy-zero bound used by the shorter virtual sector. Thus those
scalar inputs can be cited without importing the inward-parallelogram theorem
or the tighter pointed-map initial-slope estimate.

Use exactly the functions `U`, `B(z)=U(-z)`, `A=-U'(0)` and the phase
`Theta(p)`, `p=2z^(3/2)/3`, constructed in §2 of the main companion.

## Initial constants without an external table

The positive series for `F,G` in the main proof give

```
F'(3)/G'(3) < A < F(3)/G(3),
.727 < A < .731.
```

The upper inequality follows from `U(3)=F(3)-A G(3)>0`.
Sum the positive series through index eight, bound each tail by twice its
first omitted term, and compare rational numbers. This is done in the
standalone checker.

The series of `B` has coefficients

```
c_0=1, c_1=A, c_2=0, c_j=-c_(j-3)/(j(j-1)).
```

At each endpoint `A=.727,.731`, exact sums through degree 99 with twice the
next term in each residue class as tail bound give

```
B'(1.08) < -.095,
B(2.34) < -.002,
-.019 < B(6.78) < -.016.
```

All statements are affine in `A`, so endpoint enclosures suffice. The last
value's tail is below `10^-20`. The omitted-term ratios are less than one
half, including after differentiation. The main proof already gives
`B'(1.015)>.004` and positivity of `B` there. The same elementary alternating
series establishes positivity through `1.08`.

If `z_N` is the first zero of `B'` and `z_D` the first zero of `B`, then

```
1.015 < z_N < 1.08,    z_D < 2.34,
.68 < p_N < .749,      p_D < pi-.75.
```

## All three imported phase inequalities

Put `eta(p)=Theta(p)-p`. The main proof establishes strict increase of
`Theta`, `eta'=sin(2Theta)/(6p)`, and decrease of successive local maxima
of `eta`. Its first maximum is below `.89`.

For the local minima use `f(p)=z^(1/4)B(z)`. Direct substitution gives

```
f'' + (1+5/(36p^2)) f = 0.
```

The standard phase `arg(f'+if)` has derivative
`1+5 sin^2(arg(f'+if))/(36p^2)`. Its increase between consecutive zeros
of `f` is `pi`, and its derivative is greater than one except at isolated
points. Hence consecutive Dirichlet zeros in the `p` coordinate have
spacing less than `pi`. The local minima
`eta(p_D,j)=j*pi-p_D,j` therefore increase. The first is greater than `.75`
by the first-root bound above.

Before the first maximum `eta` increases from zero. On
`[.57,p_N]`, integrate `|eta'|<=1/(6p)` backwards from that maximum:

```
eta(.57) > pi/2 - .749 - (.749-.57)/(6*.57) > .75.
```

Between this point and the first Dirichlet minimum, and thereafter between
successive extrema, the extrema just bounded control the value. Consequently

\[
 \boxed{\quad 0\le\Theta(p)-p<.89\ (p\ge0),\qquad
 \Theta(p)-p>.75\ (p\ge.57),\qquad
 \Theta(p)-p\text{ increases through }p=.68.\quad}
\]

This reproduces precisely the scalar phase information of the cited upstream
section. It does not assert its distinct inward-parallelogram comparison.

## Fourth Dirichlet Airy zero exceeds 6.78

Before a first zero, concavity gives `B(z)<=1+Az`; integrating
`B''=-zB` twice gives

```
B(z) >= 1+Az-z^3/6-Az^4/12.
```

The polynomial on the right is concave on `[0,2]` and strictly positive at
both endpoints for `.727<A<.731`. A first zero through 2 would contradict
this inequality. Thus the first zero is greater than 2.

Between any consecutive zeros through `6.78`, integration of the ODE and
Poincare give

```
pi^2/(spacing)^2 <= integral |B'|^2 / integral |B|^2 <= 6.78.
```

Hence the spacing exceeds `1.20`. There are at most four zeros through
`6.78`, since a fifth would lie beyond `2+4(1.20)=6.8`. Each zero is simple
by ODE uniqueness. The strictly negative value at `6.78`, starting from
`B(0)=1`, forces an odd number of zeros there. That number is at most three.
Therefore the fourth Dirichlet Airy zero is greater than `6.78`.

All rounded comparisons and all series enclosures in this appendix are
checked by `../scalar/largeropening-self-contained-check.py` alongside the minimal
two-speed constants. The same saved PASS output applies. No numerical root
labeling, asymptotic expansion, or external Airy table is used.
