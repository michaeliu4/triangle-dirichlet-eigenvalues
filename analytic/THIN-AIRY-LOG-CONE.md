# Fixed-aperture asymptotic cone for the two log ratios

An additional thin-side structural result, not a global sign proof. Let R=λ₂/λ₁, S=λ₃/λ₁. With A_i (resp. B_i) positive magnitudes of zeros of Ai (resp. Ai′), set
```
A=(A₂−A₁)/(A₃−A₁),   P=log R+log S,   Q=log R−A log S.
```
Use cometric radius r on the equilateral template, angle θ increasing from tall to broad, ε=(1−r)/(1+r). In this chart a sufficient **global** criterion is P_r,P_θ,Q_r<0<Q_θ: a pair with the same P and different radii would have opposite ordering of the angular coordinates, forcing unequal Q. This criterion is strictly stronger than the Jacobian sign alone. Here we prove the four signs in each fixed angular sector bounded away from the tall tip, for all sufficiently thin shapes, conditional only on the first-derivative thin convergence (second angular derivative at symmetry). The proof uses explicit scalar Airy inequalities and finite polynomial arithmetic. No uniform result through the pointed layer or the nonthin region follows.

## Leading quantities

Project the unit equilateral template on the soft axis. Write its three projected points in order with spacings aL,bL and a≥b>0, a+b=1. As θ increases from tall to broad, b increases from 0 to 1/2 with nonvanishing derivative by projective parametrization. The sum of the three squared projected side lengths gives 2L²(1−ab)=3/2. Compressing the transverse coordinate by √ε, then normalizing the longest side to one, gives height h=(√3/2)√ε/(L²+O(ε)) and apex fractions a,b up to O(ε), with differentiated estimates on compact sectors b>0. The Airy-tent expansion thus gives as leading terms of log R and log S the same positive constant times ε^(1/3) times
```
G=(1−ab)^(2/3)(E₂−E₁),    H=(1−ab)^(2/3)(E₃−E₁),
```
where E_j are the eigenvalues for max(−x/a,x/b). By strict Airy gap-ratio monotonicity, Θ=H/G decreases from 1/A to (B₂−B₁)/(A₁−B₁)>1.68. Thus G+H and G−AH are positive, giving the two radial signs.

Write X_j=b^(2/3)E_j and use the Airy function g of the gap-ratio note,
```
g(X)=Ai(−X)Ai′(−X)/(Ai′(−X)²+X Ai(−X)²),   g_j=g(X_j).
s=(g₂−g₁)/(X₂−X₁),   t=(g₃−g₁)/(X₃−X₁),   κ=2a(a−b)/(1−ab).
```
All X_j increase with b. Since dE_j/db=g_j/(3ab^(2/3)), we have X_j′=2X_j/(3b)+g_j/(3a). Therefore 3a(log G)′=s−κ, 3a(log H)′=t−κ. It suffices to prove
```
(s+Θt)/(1+Θ)<κ,                 s−t>(1−AΘ)(κ−t).
```
These are precisely the two angular signs. Use the Airy bounds 2.338<A₁<2.339, 4.087<A₂<4.089, 5.520<A₃<5.521, 1.018<B₁<1.019 and 3.248<B₂<3.249 (A>.549), e.g. [NIST DLMF](https://dlmf.nist.gov/9.9#T1).

## Before X₃ reaches A₁

Write b_* for X₃=A₁, i.e. b_*/(1−b_*)=(A₁/A₂)^(3/2); .300<b_*<.305. On [0,A₁] g is concave by the Airy gap-ratio note, with −1=g′(A₁)≤g′≤g′(0)<1.60. Thus X_j−X_i increases for i<j≤3 since its logarithmic derivative is ≥2/(3b)−1/(3a). The secant slopes s,t decrease, s>t. The first inequality follows from the stronger (s+1.68t)/2.68<κ by comparing left-end slopes to right-end κ on [0,.095],[.095,.15],[.15,.2],[.2,.25],[.25,b_*]. The respective slope upper bounds are 1.60,1.271,1.081,.877,.647; the corresponding κ lower bounds are 1.604,1.363,1.142,.923,.687.

For the second inequality set J=s−t>0 and K=1−AΘ. Then K(0)=0, K′=(1−K)J/(3a).
On b≤.2, X₃<1.8, where .25≤−g″≤2.2. By the divided-difference mean value theorem, J/(X₃−X₂) lies between .125 and 1.10. Since X₃−X₂ increases, K/J≤8.8 b/(3a)≤.734. Also t≥t(.2)>.75, so K(κ−t)<J.
On .2≤b≤b_*, .57<X₁<X₂<1.7, X₂−X₁>.659, and −g″≥.55 on [X₁,X₂]. Hence
```
J≥(1−1/Θ)(s−g′(X₂))≥(1−1/1.68)·.55·.659/2>.073.
```
At b_* we have X₁>.738, X₂<1.659, so Θ≥Θ(b_*)>1.73. Thus K<.051. Since t≥0 and κ≤8/7 in this range, the second inequality follows.

## Beyond the crossing

Here g₁≤0≤g₂, g₃≤0. Put Δ=X₂−X₁. It increases, Δ>.900 and Δ>1.015 when b≥.35. The first inequality, after multiplying by (1+Θ)Δ, follows from
```
g₂+g₃−2g₁ < 3.52(1−2b) < κ(1+Θ)Δ.
```
Indeed |g₁|≤1.14(B₁−X₁) by concavity and monotone secants to B₁, since X₁≥.738, g(.738)>−.316 by the series below and B₁>1.018. Also X₁≥B₁(2b)^(2/3) since E₁ decreases, so |g₁|<.84(1−2b). Similarly g₂≤A₁−X₂ by concavity. Integrating X₂′, using g₂≤1/(2√X₂)<.4 since X₂>1.6, gives
```
0≤X₂≤A₁(2b)^(2/3),   A₁−X₂≤A₁(1−(2b)^(2/3))+(.4/3) log(2a)<1.83(1−2b).
```
Here [1−(2b)^(2/3)]/(1−2b)<.722 on b≥.3. For the right inequality use 2a/(1−ab)≥1.30/.79 on [.3,.35], ≥4/3 on [.35,.5].
For the second inequality, g(1.6)>.37 implies by concavity
```
g₂≥.49(A₁−X₂)>.75(1−2b).
```
Thus g₂−(1−A)g₁−A g₃>KκΔ, since K<.08, Δ≤A₁−B₁<1.321 and κ≤2(1−2b). This is the desired second sign after multiplication by Δ. These bounds have strict margins even after division by 1−2b; the first and second inequalities apply for b<.5, with the endpoint derivative interpreted in the squared distance to symmetry.

## Reproducible scalar bounds

The accompanying exact arithmetic verifies the following inputs. Each entry is the floor of 1000X_j:
```
b       X₁   X₂   X₃
.095    373  755  1067
.15     489 1021  1452
.2      579 1239  1767
.25     661 1444  2058
.30     738 1639
.305    746 1658
.35     811 1827
```
Set U=Ai(−x)/Ai(0), V=U′, h₀=U′(0). The rational variational test from the earlier Airy note with polynomial degree seven gives .729007<h₀<.729012: minimize ∫(f′²+xf²) on f=e^(−x)Σ_{j=0}^7 c_j x^j with c₀=1, and subtract (6/13)∫(−f″+xf)² for the lower bound. To check table entries, put t₀=(a/b)^(1/3) bracketed by adjacent multiples of 10⁻¹¹. At the two endpoints for X_j use opposite signs (−1)^(j−1), (−1)^j of
```
t₀ U(t₀²X) V(X)+U(X) V(t₀²X).
```
Every bracket lies between consecutive split Dirichlet levels, obtained by merging A_j and A_j/t₀², with zero as initial lower cutoff. Codimension-one min–max or the strictly monotone scalar Dirichlet-to-Neumann matching equation gives the index. For evaluating U,V on 0≤x≤4.81 use the two series starting at 1 and x with coefficients recursively multiplied by −x³/[(3n+j)(3n+j−1)] at n≥1, j=0 or 1, multiplied by 1 and h₀ respectively. Through n=19 the remaining function and derivative tails are below 10⁻¹⁰ by alternation. The same evaluations of g at the lower X bounds give upper secants since g is concave; upper X bounds at .2 give t(.2)>.75.

For the three curvature checks put D=v²+xu², p₀=−uv, p_{j+1}=D(∂x+v∂u−xu∂v)p_j−(j+1)u²p_j. Then g″=p₂(U,V)/D³. Truncate U,V through n=8 on [0,1.8], with uniform errors below 2·10^−11 by alternating series; both truncated and full functions are bounded by 4 (use concavity of U and integrate U″=−xU). The coefficient ℓ¹ norm in u,v of p₂+kD³ is ≤200 for x≤1.8 and k≤2.2; hence the truncation error is ≤6·4⁵·200·2·10^−11<.00003. In the following table use h₀∈[.728,.730], and write the polynomial in the Bernstein basis on the x interval and this h₀ interval, degrees 153 and 6:
```
x interval      polynomial          lower bound on each coefficient
[0,1.8]       −p₂−.25D³                       .002
[0,1.8]        p₂+2.2D³                       .275
[.57,1.7]     −p₂−.55D³                       .045
```
This gives the stated signs without a mesh. The scalar certificate does involve significant exact arithmetic; these asymptotic coordinate signs alone do not solve the two-dimensional inverse problem.
