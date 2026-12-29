// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#import "formulation.typ": plot as drawing

= Decaying tails and persistent ripples <sec-capillary-gravity>

A small ripple beside a large crest presents a practical question. Would it disappear if we moved the boundary farther away? A complex decay exponent predicts a ripple with a shrinking envelope. A real propagating wavenumber permits a permanent wave train. These two cases require different far-field conditions, different checks on the velocity and different interpretations of the integrated energies.

The surface equation and its two localised balances are given by @thm-babenko, @thm-virial and @thm-scaling. The linearisation in @thm-self-adjoint applies at either type of profile. To identify the possible tails we first linearise about still water. Throughout this chapter $s="Fr"^2>0$ and $b="Bo" gt.eq.slant 0$. Reversing the wave speed preserves the linear spectrum.

== Which waves can travel with the core? <sec-radiation>

For a propagating mode of dimensionless wavenumber $k>0$, put $kappa=i k$ in @eq-tail and divide by $cosh k$. The result is the squared linear phase speed
$ s=P_b (k)=(1/k+b k)tanh k, quad P_b (0)=1. $ <eq-radiation>
In particular $P_b (k)=1+(b-1/3)k^2+(2/15-b/3)k^4+O(k^6)$. The sign change at $b=1/3$ separates two types of long waves. At that value the first correction is $k^4/45$.

#proposition[The number of distinct positive radiation wavenumbers is given by @tab-regimes. For $0<b<1/3$ write $s_* = min_(k>0) P_b (k)$. The coalescing positive root at $s=s_*$ is double. A zero-wavenumber mode at $s=1$ is counted separately.] <prop-radiation>

#figure(table(
  columns: (1.05fr, 1.08fr, 1.45fr), align: left, inset: 5pt,
  table.header([Bond number], [Squared speed], [Positive radiation roots]),
  [$b=0$], [$0<s<1$ / $s gt.eq.slant 1$], [One / none],
  [$0<b<1/3$], [$s<s_*$ / $s=s_*$], [None / one double],
  [$0<b<1/3$], [$s_*<s<1$ / $s gt.eq.slant 1$], [Two / one],
  [$b gt.eq.slant 1/3$], [$0<s lt.eq.slant 1$ / $s>1$], [None / one],
), caption: [Linear waves stationary in the frame of the core. Each positive root also has its negative partner. A resonance permits a persistent tail but does not establish nonlinear existence or fix its amplitude.]) <tab-regimes>

#proof[
  We locate all extrema before comparing levels.

  *Step 1.* Multiplying the derivative by a positive quantity gives
  $ 2 k^2 cosh^2 k P'_b (k)
   = b k^2 (sinh(2k)+2k)-(sinh(2k)-2k). $
  Its sign is that of $b-B(k)$, where
  $ B(k)=(sinh(2k)-2k)/(k^2 (sinh(2k)+2k)). $
  Divide both series by $k^3$ and set $t=k^2$. The numerator and denominator have positive coefficients $a_j,d_j$ with $a_0/d_0=1/3$ and $a_j/d_j=4/((2j+3)(2j+2))$ for $j gt.eq.slant 1$. These ratios strictly decrease. In the numerator of the derivative of the quotient the paired terms are
  $ sum_(j>l gt.eq.slant 0) (j-l)(a_j d_l-a_l d_j)t^(j+l-1)<0. $
  Absolute convergence permits pairing. Thus $B$ falls from $1/3$ to zero.

  *Step 2.* For gravity $P_0$ decreases from one to zero. For $b gt.eq.slant 1/3$ the function increases from one to infinity. Between these Bond numbers there is exactly one stationary point, a strict minimum with positive second derivative since $B'<0$. Counting the intersections with the horizontal line of height $s$ gives @tab-regimes.
]

For $b=0$, $s>1$ the gravity wave decays. To exclude a slower complex exponent take the transverse mode $v(r)=sin(kappa r)/kappa$ for $0 lt.eq.slant r lt.eq.slant 1$. The equation $-v''=kappa^2 v$ has $v(0)=0$, $s v'(1)=v(1)$ by @eq-tail. Integration against $overline(v)$ gives
$ kappa^2 integral_0^1 abs(v)^2 dif r
 = integral_0^1 abs(v')^2 dif r - abs(v(1))^2/s
 gt.eq.slant (1-1/s) integral_0^1 abs(v')^2 dif r>0, $
because $v(1)=integral_0^1 v' dif r$. Hence $kappa^2$ is real positive. On $(0,pi/2)$ the derivative of $tan(kappa)/kappa$ has the sign of $kappa-sin(2 kappa)/2>0$. This proves the leading-root assertion used in @sec-petviashvili.

== When does a depression oscillate? <sec-depression>

For $0<s<1$ and $b>1/3$ there is no propagating resonance. The leading decaying modes still change character. The bound $b<4/pi^2$ alone does not decide which type occurs.

#theorem[Let $0<s<1$, $b gt.eq.slant 1/3$, $p_n=n^2 pi^2$ and define
$ B_s (t)=(1-s)/t + 2 s sum_(n=1)^infinity 1/(p_n-t), quad
  b_c (s)=min_(0<t<pi^2) B_s (t). $ <eq-transition>
Exactly two roots of @eq-tail, counted with multiplicity, have $0<Re kappa<pi$. Above $b_c$ they are real and distinct, at $b_c$ they coincide and below $b_c$ they form a nonreal conjugate pair. The threshold satisfies $b_c (s) lt.eq.slant 4/pi^2$.] <thm-tail-band>

#proof[
  First count every zero in the vertical strip. A convex one-variable function will then tell us how many of those zeros are real.

  *Step 1.* On the imaginary axis $f(i y)=cosh y (P_b (abs(y))-s)>0$ by @prop-radiation. At the other edge, direct substitution gives
  $ Im f(pi+i y) = pi (b-1/(pi^2+y^2)) sinh y, quad f(pi)=s. $
  This imaginary part has the sign of $y$. Hence the right edge from $-i T+pi$ to $i T+pi$ passes from the lower half-plane through the positive axis into the upper half-plane. Uniformly in $0 lt.eq.slant x lt.eq.slant pi$,
  $ f(x±i T)= (b T e^T)/2 e^(∓ i x)(1+O(1/T)). $
  Indeed $sin(x+i T)=(i/2)e^(T-i x)(1+O(e^(-2T)))$, and $1/(x+i T)-b(x+i T)=-i b T+O(1)$. Conjugation gives the lower edge. For large $T$ the relative error has modulus below one half, so these edges avoid zero. Their continuous argument increments tend to $pi$ each when the rectangle is traversed counterclockwise. The right edge contributes a change tending to $2 pi$ and the left edge contributes zero. The total divided by $2 pi$ is an integer tending to two. The argument principle thus counts exactly two zeros for every sufficiently large $T$.

  *Step 2.* To count real roots put $t=kappa^2$ and $v(r)=sin(kappa r)/sin kappa$ for $0<kappa<pi$. The difference $v-r$ vanishes at both endpoints and solves $-(v-r)''-t(v-r)=t r$. Twice integrating against $sin(n pi r)$ gives its sine coefficient
  $ (2t)/(p_n-t) integral_0^1 r sin(n pi r) dif r
     = (2 t (-1)^(n+1))/(n pi (p_n-t)). $
  The derivative series is absolutely and uniformly convergent by comparison with $sum n^(-2)$. Evaluating at $r=1$ yields
  $ kappa cot kappa = v'(1) = 1-2t sum_(n=1)^infinity 1/(p_n-t). $
  Therefore $f(kappa)=0$ on this interval is equivalent to
  $ b = (1-s kappa cot kappa)/t = B_s (t). $

  *Step 3.* Both ends of the interval have infinite positive limits. Termwise differentiation on compact subintervals gives
  $ B''_s (t) = (2(1-s))/t^3+4s sum_(n=1)^infinity 1/(p_n-t)^3>0. $
  The minimum is unique and the crossing there is double. Evaluation at $kappa=pi/2$ gives $B_s (pi^2/4)=4/pi^2$. A horizontal level above the minimum intersects twice, and a level below misses it. The count in Step 1 and real coefficients then force the remaining alternative to be a conjugate pair.
]

At $abs("Fr")=0.7$ minimisation gives $b_c approx 0.362009501$. Thus $b=0.40$ and $b=0.36$ lie on opposite sides even though both are below $4/pi^2$. A simple real leading mode with nonzero amplitude gives eventual monotone decay. The double root admits a linear prefactor in $abs(xi)$. A pair $r±i l$ gives a real combination $e^(-r abs(xi)) [A cos(l abs(xi))+B sin(l abs(xi))]$. The linear calculation determines the available modes. Their coefficients depend on the nonlinear wave.

#drawing("depression-waves", caption: [The left panel shows $abs(x)/d lt.eq.slant 6$ at $abs("Fr")=0.6$ for $b=0.46,0.40$, at $0.7$ for $b=0.36$ and at $0.75$ for $b=0.34$. The right panel shows $abs(h)/d$ on $1.5 lt.eq.slant x/d lt.eq.slant 16.5$. Gaps mark sign changes or samples at or below $10^(-13)$. Only the $b=0.34$ data resolve a change of sign in this window.]) <fig-depression-waves>

== Isolating the first pair <sec-winding>

A numerical search for a root can converge to a faster mode. For the waves in @fig-depression-waves we can exclude all slower exponents by a second, finite winding calculation. Let $N(a)$ count the zeros in $0<Re kappa<a$, $abs(Im kappa)<8$. The parameters in @tab-decay are exact decimals. The first two counts in each row enclose the change across a narrow band.

#figure({
  set text(size: 9.5pt)
  table(columns: 5, align: (right,right,center,center,right), inset: 5pt,
    table.header([$"Fr"$], [$b$], [Edges $a_1,a_2$], [$N(a_1),N(a_2)$], [Leading $kappa$]),
    [$-0.6$], [$0.46$], [$1.40,1.43$], [$0,1$], [$1.413762735878$],
    [$-0.6$], [$0.40$], [$1.57,1.61$], [$0,1$], [$1.589644074082$],
    [$-0.7$], [$0.46$], [$1.35,1.39$], [$0,1$], [$1.369985057437$],
    [$-0.7$], [$0.40$], [$1.58,1.62$], [$0,1$], [$1.597718952999$],
    [$-0.7$], [$0.36$], [$2.01,2.04$], [$0,2$], [$2.024828728170 ± 0.099183790423 i$],
    [$-0.75$], [$0.34$], [$1.90,1.95$], [$0,2$], [$1.945817383847 ± 0.462076561255 i$],
  )
}, caption: [Counts for the entire dispersion function and decay exponents in inverse depths. The two members of each oscillating pair have identical real parts.]) <tab-decay>

To reproduce the count, traverse each rectangle counterclockwise with interval arithmetic. Bisect a segment until the interval image under $f$ lies in one open coordinate half-plane. In that half-plane a continuous argument takes values in an interval of length $pi$, so the principal argument of the endpoint ratio gives its full change. Add those increments and divide by $2 pi$. With 117 decimal digits of working precision the enclosing intervals each contain the single integer shown. No root above or below the rectangles can intervene. Indeed for $z=x+i y$, $abs(tan z)^2=(sin^2 x+sinh^2 y)/(cos^2 x+sinh^2 y) gt.eq.slant tanh^2 y$. Thus for $abs(y) gt.eq.slant 8$,
$ abs((1/z-b z)tan z) gt.eq.slant (8 b-1/8)tanh 8>s. $

One can isolate the quoted digits as well. Starting with each displayed estimate, refine the root by Newton iteration at 100 decimal digits. For the resulting centre $z_0$ take $r_0=10^(-96)$. On $abs(z)<6$ the identity $sin z/z=integral_0^1 cos(t z) dif t$ bounds this function and both derivatives by $e^6$. The product rule gives $abs(f'') lt.eq.slant (2+24+37+4)e^6<10^6$ for the parameters here. Direct interval evaluation for the decay roots and the radiation root below gives
$ (abs(f(z_0))+500000 r_0^2)/(r_0 abs(f'(z_0))) < 8 times 10^(-5). $
On the circle the linear term dominates the constant and the Taylor remainder together. Shrinking these two contributions to zero continuously preserves the winding number one. The resulting disk therefore contains a single zero, and lies inside the rounding intervals shown. This enclosure concerns the linear equation only.

For a depression, `tail_decay_roots` first minimises $B_s$ in @eq-transition. A safeguarded Newton solve locates the smaller real root on the left of the minimum when the level exceeds the threshold. Below the threshold the code refines complex seeds. The winding test is an independent check. Very near coalescence repeat at higher precision to separate the roots. The function `tail_decay_rate` returns only the real part for a depression. In the supercritical capillary case its gravity value serves to initialise the core and choose an interval. It gives no decay law for a permanent tail.

== A train of waves beyond the crest <sec-generalized>

When $0<b<1/3$ and $s>1$, @prop-radiation gives one positive $k_"rad"$. At $"Fr"=1.2$, $b=0.25$ it is
$ k_"rad" = 4.95297998387308258012305241854778242 $ <eq-krad>
to the digits shown. This is a prediction for infinitesimal waves on the nominal background. The spectrum in @fig-generalized-wave samples multiples of $pi/L$ in $xi$. A wavelength measured along the nonlinear surface in physical $x$ is a third quantity.

#drawing("generalized-wave", caption: [The physical profile at nominal $"Fr"=1.2$ and $b=0.25$ is shown over $abs(x)/d lt.eq.slant 18$. The strip spectrum plots the modulus of the Fourier transform divided by $N=1024$, for positive modes 1 through 201 ($k lt.eq.slant 15$), excluding the mean. The circle marks the measured peak and the vertical line the linear prediction from @eq-radiation.]) <fig-generalized-wave>

For $L=17 log(10)/kappa_g$ with $kappa_g$ the gravity exponent at the same speed, $L approx 42.146317$. At $N=1024$ the nearby peak occurs at order 65, or $65 pi/L approx 4.84511$. The sampled crest-to-trough height is $0.38782224 d$. Set this half-length explicitly. The default interval at this speed gives a different sampled height, about $0.38719 d$. This last number depends on where the trough falls between samples. A nonzero tail contributes energy in each period. Whole-line quantities in @eq-integrals and the passage displacement in @eq-drift then require a separate treatment. In particular the localised virial diagnostic is undefined.

== Recovering the flux and the physical depth <sec-recalibration>

The derivation for still water used the same speed to set the Bernoulli constant and the flux. For a periodic tail the two roles separate, as in #cite(<Clamond2015a>, supplement: [pp. 666–669, (2.4)–(2.8) and (2.22)]). One may set the integration constant in the surface equation to zero by choosing a provisional datum. Write $s$ for the provisional Bernoulli constant in depth units. The map determines the missing flux factor.

#proposition[Let a smooth periodic trace satisfy @eq-babenko with zero right side and have a regular strip map with periodic derivative. Then
$ Q^2=(s-2 eta+2b cal(K)) R^2 $ <eq-flux-factor>
is constant. When it is positive, the relative velocity is $-Q/z'$ with the sign of $Q$ chosen for the propagation direction. For a localised wave $Q^2=s$.] <prop-flux-factor>

#proof[
  We construct an analytic function from the tangent and show that the imaginary part of its product with $z'$ vanishes on both edges.

  *Step 1.* Put $P=s/2-eta+b cal(K)$ and $p=-s eta/2+eta^2/2+b(X/R-1)$. The tangent derivatives in @thm-babenko give
  $ D p &= -s Y/2+eta Y-b Y cal(K)=-P Y, \
    P X-C p &= s X/2-eta X+b D(Y/R)+s C eta/2-C(eta^2)/2+b C(1-X/R) \
            &= s/2+cal(B)_"CG" (eta)=s/2. $
  Extend $p$ harmonically from the top with zero bed trace and take it as the imaginary part of a holomorphic function. Its derivative has top trace $C p+i D p$ by @eq-c-symbol and is real on the bed. Hence adding $s/2$ to this derivative produces a periodic holomorphic function $V$ with top value $P(X-i Y)$.

  *Step 2.* The product $V z'$ is real on the bed since both factors are real there. Its top value is $P(X-i Y)(X+i Y)=P R^2$. The imaginary part is harmonic with zero values on both edges. Integrating its squared gradient on a period gives zero by integration by parts, since the vertical sides cancel. The imaginary part thus vanishes throughout. The Cauchy--Riemann equations force the real part to be constant. Doubling that constant proves @eq-flux-factor.

  *Step 3.* The relative potential $-Q zeta$ gives squared speed $Q^2/R^2=s-2 eta+2 b cal(K)$, the required surface Bernoulli law. Its streamfunction jump is $Q$ across the unit strip. The still-water limit $R -> 1$, $eta,cal(K) -> 0$ fixes the localised value.
]

The mean level must be found in physical horizontal distance. Restore dimensional quantities and let $d_0$ be the provisional depth. Following #cite(<Clamond2015a>, supplement: [p. 671, (3.1)–(3.6)]), select a region beyond the decaying core and fit a common period $2 ell$ to the elevation $h$ and the squared relative surface speed $q_s^2$,
$ h(x) approx sum_(m=-M)^M h_m e^(i m pi x/ell), quad
  q_s^2 (x) approx sum_(m=-M)^M q_m e^(i m pi x/ell). $
Here $q_s^2=g d_0 Q^2/R^2$. Each nonconstant harmonic integrates to zero over a period. The curvature does too, because it is the horizontal derivative of $h_x / sqrt(1+h_x^2)$. Averaging the surface Bernoulli equation therefore gives
$ macron(h)=h_0, quad d_infinity=d_0+h_0, quad B_infinity=2 g h_0+q_0, quad
  (c'_infinity)^2=B_infinity-2g h_0=q_0. $
The resulting parameters in the convention based on the Bernoulli speed are
$ "Fr"_infinity = "sign"("Fr") sqrt(q_0/(g d_infinity)), quad
  "Bo"_infinity = tau/(rho g d_infinity^2). $ <eq-recalibration>
The paper absorbs density into its surface-tension coefficient and takes positive speed. The signed expression above restores the direction. In the frame with zero mean discharge the speed instead has magnitude $abs(Q) d_0 sqrt(g d_0)/d_infinity$, by the flux through the strip. Neither definition requires the surface mean in $xi$ to vanish.

For the wave in @fig-generalized-wave the distinction is measurable. After each doubling of $N$ we interpolate the preceding profile in the strip and solve again at fixed $L$. Let $A$ be the arithmetic mean on the even half-grid of the right side of @eq-flux-factor. Define
$ e(a)=max_j abs((a/R_j^2+2 eta_j-2 b cal(K)_j-s)/2). $
The comparison in @tab-flux shows why subtracting a constant from the pressure alone is insufficient. The difference between $a=s$ and $a=A$ is multiplied by $1/R_j^2$.

#figure(table(
  columns: 5, align: right, inset: 6pt,
  table.header([$N$], [Sampled height in depths], [$A$], [$e(s)$], [$e(A)$]),
  [1024], [0.38782224], [1.427396229], [$1.264 times 10^(-2)$], [$6.45 times 10^(-6)$],
  [2048], [0.38794795], [1.427396222], [$1.265 times 10^(-2)$], [$approx 3 times 10^(-12)$],
  [4096], [0.38795857], [1.427396222], [$1.265 times 10^(-2)$], [$approx 1 times 10^(-12)$],
), caption: [Surface pressure tests for the periodic wave with $s=1.44$ and $b=0.25$ in binary64 arithmetic. The two smallest corrected defects are approximate values from this run and vary with solver tolerance and rounding. The sampled height still changes.]) <tab-flux>

For the last two grids, minimising the sum of squared errors in both dimensionless traces over $x/d_0>25$ with 18 harmonics gives $pi d_0/ell approx 4.792851$, $d_infinity/d_0 approx 1.028575$, $"Fr"_infinity approx 1.159497$ and $"Bo"_infinity approx 0.236302$. Starting at $30$ depths or retaining 22 harmonics at the original cutoff preserves the digits shown. These are finite-domain estimates. The field `flux_speed` of `invariants` reports $Q sqrt(g d_0)$ in physical units. For the periodic wave, `raw_bernoulli_residual` and `bernoulli_residual` report $e(s)$ and $e(A)$ respectively. For these ripples `bulk_fields` uses the translation speed $Q sqrt(g d_0)$, so in depth units $W=Q(1-1/z')$ and $p_d=(s-Q^2)/2+Q Re W-abs(W)^2/2$. The relative velocity is $-Q/z'$. For a localised wave $Q="Fr"$ and these formulas reduce to @eq-fields.

== Solving close to resonance <sec-lm>

A mode near @eq-radiation makes $s C(k)-1-b k^2$ small. Even when the nonlinear Jacobian is invertible, the first Newton correction along that direction can be too large. The damped least-squares method used for these waves by #cite(<Dutykh2016a>, supplement: [pp. 3–4, (3.4)–(3.7)]) limits this amplification.

Let $r$ be the vector of residuals on the even half-grid and $J$ the Jacobian of @eq-frechet. The direct fixed-speed calculation for $0<b<1/3$, $s>1$ uses the Euclidean merit function. Differentiating the regularised quadratic gives the Levenberg--Marquardt step
$ min_p (norm(r+J p)^2/2 + lambda norm(p)^2/2)
   quad ==> quad (J^T J+lambda I)p=-J^T r. $ <eq-lm>
For $lambda>0$ the quadratic form is $norm(J p)^2+lambda norm(p)^2>0$ for $p!=0$. In a singular direction of size $sigma$ the inverse factor becomes $sigma/(sigma^2+lambda) lt.eq.slant 1/(2 sqrt(lambda))$ by $(sigma-sqrt(lambda))^2 gt.eq.slant 0$.

In `solve_newton` the direct calculation starts at $lambda=0.05$. A finite trial that reduces $norm(r)^2$ divides $lambda$ by four with lower bound $10^(-14)$. A failed trial multiplies it by five up to $10^8$, with at most sixteen trials per step. Once $norm(r)_infinity<10^(-5)$ and $lambda lt.eq.slant 10^(-10)$, the method tries $J p=-r$ first and accepts a finite decrease in $norm(r)_infinity$. The matrix-free option uses a different step selection. These thresholds govern when to try a full step. Local quadratic convergence needs a regular root.

#proposition[Suppose $r(y_*)=0$ and on a convex neighbourhood $J$ has Lipschitz constant $K$ and $norm(J^(-1)) lt.eq.slant M$. Each exact full Newton step there satisfies $norm(y+p-y_*) lt.eq.slant M K norm(y-y_*)^2/2$.] <prop-local-newton>

#proof[
  The full step cancels the first-order part of the residual.

  *Step 1.* With $e=y-y_*$ integrate the derivative on the segment to obtain
  $ r(y)=integral_0^1 J(y_*+t e)e dif t, quad
    e+p=J(y)^(-1) integral_0^1 [J(y)-J(y_*+t e)]e dif t. $
  *Step 2.* The integrand has norm at most $K(1-t)norm(e)^2$. Multiplying by $M$ and integrating gives the claimed factor $M K/2$. Starting sufficiently close keeps the next error in the neighbourhood. A singular root or a damped step lies outside this argument.
]

== Checking a formula, a decimal and two published plots <sec-errata>

The dispersion relation identifies a misprint by taking a limit. The next comparison gives numerical evidence for a repeated block of digits. The last two distinguish what one can infer from plotted points and from a slope fitted over a finite interval.

=== The gravity tail has a quotient <sec-erratum-gravity>

In #cite(<Clamond2013>, supplement: [p. 36, (3.1b)]) the expression for squared speed contains the product $tan(kappa d) kappa d$ with dimensional $kappa$. Substitution of $b=0$ in @eq-tail and division by $cos(kappa d)$ on the first branch give
$ "Fr"^2=tan(kappa d)/(kappa d). $
The product tends to zero as $kappa d -> 0$, while the quotient tends to one, the long-wave limit. The quotient also appears in #cite(<Dutykh2013b>, supplement: [p. 90, (3.3)]).

=== A repeated block in the small crest <sec-erratum-crest>

Taking the decimal speed $"Fr"=1.066365888477383$ as exact, compare the high-precision crest on page 93 of @Dutykh2013b with the solution of @eq-babenko,
$ (a/d)_"printed" &= 0.13821893872457245734239592556073752, \
  (a/d)_"computed" &approx 0.1382189387245734239592556073767537. $
The printed decimal contains two consecutive copies of $2457$. Its discrepancy is $9.6662 times 10^(-16)$. Deleting one copy leaves $0.1382189387245734239592556073752$, within $1.56 times 10^(-30)$ of the computed value.

For a check independent of this edit, the gravity iteration @eq-petviashvili with $(L,N)=(128,4096)$ gives a crest within $1.35 times 10^(-43)$ of a separate Fourier calculation on $(160,8192)$ using residual mixing. The latter discards the highest cosine while the former retains it. Changing the mixed iteration from $(130,4096)$ to $(160,8192)$ changes the eight monitored quantities $a/d,M,Gamma,I,K,V_g,E,omega$ by less than $2.16 times 10^(-50)$ each. The pointwise Bernoulli defect on the final nodes is below $6.90 times 10^(-51)$. These numerical checks support a duplication in the printed value. They do not enclose the nonlinear solution or determine how the repetition arose.

=== The Bond number of the plotted depression <sec-erratum-profile>

The left panel of the third figure in #cite(<Dutykh2016a>, supplement: [p. 5]) is labelled $b=0.46$ at $abs("Fr")=0.6$. The fitted exponent $-1.414$ in the text agrees with that label by @tab-decay. The panel uses signed elevation on linear axes. Three marker centres agree much more closely with $b=0.40$. To compare in the right coordinate, read the marker centres against the ticks, solve each depression on $(L,N)=(65,4096)$ and invert @eq-xs at each observed $x$. The elevations in @tab-erratum-profile are in depth units. The calculation uses the unrounded marker positions.

#figure(table(
  columns: 4, align: right, inset: 6pt,
  table.header([Physical $x/d$], [Plotted], [Computed $b=0.40$], [Computed $b=0.46$]),
  [13.0694], [$-8.761 times 10^(-10)$], [$-8.753 times 10^(-10)$], [$-8.690 times 10^(-9)$],
  [14.4850], [$-9.217 times 10^(-11)$], [$-9.223 times 10^(-11)$], [$-1.174 times 10^(-9)$],
  [15.8526], [$-1.058 times 10^(-11)$], [$-1.049 times 10^(-11)$], [$-1.699 times 10^(-10)$],
), caption: [Three printed markers discriminate between the two profiles. The plotted precision is limited by the drawing. The discrepancies at $b=0.40$ are below one per cent, while the other curve differs by factors of about ten to sixteen.]) <tab-erratum-profile>

=== A fitted slope in an oscillating tail <sec-erratum-slope>

The left panel of the fifth figure in #cite(<Dutykh2016a>, supplement: [p. 7]) gives a fitted slope near $-1.767$ for $b=0.36$ and $abs("Fr")=0.7$. The two winding counts in @tab-decay exclude any leading real exponent there. The pair is $2.024828728170 ± 0.099183790423 i$. On a positive flank with nonzero leading coefficient write $h(x) approx A e^(-r x) cos(l x+phi)$. Away from its zeros the logarithmic slope of this term is
$ dif/(dif x) log abs(A e^(-r x) cos(l x+phi)) = -r-l tan(l x+phi). $
A straight-line fit over a finite interval depends on the phase. The envelope slope is $-r approx -2.02483$. After a quarter period $pi/(2l) approx 15.83723$ depths the exponential factor is already about $1.18 times 10^(-14)$. Successive zeros are half a period apart, $pi/l approx 31.67446$ depths. The phase fixes the first zero. The published fit can describe a short interval but cannot be used as an asymptotic monotone decay law.
