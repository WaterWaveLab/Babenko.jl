// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#import "formulation.typ": plot as drawing

= Beneath a passing crest <sec-kinematics>

A sensor fixed below a crest measures the velocity of water passing it. A particle initially at the sensor moves with that water and ends up somewhere else. The same conformal map answers both questions. Its first derivative sets the velocity and the time a particle spends under the wave. Its second derivative sets the acceleration.

== Continuing the surface to the bed <sec-holomorphic>

For the moment give both planes the same dimensional length unit, with $-d lt.eq.slant beta lt.eq.slant 0$ and $zeta=alpha+i beta$. Take an even surface in the strip with mean $eta_0$ and cosine amplitudes $eta_k$ labelled by their positive wavenumbers. The harmonic extension in @sec-strip gives the vertical displacement, and the Cauchy--Riemann equations give the horizontal one. For a single cosine the two components are
$ x-alpha=eta_k (cosh(k(beta+d)))/(sinh(k d)) sin(k alpha), quad
  y-beta=eta_k (sinh(k(beta+d)))/(sinh(k d)) cos(k alpha). $
Evaluating numerator and denominator separately can overflow even when their ratio is one. Multiply both by $2 e^(-k d)$ and define
$ p=e^(k beta), quad m=e^(-k(beta+2d)), quad D_k=-"expm1"(-2 k d), $
$ A_k=p e^(-i k alpha), quad B_k=m e^(i k alpha), quad b_k=eta_k/D_k. $
The two ratios are $(p+m)/D_k$ and $(p-m)/D_k$. Both real exponents are nonpositive throughout the strip. Very near the bed one may also write $p-m=-p "expm1"(-2k(beta+d))$.

#proposition[For a finite cosine expansion, or for $sum_(k>0) (1+k^2)abs(eta_k)<infinity$ on a fixed period, the holomorphic extension and its derivatives are
$ z &= zeta + (eta_0/d)(zeta+i d) + i sum_(k>0)b_k (A_k-B_k), \
  z' &= 1+eta_0/d + sum_(k>0) k b_k (A_k+B_k), \
  z'' &= -i sum_(k>0) k^2 b_k (A_k-B_k). $ <eq-strip-map>
The map has the prescribed surface ordinate and a flat bed.] <prop-strip-map>

#proof[
  We check analyticity before taking boundary values.

  *Step 1.* The factors are $A_k=exp(-i k zeta)$ and $B_k=exp(-2k d+i k zeta)$. Their derivatives are $-i k A_k$ and $i k B_k$. The smallest positive wavenumber bounds $D_k$ away from zero. The assumed sum bounds the series and its first two derivatives uniformly up to both edges. Termwise differentiation gives @eq-strip-map and hence $x_alpha=y_beta$, $x_beta=-y_alpha$.

  *Step 2.* The imaginary part of $i(A_k-B_k)$ is $(p-m) cos(k alpha)$. On the bed $p=m$ and the affine correction is real. At the surface $p-m=D_k$, and the mean term adds $eta_0$. The real part of the oscillation vanishes at $alpha=0$. This proves the boundary values and the anchoring of @eq-xs.
]

The function `conformal_map` uses depth units, so $d=1$ in @eq-strip-map from here on. Its arguments are strip coordinates. For a sensor, `bulk_fields` accepts physical coordinates relative to the crest and divides both by $d$. It inverts the map by correcting $zeta$ by $-(z(zeta)-Z)/z'(zeta)$, damping the step to stay in the strip. Check the physical residual $abs(z(zeta)-Z)$ and the resolved Fourier tail when working near a boundary. Bounded exponentials protect the evaluation of a given series. They cannot supply modes missing from the surface data.

=== The Möbius disk and the smooth bed term <sec-disk-map>

The narrowest part of a steep crest is resolved in the angle $u$ of @eq-mobius. Continuing that interpolant directly avoids a second sampling of its high frequencies. Write $g(u)=sum_(j=0)^n c_j cos(j u)$ for the angular interpolant of $eta$ and $P(w)=sum_(j=0)^n c_j w^j$. Use $a_0$ from @eq-mobius, $lambda=pi/L$, $k_m=m lambda$ and
$ t=e^(-i lambda zeta), quad V=B^(-1)(t)=(t-a_0)/(1-a_0 t). $
Let $eta_0,eta_m$ be the mean and positive cosine amplitudes in $xi$ of this same interpolant, as in @sec-reconstruction. In general $eta_0 != c_0$.

#theorem[The exact strip extension of this angular polynomial in depth units is
$ z(zeta)=(1+eta_0)zeta+i P(V)+H(zeta), quad
 H(zeta)=sum_(m=1)^infinity (2 eta_m sin(k_m zeta))/("expm1"(2 k_m)). $ <eq-disk-map>
Keeping any finite number of bed terms leaves the surface ordinate unchanged. In particular $Im z(0)=P(1)=g(0)$ for every $0<q lt.eq.slant 1$.] <thm-disk-map>

#proof[
  The modulus $abs(t)=e^(lambda beta)$ is at most one. The inverse of the disk map in @thm-mobius sends this disk into itself and gives $V=e^(-i u)$ on its boundary. The Taylor series of $P(B^(-1)(t))$ about zero has real coefficients and radius greater than one. Its real part on the circle is $g(u)$. Uniqueness of the cosine coefficients therefore gives
  $ P(V)=eta_0+sum_(m=1)^infinity eta_m e^(-i k_m zeta). $
  In particular $eta_0=P(-a_0)$. Subtracting the corresponding deep-water mode from @eq-strip-map gives
  $ i (e^(-i k zeta)-e^(-2k+i k zeta))/(1-e^(-2k))-i e^(-i k zeta)
     = (2 sin(k zeta))/("expm1"(2 k)). $
  Combining the constant and affine terms now yields @eq-disk-map. The series for $H$ and its first two derivatives converge uniformly on the strip since the numerator grows at most as $e^(k_m)$ times a polynomial in $k_m$. Every term is real for real $zeta$ and vanishes at zero. This proves the crest identity even with a truncated correction.
]

To recover the derivatives in @eq-velocity, differentiate the polynomial and the bed sum separately. With $D=1-a_0 t$ one obtains
$ V' &= frac(-i lambda t (1-a_0^2),D^2), quad
  V'' = frac(-lambda^2 t (1-a_0^2)(1+a_0 t),D^3), \
  z' &= 1+eta_0+i P'(V)V'+H', \
  z'' &= i(P''(V)(V')^2+P'(V)V'')+H''. $
In the clustered calculation the mean comes from $P(-a_0)$ and quadrature supplies the bed coefficients. The bulk cutoff is the larger of the surface bed count in @sec-bed-accuracy and $ceil(L ceil(6-ln epsilon_"mach")/pi)$. The extra modes account for the slower decay $e^(-k)$ at the bed. The highest angular cosine contributes to the crest even though its sampled first derivative vanishes. At $omega=0.996$, $N=4096$, $L=40$, $q=0.004$ the mapped crest reproduces the stored $0.831147472387$ to machine precision. This is an interpolation check. It leaves the resolution of the original wave and the truncation and quadrature of the bed correction to be checked separately.

== Velocity, pressure and acceleration <sec-bulk>

Use the convention $W=u-i v$ for laboratory velocity. Choose $F(-i)=0$ at the bed below a symmetric crest. From @sec-strip,
$ F(Z)="Fr"(Z-zeta), quad W=F'(Z)="Fr"(1-1/z'), quad
  W_Z=("Fr" z'')/(z')^3. $ <eq-velocity>
The last equality uses $dif zeta/dif Z=1/z'$. The complex position in wave coordinates has material derivative $overline(W)-"Fr"$. Differentiation along that path and expansion of Bernoulli's equation in the fluid give
$ a_x-i a_y &=(overline(W)-"Fr") W_Z, \
  p_d=p+y &=(s-abs(W-"Fr")^2)/2="Fr" Re W-abs(W)^2/2. $ <eq-fields>
Here the Bernoulli constant $s$ is fixed by still water at infinity. The output `pressure` is $rho g d p_d$ and `total_pressure` is $rho g d (p_d-y)$ relative to air. For a gravity wave at the surface the latter vanishes, while $p_d=eta$. Surface tension changes the boundary value to $p=-b cal(K)$. Multiply the velocity by $sqrt(g d)$, acceleration by $g$, and both parts of $F$ by $d sqrt(g d)$.

#drawing("subsurface-kinematics", caption: [At $"Fr"=1.25$, panel (a) shows the laboratory speed $abs((u,w))/c$ in the window $abs(x)/d lt.eq.slant 4.2$, with six moving-frame streamlines from $beta=-1$ to $0$. The field samples a $91 times 41$ grid over $abs(x)/d lt.eq.slant 4.5$ up to $10^(-6)d$ below the surface. Panel (b) compares velocity vectors with the strip result on the same uniform $N=4096$, $L approx 38.93805$ wave. The 36 offsets are vertical distances below its computed crest, from $10^(-12)d$ to about $0.631d$. The error display has a floor of $10^(-16)$.]) <fig-subsurface-kinematics>

== A second route through the surface <sec-cauchy>

The interior comparison in @fig-subsurface-kinematics uses the reflection of #cite(<Dutykh2013b>, supplement: [pp. 89–90, (2.9) and the following integrals]). Let $S=z(alpha)$ on the surface, $S^*=overline(S)-2i$ on its mirror in the bed and $U=S'-1$. With $Z$ strictly inside the reflected fluid, the identities are
$ W(Z) &= (i "Fr")/(2 pi) integral_(bb(R)) [(U)/(S-Z)-(overline(U))/(S^*-Z)] dif alpha, \
  W_Z (Z) &= (i "Fr")/(2 pi) integral_(bb(R)) [(U)/(S-Z)^2-(overline(U))/(S^*-Z)^2] dif alpha. $ <eq-cauchy>
The bed has zero normal velocity. Thus $W$ is real there and extends across it by complex conjugation. Traversing the top from left to right makes the contour clockwise. The mirror goes from right to left, giving the minus sign. The two end integrals vanish in the infinite-length limit by decay. Finally $W(S) S'="Fr"(S'-1)$, giving the first formula by Cauchy's integral. The interior distance from the contour is positive, so differentiation under the integral gives the second.

Integrating the first formula from $-i$ to $Z$ gives
$ F(Z)=(i "Fr")/(2 pi) integral_(bb(R))
  [U log((S+i)/(S-Z))-overline(U) log((S^*+i)/(S^*-Z))] dif alpha. $ <eq-cauchy-potential>
Each logarithm starts at zero and continues along the integration path. The reflected formula also works on the bed, an interior line of the extended domain. A point on the free surface itself calls for the strip limit.

== What barycentric division cancels <sec-barycentric>

As a target approaches a surface node, the same large term appears in the quadratures for the velocity and for a constant. Dividing the two removes the common pole. A separate issue arises when the two vertical sides of a finite contour are left out. A Gaussian makes their contribution small near the crest. We can measure the two effects separately.

#theorem[Take a simple clockwise contour consisting of a finite surface and its reflection, together denoted by $T$, and two vertical ends $E$ at $Re w=±B$. Suppose $W$ is holomorphic inside and smooth up to the contour. For $Z$ inside, define $psi_G (w)=exp(-gamma w^2)$, $gamma>0$, $K_Z (w)=psi_G (w)/(w-Z)$ and
$ D_N=Q_T (K_Z), quad W_N=(Q_T (W K_Z))/D_N, quad
  g_Z (w)=psi_G (w) (W(w)-W(Z))/(w-Z). $
Here $Q_T$ is a common linear quadrature for $integral_T (dot) dif w$, with $D_N != 0$. Then
$ W_N-W(Z) = ((Q_T-integral_T)g_Z - integral_E g_Z (w) dif w)/D_N. $ <eq-barycentric>
The integrand extends to $g_Z (Z)=psi_G (Z) W_Z (Z)$. If $abs(Im w) lt.eq.slant H$ on $E$ and $abs(Re Z)<B$, the omitted integral satisfies
$ abs(integral_E g_Z (w) dif w) lt.eq.slant
   ("length"(E) max_(w in E) abs(W(w)-W(Z)))/(B-abs(Re Z)) e^(-gamma(B^2-H^2)). $ <eq-ends>
] <thm-barycentric>

#proof[
  First close the contour exactly, then subtract the target value before assessing the quadrature.

  *Step 1.* The Gaussian is entire and never zero. The clockwise Cauchy integrals of $W K_Z$ and $K_Z$ are $-2 pi i psi_G (Z) W(Z)$ and $-2 pi i psi_G (Z)$. Their ratio is exactly $W(Z)$. Their difference after multiplying the denominator by $W(Z)$ is zero. Taylor expansion gives
  $ W(w)-W(Z)=(w-Z) W_Z (Z)+O(abs(w-Z)^2). $
  Thus the pole in $g_Z$ is removable and $integral_T g_Z dif w=-integral_E g_Z dif w$.

  *Step 2.* Linearity gives $D_N (W_N-W(Z))=Q_T (g_Z)$. Add and subtract the exact integral over $T$ to get @eq-barycentric. If $Z$ approaches a single node with nonzero quadrature weight, multiply numerator and denominator by that node's difference from $Z$. Every other term vanishes in the limit and the ratio tends to the sampled velocity. Direct division at the node would be undefined.

  *Step 3.* On either end $abs(w-Z) gt.eq.slant B-abs(Re Z)$ and
  $ abs(psi_G (w))=exp(-gamma(B^2-(Im w)^2)) lt.eq.slant exp(-gamma(B^2-H^2)). $
  Integrating the uniform bound proves @eq-ends. The velocity bound also contains $1/abs(D_N)$, so a small denominator requires attention.
]

#remark[The finite ends can contribute even for an entire velocity, real on the bed, that decays at both horizontal infinities. Exact cancellation holds for the closed contour. The open pair of arcs has the remainder in @eq-barycentric.] <rem-end-caps>

#proof[
  A rectangular contour suffices to test the quadrature identity.

  *Step 1.* Take $-2 lt.eq.slant Im w lt.eq.slant 0$, $B=1000$, $gamma=42/B^2$, $Z=-i$ and $W(w)=(w+i)^2 exp(-gamma(w+i)^2)$. This field obeys bed reflection and $W(Z)=0$. Hence
  $ g_Z (w)=(w+i)exp(-gamma(w^2+(w+i)^2)). $
  On $w=±B+i y$ the exponent has real part $-84+gamma(y^2+(y+1)^2)$ and imaginary part $∓ t$ with $t=2 gamma B(2y+1)$.

  *Step 2.* The left side goes up and the right side goes down. Subtraction gives
  $ integral_E g_Z dif w=-2 i e^(-84) integral_(-2)^0
      e^(gamma(y^2+(y+1)^2)) [B cos t+(y+1) sin t] dif y. $
  Since $abs(t) lt.eq.slant 252/B<pi/3$, the bracket exceeds $B/2-1>0$. The denominator integral on the two arcs differs from $-2 pi i psi_G (Z)$ by at most $4 exp(-gamma(B^2-4))/B$ by the same end estimate for $K_Z$. Thus even exact arc integration gives a nonzero error. This example tests the analytic representation alone, without imposing a surface pressure law.
]

=== Potential and velocity derivative <sec-cauchy-fields>

A small velocity error alone gives little information about acceleration. The uncorrected formula for $W'(Z)$ in @eq-cauchy contains a double pole. Instead, apply @thm-barycentric separately to the holomorphic fields $W$, $W'$ and $F$. This uses only simple poles and requires the surface second derivative.

Write $Q="Fr"$ for the localised wave. For the periodic calculation in @sec-recalibration use the signed flux factor $Q$ there. On the top arc put $S=z(alpha)$, $S'=X+i Y$ and $S''=D X+i D Y$. The three boundary data, multiplied by the complex tangent, are
$ W(S) S' = Q(S'-1), quad W'(S) S' = frac(Q S'',(S')^2), quad F(S) S' = Q(S-alpha) S'. $ <eq-bary-data>
For a localised wave the first and last identities follow from @eq-velocity. Differentiating $W(S)=Q(1-1/S')$ with respect to $alpha$ gives the middle one. On the reflected arc use the conjugates of these products, since all three fields are real on the bed with the chosen potential datum.

For any one of the three products $U$, define the oriented sum with surface quadrature weights $w_j$ by
$ cal(L)_Z (U)=sum_j w_j [frac(psi_G (S_j) U_j,S_j-Z)
               - frac(psi_G (S_j^*) overline(U_j),S_j^*-Z)]. $
With $D_N=cal(L)_Z (S')$ the stabilised evaluations are
$ W(Z) &approx frac(cal(L)_Z (Q(S'-1)),D_N), quad
  F(Z) approx frac(cal(L)_Z (Q(S-alpha) S'),D_N), \
  W'(Z) &approx frac(cal(L)_Z (Q S''/(S')^2),D_N). $ <eq-bary-fields>
Each quotient has its own removable-pole error formula @eq-barycentric. In particular, the second quotient interpolates the boundary derivative directly. The accuracy of $D X$ and $D Y$ matters even for a perfectly resolved velocity trace.

The Gaussian uses $B=x_s (L)$ and $gamma=42/B^2$ in depth units. The factor $e^(-42) approx 5.75 times 10^(-19)$ reduces the end contribution near the crest. The code falls back to the ordinary formulas for $abs(D_N) lt.eq.slant 10^(-12)$. Within $64 epsilon_"mach" max(1,abs(h))$ of the surface in depth units all three methods use the strip boundary value. A comparison at $10^(-14)d$ below the crest in binary64 therefore tests that common boundary rule.

At exactly $10^(-10)d$ below the computed crest of @fig-subsurface-kinematics the plain and barycentric velocity differences are #number("plainCauchyCrestErr") and #number("baryCrestErr") in units of $sqrt(g d)$. In a separate binary64 check at this offset on $N=4096$, $q=1$, $L approx 38.93805$, the barycentric acceleration and complex potential differed from the strip values by about $4 times 10^(-12)$ and less than $10^(-13)$ in their respective units. With $N=2048$ at the same $L$ and offset the plain velocity error was about $8.14 times 10^7$, while the barycentric difference was below $10^(-13)$. These comparisons use a shared surface on each grid. Refining that surface tests a different error.

== The net displacement after one passage <sec-drift>

The streamfunction in the moving frame is $-"Fr" beta$. Thus a horizontal line in the strip is a streamline, whereas a particle path in the laboratory also includes the advance of the crest. The displacement considered by #cite(<Fenton1972>, supplement: [pp. 266–267, (21)–(22)]) has a particularly simple expression in the strip.

#theorem[Assume the regular localised map of @sec-strip with $"Fr">0$. A particle with undisturbed ordinate $d beta_0$, $-1 lt.eq.slant beta_0 lt.eq.slant 0$, returns to that ordinate after the passage. Its dimensional Stokes displacement is
$ Delta x_S (beta_0)=d integral_(-infinity)^infinity
   (abs(z'(alpha+i beta_0))^2-x_alpha (alpha,beta_0)) dif alpha. $ <eq-drift>
A left-moving wave of the same shape gives the opposite signed displacement.] <thm-stokes-drift>

#proof[
  Replace the travel time by distance along a straight line in the strip.

  *Step 1.* In dimensionless time the moving complex position satisfies
  $ z' dot(zeta)=overline(W)-"Fr"=-"Fr"/overline(z'), quad
    dot(zeta)=-"Fr"/abs(z')^2. $
  The right side is real, so $beta=beta_0$ throughout. The regularity and far-field limit bound $abs(z')$ above and below by positive constants. Consequently $alpha$ decreases from $+infinity$ to $-infinity$ as time increases. At either end $y-beta_0$ tends to zero.

  *Step 2.* The dimensionless laboratory abscissa is $x(alpha,beta_0)+"Fr" t$. Its time derivative is $x_alpha dot(alpha)+"Fr"$. On a finite part of the path,
  $ integral_(t_1)^(t_2) (x_alpha dot(alpha)+"Fr") dif t
     = integral_(alpha_1)^(alpha_2) (x_alpha+"Fr"/dot(alpha)) dif alpha
     = integral_(alpha_2)^(alpha_1) (abs(z')^2-x_alpha) dif alpha. $
  The integrand equals $Re(z'-1)+abs(z'-1)^2$, absolutely integrable by exponential decay, including on both edges. Taking the limits and multiplying by $d$ proves @eq-drift. For $"Fr"<0$ the direction of traversal reverses.
]

#drawing("stokes-drift", placement: none, caption: [Panel (a) shows five laboratory paths at $"Fr"=1.25$, sampled every fourth step of 600 steps from $t=-18$ to $18$. Circles and squares mark the endpoints. Panel (b) compares the full passage integral at 21 levels with 500 Runge--Kutta steps from $t=-20$ to $20$. The four lower markers track both laboratory coordinates. The surface diamond tracks horizontal motion along the known moving surface using the surface velocity.]) <fig-stokes-drift>

For the $N=4096$ uniform gravity wave in @fig-subsurface-kinematics, the three values of $Delta x_S/d$ at the bed, halfway up the undisturbed column and at the surface are approximately $1.79043827$, $1.87420331$ and $2.41549393$. A check on @fig-stokes-drift is to integrate the laboratory velocities at the moving abscissa $x_"lab"-"Fr" t$ and compare endpoints. The calculation on a finite interval omits the two remote tails. With permanent ripples a whole-passage integral generally diverges and a displacement per period is a different observable.
