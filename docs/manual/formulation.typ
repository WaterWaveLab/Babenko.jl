// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
// The book and the web pages use the same hyphenated figure filenames.
#let plot(key, ..options) = drawing(key.replace(regex("^fig_"), "").replace("_", "-"), ..options)
#let drawing = plot

= A solitary wave from its speed <sec-formulation>

A gravity wave travelling at $1.25 sqrt(g d)$ in water of depth $d$ has a crest about $0.60003 d$ above still water on the lower branch. The long-wave estimate $a/d approx "Fr"^2-1$ gives only $0.5625 d$. How can we find the missing height and check the result without measuring the crest again? The entire flow can be recovered from one surface function. Its mass and energy give two independent ways to test the calculation.

== The surface as a streamline <sec-strip>

Let $x$ measure horizontal distance from the moving crest and let $y$ point upwards from still water. The proofs use $y$ for the height called $z$ in @fig-conformal-strip and the Julia interface, reserving $z$ for the complex map. A fluid of constant density $rho$ is inviscid, incompressible and irrotational. Its flat bed lies at $y=-d$, its free surface at $y=h(x)>-d$, and the air pressure is the pressure datum. Write $c$ for the signed dimensional wave speed, $g$ for the gravitational acceleration and $tau$ for the surface tension. Following the conventions of @Dutykh2013b and @Clamond2015a, put
$ "Fr" = c / sqrt(g d), quad "Bo" = tau / (rho g d^2), quad s = "Fr"^2, quad b = "Bo". $ <eq-wave-scales>
Use $d$, $sqrt(g d)$, $sqrt(d/g)$ and $rho g d$ as units of length, speed, time and pressure. In these units the laboratory velocity $(u,v)=nabla phi$ tends to zero at both ends of a localised wave. The potential satisfies
$ Delta phi = 0 quad (-1 < y < h), quad phi_y (x,-1)=0,
  quad v=(u-"Fr")h_x quad (y=h). $
The surface pressure is $-b cal(K)$, where $cal(K)=h_(x x)/(1+h_x^2)^(3/2)$ is negative at a rounded crest. In the moving frame Bernoulli's law reads
$ 1/2 ((u-"Fr")^2 + v^2) + h - b cal(K) = s/2 quad (y=h). $ <eq-physical-bernoulli>

Write $Z=x+i y$ and $F=phi+i psi$ for the laboratory complex potential evaluated at this moving position. The bed and surface are streamlines of $F-"Fr" Z$. Choose its imaginary part to vanish at the surface. Far from the wave the relative velocity is $-"Fr"$, so the streamfunction difference from surface to bed is $"Fr"$. For $"Fr" != 0$ set
$ zeta = alpha+i beta = Z-F(Z)/"Fr", quad Z=z(zeta), quad -1 lt.eq.slant beta lt.eq.slant 0. $
Assume a regular one-to-one map on the closed strip, with $z'$ bounded away from zero, $z'-1$ and its derivatives decaying exponentially at both ends. Take smooth, exponentially localised traces and variations throughout the integral arguments. The limiting crest and a permanent train of ripples require separate limits.

#context if query(selector(<fig-conformal-strip>).before(here())).len() == 0 [
#drawing("conformal-strip", caption: [This schematic shows the curved surface mapped to the straight line $beta=0$ and the bed to $beta=-1$ in depth units. A horizontal strip line follows one streamline in the wave frame. Concentrating points near $alpha=0$ resolves the crest without changing the depth.]) <fig-conformal-strip>
]

The two abscissae in @fig-conformal-strip play different roles. Write $xi=alpha$ on the top edge and define
$ z(xi) = x_s (xi)+i eta(xi), quad eta(xi)=h(x_s (xi)), quad x_s (0)=0. $
The harmonic function $y-beta$ vanishes at the bed. A top Fourier mode $hat(eta)(k)$ has interior amplitude $hat(eta)(k) sinh(abs(k)(beta+1))/sinh(abs(k))$, with limiting factor $beta+1$ at zero. Taking the top normal derivative and using $x_alpha=y_beta$ gives
$ D=partial_xi, quad X=D x_s =1+C eta, quad Y=D eta, quad R=abs(z')=sqrt(X^2+Y^2), $
$ C(k)=k coth k quad (k != 0), quad C(0)=1, quad cal(K)=(X D Y-Y D X)/R^3. $ <eq-c-symbol>
The graph assumption is $X>0$. The real even multiplier gives $integral f C g=integral g C f$ for real traces by Fourier transformation. Its zero mode gives $integral C f=integral f$. Unmarked integrals below run over the whole top edge with measure $dif xi$.

Differentiation of $F-"Fr" Z=-"Fr" zeta$ gives the relative complex velocity $u-i v-"Fr"=-"Fr"/z'$. Thus @eq-physical-bernoulli gives a pointwise test, independent of the integral tests below,
$ cal(P)=eta+s/2 (R^(-2)-1)-b (X D Y-Y D X)/R^3 = 0. $ <eq-bernoulli>

== Mass, impulse and energy <sec-invariants>

An elevation displaces more water than its area in the strip suggests. The extra area $J_0=integral eta C eta$ also determines the kinetic energy. The gravity integrals of #cite(<Dutykh2013b>, supplement: [pp. 88–89]) extend to a surface with tension by adding its excess length times $b$.

#theorem[For the regular localised flow above the excess mass, surface circulation, horizontal impulse and energies per unit span in scaled units are
$ M &= integral eta X = integral eta + J_0, & Gamma &= "Fr" integral eta, \
  I &= "Fr" M = Gamma + "Fr" J_0, & K &= s/2 J_0, \
  V_g &= 1/2 integral eta^2 X, & V_c &= b integral (R-X), \
  E &= K + V_g + V_c. $ <eq-integrals>
The orientation of the surface integral for $Gamma$ is from left to right.] <thm-invariants>

#proof[
  The area element and the speed each contain the stretching of the map. We first integrate along the boundary and then cancel those factors in the fluid.

  *Step 1.* The relations $dif x=X dif xi$ and $dif "length"=R dif xi$ give $M$ and $V_c$. Integrating the gravitational energy density from still water to the interface gives $integral_0^eta y dif y=eta^2/2$, including for a depression. The real surface potential is $"Fr"(x_s-xi)$. Its change is
  $ Gamma = integral (u X+v Y) = "Fr" integral (X-1) = "Fr" integral C eta = "Fr" integral eta. $

  *Step 2.* Put $r=z'-1$ and $w=y-beta$. The Cauchy--Riemann equations give $w_beta=Re r$, $w_alpha=Im r$. For every depth,
  $ partial_beta integral_(bb(R)) Re r dif alpha
    = -integral_(bb(R)) partial_alpha Im r dif alpha = 0. $
  Hence the depth integral of this horizontal integral is its top value $integral C eta$. Multiplying $Delta w=0$ by $w$ and integrating by parts over the strip $S$ gives
  $ integral_S abs(r)^2 dif alpha dif beta = integral_S abs(nabla w)^2 dif alpha dif beta
    = integral eta w_beta (xi,0) = J_0. $
  The bed trace vanishes and exponential decay removes the side terms.

  *Step 3.* The area Jacobian is $abs(z')^2$, and $u-i v="Fr" r/z'$. Multiplication gives
  $ u abs(z')^2 = "Fr" Re(r overline(1+r))="Fr"(Re r+abs(r)^2), quad
    (u^2+v^2)abs(z')^2=s abs(r)^2. $
  Integration yields $I="Fr"(integral eta + J_0)$ and $K=s J_0/2$. Adding the two potential energies completes the result.
]

To recover dimensional $M,Gamma,I$ multiply by $rho d^2$, $d sqrt(g d)$ and $rho d^2 sqrt(g d)$ respectively. Each energy carries the factor $rho g d^3$. In particular, the circulation has no density factor.

== From pressure to a single surface equation <sec-action>

The periodic deep-water equation of #cite(<Babenko1987a>, supplement: [Eq. (8)]) has a finite-depth solitary counterpart in @Clamond2013. The surface-tension terms below use the sign convention of #cite(<Clamond2015a>, supplement: [Eq. (2.22)]). To see why the equation is variational, consider the travelling form of the principle of @Luke1967. In our sign convention the bulk density after removing the still-water background contains $"Fr" u-(u^2+v^2)/2-y$. The potential jump at infinity can vary. Subtract its boundary work $"Fr" Gamma$ to hold the incident flow fixed. Indeed the flux of $"Fr" e_x-nabla phi$ through the two ends gives $"Fr" delta Gamma$ in unit depth. The constrained action therefore reduces to
$ cal(L) = "Fr"(I-Gamma)-K-V_g-V_c
          = s/2 integral eta C eta - 1/2 integral eta^2 X - b integral (R-X). $ <eq-action>

#theorem[For the regular graphs specified above, the Bernoulli condition @eq-bernoulli is equivalent to stationarity of @eq-action. The two residuals for gravity alone and for gravity with surface tension are
$ cal(B)(eta) &= s C eta-eta X-1/2 C(eta^2), \
  cal(B)_"CG" (eta) &= cal(B)(eta)+ b [C(1-X/R)+D(Y/R)] = 0. $ <eq-babenko>
In particular $cal(B)_"CG"$ is the variational derivative with respect to the elevation at fixed $xi$.] <thm-babenko>

#proof[
  First vary the surface as a trace, then express the same variation as the work of the surface pressure. This second calculation accounts for the change in the physical abscissa.

  *Step 1.* A vertical trace variation $v_1=delta eta$ gives $delta X=C v_1$, $delta Y=D v_1$ and $delta R=(X C v_1+Y D v_1)/R$. Symmetry of $C$ and integration by parts give
  $ delta K &= s/2 integral (v_1 C eta+eta C v_1) = s integral v_1 C eta, \
    delta V_g &= integral (eta X v_1+eta^2 C v_1/2)
               = integral v_1 (eta X+C(eta^2)/2), \
    delta V_c &= b integral [(X/R-1) C v_1 + (Y/R) D v_1] \
              &= -b integral v_1 [C(1-X/R)+D(Y/R)]. $
  Subtraction gives $delta cal(L)=integral v_1 cal(B)_"CG"$.

  *Step 2.* Write the top map variation as $delta z=chi+i v_1$, so $D chi=C v_1$. Its normal displacement times arc length is $n dif xi$ with $n=X v_1-Y chi$. Integration by parts gives
  $ integral n = integral X v_1 + integral eta C v_1 = integral (1+2 C eta) v_1. $
  The holomorphic quotient $T=delta z/z'$ is real on the bed and has top imaginary part $n/R^2$. The bounded horizontal displacement tends to constants $chi_±$ uniformly in depth, since its derivative decays. Integrate $partial_beta Im T=partial_alpha Re T$ across the strip to obtain
  $ integral n/R^2 = integral_(-1)^0 (chi_+ - chi_-) dif beta
    = integral D chi = integral v_1. $
  Subtracting the two integrals gives $delta K=-s/2 integral (R^(-2)-1)n$.

  *Step 3.* In physical coordinates $delta V_g=integral (eta X v_1 + eta^2 D chi/2)=integral eta n$. For the excess length, differentiation of the unit tangent gives
  $ D(X/R)=-Y cal(K), quad D(Y/R)=X cal(K). $
  The boundary terms from $X/R-1$ and $Y/R$ vanish, so
  $ delta V_c = -b integral [chi D(X/R)+v_1 D(Y/R)] = -b integral cal(K) n. $
  Thus $delta cal(L)=-integral cal(P) n$.

  *Step 4.* Any smooth compactly supported $n$ is attainable. Extend $n/R^2$ harmonically from the top with zero bed trace, take the harmonic conjugate as real part of $T$ and set $delta z=z' T$. The extension has decaying derivatives by the strip formula above, and $T$ tends to real constants. The product is real at the bed and has the required top normal component. The free real constant fixes the origin since $X(0)>0$. Hence vanishing work for every variation forces $cal(P)=0$ pointwise. The converse follows from the same work identity.
]

== Two tests of a localised wave <sec-virial>

The first test compares integrated physical quantities. The second asks what changes if we widen the profile while holding the bed fixed. They probe different errors since only the second differentiates the depth multiplier.

#theorem[Every regular exponentially localised solution of @eq-babenko satisfies the capillary extension of the gravity balance of #cite(<Starr1947>, supplement: [Eq. (67)]),
$ ("Fr"^2-1) M = 3 V_g + V_c. $ <eq-starr>
The equality in physical units is $(c^2-g d)M=3 V_g+V_c$.] <thm-virial>

#proof[
  Two pairings of the equation cancel a term that depends on the tangent angle. Put $A_0=integral eta$, $B_2=integral eta^2$, $B_3=integral eta^2 C eta$ and $U_0=integral (1-X/R)$.

  *Step 1.* Integration removes $D(Y/R)$ because $Y$ tends to zero at both ends. Each remaining multiplier has mean symbol one. Thus
  $ 0=s A_0-(A_0+J_0)-B_2/2+b U_0,
    quad (s-1)A_0=J_0+B_2/2-b U_0. $

  *Step 2.* Pair with $eta$. The gravity terms give $s J_0-B_2-B_3-B_3/2$. Moving $C$ onto $eta$ and $D$ onto $-eta$ makes the surface term $b$ times the integral of
  $ (X-1)(1-X/R)-Y^2/R = X-1-(X^2+Y^2)/R+X/R
    = -(R-X)-(1-X/R). $
  Consequently $s J_0=B_2+3B_3/2+V_c+b U_0$.

  *Step 3.* Add the two equalities and take $J_0$ to the left. The result is
  $ (s-1)(A_0+J_0) = 3/2 (B_2+B_3)+V_c = 3 V_g+V_c. $
  The scalings following @thm-invariants restore the physical units.
]

For a nontrivial graph $V_g>0$ and $V_c gt.eq.slant 0$. Thus the sign of $M$ determines which side of the long-wave speed the wave occupies. At $"Fr"=1.25$ a refined gravity solution gives $M approx 1.938859078365245$, $V_g approx 0.363536077193483$ and $E approx 0.792782049526973$. Multiplying $M$ by $0.5625/3$ recovers this $V_g$ from the displaced mass alone.

#theorem[Define $G$ by the symbol $G(k)=k^2/(sinh^2 k)$, $G(0)=1$, and put $H=G eta$. Under the hypotheses of @thm-virial the horizontal dilation satisfies
$ 0 = -s/2 integral eta H + 1/2 integral eta^2 (1+H)
        - b integral (1-X/R)(1+H). $ <eq-virial-scale>
] <thm-scaling>

#proof[
  The depth introduces a length that stays fixed during a horizontal dilation. We retain its effect before differentiating the surface energy.

  *Step 1.* For $lambda>0$ write $eta_lambda (xi)=eta(lambda xi)$ and change variables to $t=lambda xi$. Each integral acquires the factor $lambda^(-1)$. Inside it $Y$ becomes $lambda Y$ and $X$ becomes $X_lambda=1+C_lambda eta$ with symbol $C_lambda (k)=C(lambda k)$ by Fourier rescaling. A dot denotes a derivative at unity. Direct differentiation gives
  $ k C'(k)=k coth k-k^2/(sinh^2 k)=C(k)-G(k), quad
    dot(X)=X-1-H, quad dot(Y)=Y. $
  At zero the difference vanishes by continuity. Smooth exponential decay makes $xi D eta$ an admissible variation. The symbols and their first scale derivatives grow at most linearly in $abs(k)$ uniformly near unity. The transformed traces therefore converge differentiably in the square-integrable norm and uniformly by Fourier inversion. The lower bound on $R$ persists. Products of two square-integrable factors are integrable, including $R-X=Y^2/(R+X)$, which justifies differentiation.

  *Step 2.* Include the factor $lambda^(-1)$ when differentiating the three terms. The first two derivatives are
  $ dot(K) &= s/2 integral eta [dot(X)-(X-1)] = -s/2 integral eta H, \
    dot(V)_g &= 1/2 integral eta^2 (dot(X)-X) = -1/2 integral eta^2 (1+H). $
  For the last derivative the integrand after division by $b$ when $b>0$ is
  $ dot(R)-dot(X)-(R-X)
    &= (X/R-1)(X-1-H)+Y^2/R-R+X \
    &= (X^2+Y^2)/R-R+(1-X/R)(1+H) \
    &= (1-X/R)(1+H). $
  At $b=0$ this energy vanishes for every scale. Stationarity gives $0=dot(K)-dot(V)_g-dot(V)_c$, which proves the identity.
]

For a depression at $"Fr"=0.9$, $b=0.46$ the three contributions in @eq-virial-scale are approximately $-0.03718244859024$, $+0.04185371491311$ and $-0.00467126632287$. In a separate evaluation of @eq-starr the surface energy is $0.00466266829182$. Substitution of one capillary contribution for the other would leave a measurable discrepancy. Both tests require decay at infinity.

== Choosing a length and iterating at fixed speed <sec-petviashvili>

Near still water $X=1+C eta$ and $1-X/R=Y^2/(R(R+X))$ is quadratic. The linear operator in @eq-babenko has symbol $s C(k)-1-b k^2$. Seek a right tail $e^(-kappa xi)$ by setting $k=i kappa$. The harmonic vertical factor is proportional to $sin(kappa(beta+1))/kappa$. Its top value and derivative give the entire dispersion equation
$ f(kappa)=(1-b kappa^2) sin(kappa)/kappa-s cos(kappa)=0, quad f(0)=1-s. $ <eq-tail>
For a localised wave $x_s-xi$ tends to constants at the ends, so the exponential rate is the same in either horizontal coordinate. With $b=0$ and $s>1$ the leading root obeys $s=tan(kappa)/kappa$ in $(0,pi/2)$. At $"Fr"=1.25$ it is $1.0027121801075651$ to the digits shown. A half-length $L$ with $exp(-kappa L)$ below a desired tolerance is a starting estimate. Doubling the interval at fixed spacing tests the unknown prefactor.

The iteration of @Petviashvili1976 applies to the gravity equation of @Clamond2013. Here the quotient uses the original operators. Applying $C^(-1)$ first, as in #cite(<Dutykh2013b>, supplement: [Eq. (3.2)]), preserves the fixed points but changes the quotient away from them. Write
$ cal(A)=s C-1, quad cal(N)(eta)=eta C eta+1/2 C(eta^2). $
Start from $eta_0=(s-1) / (cosh^2 (kappa xi/2))$. With the real surface inner product, take
$ S_n = (chevron.l eta_n,cal(A) eta_n chevron.r)/(chevron.l eta_n,cal(N)(eta_n) chevron.r),
  quad hat(eta)_(n+1) (k)=S_n^2 (hat(cal(N)(eta_n))(k))/(s C(k)-1). $ <eq-petviashvili>
The denominator is positive since $k coth k gt.eq.slant 1$ and $s>1$. The quotient must be finite and positive. For a rescaled solution $t eta$ with $t>0$ it equals $t^2/t^3=1/t$. The square removes precisely the $t^2$ in the nonlinear term. This calculation controls the amplitude direction alone. A prescribed crest instead permits updating $s=1+3V_g/M$ before rescaling the new profile to the requested height. In either case test @eq-bernoulli as well as the change between iterates.

#drawing("solitary-convergence", caption: [Panel (a) shows $abs(x)/d lt.eq.slant 6$. At $epsilon=a/d=0.75$ the dotted KdV shape $epsilon / (cosh^2 ((x/d)sqrt(3 epsilon/(1+epsilon))/2))$ includes a finite-amplitude factor $1/(1+epsilon)$ in the squared inverse width. Panel (b) compares residuals at $"Fr"=1.25$. Petviashvili uses $N=4096$, $L approx 38.938$, $q=1$. Newton uses $N=512$, $L=36$, $q=0.5$ after 22 uniform Petviashvili warm-up steps to tolerance $10^(-2)$. Step zero is each solver’s input. The counts exclude the warm-up. Each Newton step includes a linear solve.]) <fig-solitary-convergence>

The long-wave profile of @Korteweg1895 fixes the leading width only. Both the exponent in @fig-solitary-convergence and the exact gravity exponent are asymptotic to $sqrt(3 epsilon)$. Likewise $2("Fr"-1)$ and $"Fr"^2-1$ agree to first order in height (#cite(<Longuet-Higgins1981a>, supplement: [p. 240])). At $"Fr"=1.25$ they give $0.5$ and $0.5625$, respectively. The latter falls short of the computed height by $6.25%$.

#block(breakable: false)[
== The ninth-order speed series <sec-fenton>

A useful low-amplitude check takes the crest as input. The series of #cite(<Fenton1972>, supplement: [pp. 262–263, (20b)]) is in $epsilon=a/d$. The expansion of #cite(<Pennell1984>, supplement: [pp. 437–439]) uses $sigma=sin^2 kappa$. Put $t=kappa^2$. The middle column of @tab-fenton expands $epsilon$ in $t$, and the last expands $"Fr"^2-1$ in $epsilon$. Eliminating $t$ symbolically avoids rounding intermediate coefficients.

#figure(table(
  columns: 3, align: (center, right, right),
  table.header([Order $j$], [Crest coefficient $e_j$], [Squared-speed coefficient $c_j$]),
  [1], [$1/3$], [$1$],
  [2], [$5/36$], [$-1/20$],
  [3], [$13/216$], [$-3/70$],
  [4], [$24719/907200$], [$-6/175$],
  [5], [$119107/9072000$], [$-2427/77000$],
  [6], [$13705213/1995840000$], [$-410307/14014000$],
  [7], [$1547823899/392302310400$], [$-18810339/700700000$],
  [8], [$3249910429319/1307674368000000$], [$-1802470521/59559500000$],
  [9], [$5466292128926759/3231967495680000000$], [$-3475072641657/158428270000000$],
), placement: none, caption: [These rational coefficients relate crest height, decay rate and speed through order nine. Both series start at first order.]) <tab-fenton>
]

#proposition[On the fundamental even gravity branch the formal expansion is
$ epsilon=sum_(j=1)^9 e_j t^j + O(t^10), quad "Fr"^2=1+sum_(j=1)^9 c_j epsilon^j + O(epsilon^10) $ <eq-fenton>
with the coefficients of @tab-fenton. The remainder symbols here indicate formal orders.] <prop-fenton>

#proof[
  A power of a squared hyperbolic secant differentiates twice into just two adjacent powers. This makes the coefficient calculation triangular.

  *Step 1.* Put $r=kappa xi$, $S=1/(cosh^2 (r/2))$, $partial=partial_r$. Then $partial S=-S tanh(r/2)$ and
  $ partial^2 S^m=m^2 S^m (1-S)-(m S^(m+1))/2
    = m^2 S^m-m(m+1/2)S^(m+1). $
  Write $P(t)=sum_(j gt.eq.slant 0) (-t)^j/(2j+1)!$ and $Q(t)=sum_(j gt.eq.slant 0) (-t)^j/(2j)!$. The dispersion relation and the Fourier symbol give
  $ s=P(t)/Q(t), quad C=Q(t partial^2)/P(t partial^2). $
  Both denominators have constant term one. In $eta=sum_(n gt.eq.slant 1) t^n p_n (S)$ take each $p_n$ of degree at most $n$ with zero constant. The order $t^2$ equation from @eq-babenko is
  $ (1-partial^2)p_1 / 3 -3 p_1^2 / 2 = 0. $
  For $p_1=A S$ this gives $A(1-3A)S^2/2=0$. The nonzero choice is $S/3$.

  *Step 2.* For $2 lt.eq.slant n lt.eq.slant 9$ let $r_j$ be the coefficient of $t^(n+1) S^j$ in the gravity residual with only $p_1,...,p_(n-1)$ present. The derivative rule bounds $j$ by $n+1$. The coefficient of $S$ vanishes because the linear multiplier on that power is $(P/Q)(Q/P)-1=0$, and products start at $S^2$. Adding $t^n p_n$ changes the residual at order $n+1$ by
  $ [(1-partial^2)/3-3p_1] p_n = [(1-partial^2)/3-S] p_n. $
  Write $p_n=sum_(m=1)^n a_m S^m$ and $a_(n+1)=0$. Setting the coefficient of $S^(m+1)$ to zero gives, in descending order,
  $ a_m = (-r_(m+1)-(1-(m+1)^2)a_(m+1)/3)/(m(2m+1)/6-1). $
  The denominator changes sign between one and two and increases thereafter. This determines every term without a fit.

  *Step 3.* At the crest $S=1$, so $e_n=p_n (1)=sum_m a_m$. For instance the first correction has $p_2=-S/6+11 S^2/36$, giving $e_2=5/36$. With $E(t)=sum_(n=1)^9 e_n t^n$, ordinary division by the leading coefficient of each power gives
  $ c_j = 3^j [t^j] (P(t)/Q(t)-1-sum_(l=1)^(j-1) c_l E(t)^l). $
  Here $[t^j]$ extracts one coefficient. Thus $c_1=1$, $c_2=9(2/15-5/36)=-1/20$. Applying the displayed recursion through $t^10$ in the residual and $t^9$ in the speed gives @tab-fenton. Substituting $sigma=t P(t)^2$ and expanding the same crest in $sigma$ reproduces all nine printed crest coefficients of Pennell and Su to their stated precision.
]

For example, `fenton_froude` takes the positive square root of the truncated polynomial. At $epsilon=0.1382189387245723$ it gives $1.06636588853289055$ to the digits shown. The formal derivation supplies no error bound near the limiting crest.

#block(breakable: false)[
== Notation and physical units <sec-wave-notation>

The table gives physical units for dimensional outputs. In the proofs $y$ denotes the vertical coordinate listed as $z$ and $v$ the vertical velocity listed as $w$. We reserve $z$ for the complex map, $z'$ for its derivative and $X$ for the horizontal tangent listed as $A$. This leaves $A$ available for the inverse of $C$ in the next chapter.

#notation()
]
