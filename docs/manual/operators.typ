// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#import "formulation.typ": plot as drawing

= Resolving the crest in finite depth <sec-operators>

A steep wave has two very different length scales. The broad tail sets the length of the interval, while a small neighbourhood of the crest sets the required spacing. A change of angle lets us choose these scales separately. The difficulty is that Fourier waves in the new angle cease to be Fourier waves in the strip. We shall change variables exactly in the part of $C$ that grows with frequency, and integrate the smooth bed correction in its original coordinate.

== The circle map and the missing constant <sec-mobius>

Take a smooth $2L$-periodic trace in $xi$, write $theta=pi xi/L$ and distribute nodes uniformly in a new angle $u$. Here $u$ is an angle, independent of the fluid velocity. The map of @Lushnikov2017 with the crest at the origin is
$ tan(theta/2)=q tan(u/2), quad a_0=(1-q)/(1+q), quad 0<q lt.eq.slant 1. $ <eq-mobius>
Choose the increasing continuous branch from $-pi$ to $pi$. Write $J=theta'(u)$, $ell=xi'(u)=L J/pi$ and $chevron.l h chevron.r_u=(2pi)^(-1) integral_(-pi)^pi h dif u$. Our periodic Hilbert transform has symbol $-i "sign"(m)$ on $exp(i m theta)$ and zero mean. Thus $H_xi cos(m theta)=sin(m theta)$ for $m>0$.

#theorem[For $g=f compose xi$ and $h=g'/ell$ the finite-depth operator of @eq-c-symbol satisfies
$ (C f) compose xi &= H_u h - chevron.l J H_u h chevron.r_u + (R_"bed" f) compose xi \
                  &= ell^(-1) abs(D_u) g + (R_"bed" f) compose xi. $ <eq-split>
The symbol of $abs(D_u)$ is $abs(m)$. The bed multiplier is
$ sigma_"bed" (k)=(2 abs(k))/("expm1"(2 abs(k))) quad (k!=0), quad sigma_"bed" (0)=1. $ <eq-bed>
] <thm-mobius>

#proof[
  The map preserves the signs of all nonconstant Fourier modes of a one-sided series. We use this fact twice, first to determine an additive constant, then to remove it by differentiation.

  *Step 1.* For $w=e^(i u)$ the half-angle formula yields
  $ e^(i theta)=(1+i q tan(u/2))/(1-i q tan(u/2))
    = ((1+q)w+1-q)/((1-q)w+1+q)=(w+a_0)/(1+a_0 w)=:B(w). $
  The identity
  $ abs(1+a_0 w)^2-abs(w+a_0)^2=(1-a_0^2)(1-abs(w)^2) $
  shows that $B$ maps the open disk into itself and the circle to the circle. Its inverse replaces $a_0$ by $-a_0$, and both denominators stay nonzero on the closed disk since $0 lt.eq.slant a_0<1$. Differentiation on the circle gives
  $ J = (w B'(w))/(B(w)) = (1-a_0^2)/(1+2 a_0 cos u+a_0^2)
    = q/(cos^2 (u/2)+q^2 sin^2 (u/2)). $
  Thus $J(0)=q$, $J(pi)=1/q$ and $chevron.l J chevron.r_u=1$ by the total angle change.

  *Step 2.* For $m>0$, the Taylor series of $B(w)^m$ has only nonnegative powers. On the circle $B(w)^(-m)=overline(B(w)^m)$ has only nonpositive powers. Applying $H_u$ after substitution therefore agrees with applying $H_xi$ before substitution in every nonzero angular mode. Smoothness gives absolute convergence of the original Fourier series and passage to the limit in the square-integrable norm, since the change of angle has bounded positive derivative. For any such trace $p$ there is a constant $c_0$ with
  $ (H_xi p) compose xi = H_u (p compose xi)+c_0. $
  Changing variables in the zero strip mean fixes it,
  $ 0=(1/(2L)) integral_(-L)^L H_xi p dif xi
    =chevron.l J H_u (p compose xi) chevron.r_u + c_0. $
  Taking $p=D f$ gives the subtraction in @eq-split. Taking $p=f$ and differentiating instead gives
  $ (H_xi D f) compose xi = ell^(-1) partial_u H_u g
    = ell^(-1) abs(D_u)g, $
  since $D$ commutes with the original Fourier multiplier.

  *Step 3.* The product of the strip symbols is $(-i "sign"(k)) i k=abs(k)$. For $k!=0$,
  $ k coth k - abs(k) = abs(k) ((e^(2 abs(k))+1)/(e^(2 abs(k))-1)-1)
    = (2 abs(k))/(e^(2 abs(k))-1). $
  The limit at zero equals one. Adding this remainder proves both forms of @eq-split.
]

In dimensional coordinates replace the denominator in @eq-bed by $"expm1"(2 abs(k)d)$ and the mean symbol by $1/d$. For large arguments it is safer to use $2 abs(k)e^(-2 abs(k)d)/(1-e^(-2 abs(k)d))$. A useful check on the constant is $p=sin theta$. Since the real part of $B(0)$ is $a_0$, the angular mean of $cos theta(u)$ equals $a_0$. Thus
$ H_u (sin theta(u))=-cos theta(u)+a_0, quad
  chevron.l J H_u (sin theta(u)) chevron.r_u=a_0. $
The subtraction restores $-cos theta(u)$. At $q=0.05$ the spurious constant would be $19/21$.

== Returning to physical distance <sec-reconstruction>

Suppose $eta=eta_0+sum_(m gt.eq.slant 1) eta_m cos(k_m xi)$ with $k_m=m pi/L$. These are cosine amplitudes, with $eta_0=(2L)^(-1) integral_(-L)^L eta dif xi$ and $eta_m=L^(-1) integral_(-L)^L eta cos(k_m xi) dif xi$ for $m>0$. Put $g=eta compose xi$. The anchored horizontal displacement is
$ x_s (xi(u))-xi(u)
  &= (H_u g)(u)-(H_u g)(0)+eta_0 xi(u) \
  &quad + sum_(m gt.eq.slant 1) (sigma_"bed" (k_m))/(k_m) eta_m sin(m theta(u)). $ <eq-xs>

Indeed the constant between the two transforms in @thm-mobius cancels on subtracting the value at the origin. Differentiation in $xi$ gives the deep-water multiplier, the mean and each remaining bed cosine in turn. Hence $D x_s=1+C eta$ and $x_s (0)=0$. The span is $2L(1+eta_0)$ since the oscillating primitive is periodic. Losing the mean shifts both ends of every physical profile. For a graph, solve $x_s (xi)=x$ before comparing elevations at a given $x$.

For strongly clustered data it is useful to perform the inversion entirely in the angle. Interpolate $eta$ by a cosine series in $u$. From $x_s$ subtract $(1+eta_0)xi$ and interpolate the remaining odd periodic part by a sine series in $u$. Restore the linear term using @eq-mobius and solve for each target $x$ on the increasing graph. The routine `sample_uniform` brackets the angle between neighbouring nodes and safeguards its Newton steps by bisection. Evaluate both interpolants at that same angle. Check monotonicity and repeat on a finer grid before transferring the wave.

For a numerical test, take the crest parameter of @Longuet-Higgins1974 used in #cite(<Tanaka1986>, supplement: [p. 652, Table II]). The speed relative to the crest in units of the wave speed is $1/R(0)$, so $omega=1-"Fr"^2/R(0)^2$. Set $omega=0.996$, $L=40$ and $q=0.004$ in `solitary_wave` with a tolerance of $5 times 10^(-12)$. Angular interpolation gives $eta approx 0.112821$ at $x=2.30$. The profiles with $N=3072$ and $4096$ agree within $5.5 times 10^(-9)$ over $x=0,0.05,...,8$.

Projecting all the way to the crest frequencies on a uniform $xi$ grid can alias the sparsely sampled far field. For interior points, @thm-disk-map continues the angular polynomial directly through the inverse disk map and adds the smooth bed correction. On the top edge that correction is real. Consequently the crest ordinate is the sum of the original angular coefficients, including the highest cosine. No change of grid aliases that value, even at $q=0.004$. Check the boundary separately by passing the stored abscissae to `sample_uniform` and comparing the returned heights with the original trace.

== The discrete operator and its inverse <sec-woodbury>

Use even $N$ and let $n=N/2$. Retain $u_j=2 pi j/N$ for $0 lt.eq.slant j lt.eq.slant n$. Define $Delta u=2 pi/N$ and $t_j=Delta u$ at the two ends, $t_j=2 Delta u$ inside. An even integral over the full period has weights $w_j=t_j ell_j$. Put $W="diag"(w)$, $Lambda="diag"(ell)$ and denote the constant vector by $bold(1)$. Let $B_N$ multiply the cosine of order $m$ by $m$ for *all* orders from zero to $n$.

#proposition[On a clustered grid with $P$ positive bed modes the discrete operator and its inverse are
$ C_0 &= Lambda^(-1) B_N + (bold(1) w^T)/(2 L), quad
  U_(j m) = sqrt((sigma_"bed" (k_m))/L) cos(k_m xi_j), \
  C_N &= C_0 + U U^T W, quad G_0=C_0^(-1), quad V=G_0 U, \
  A = C_N^(-1) &= G_0 - V (I+U^T W V)^(-1) U^T W G_0. $ <eq-woodbury>
Both $C_N$ and $A$ are positive definite and self-adjoint for $chevron.l v,w_1 chevron.r_W=v^T W w_1$.] <prop-woodbury>

#proof[
  The only missing mode of $B_N$ is the constant. We restore it explicitly before eliminating the bed coefficients.

  *Step 1.* Inserting the weighted cosine quadrature into the bed sum yields
  $ (U U^T W f)_j = sum_(m=1)^P (sigma_"bed" (k_m))/L cos(k_m xi_j)
       sum_(l=0)^n w_l f_l cos(k_m xi_l). $
  The mean supplies the second term of $C_0$. The even extension of the angular grid gives the full periodic sum. Summing the geometric series in $exp(2 pi i m/N)$ gives zero unless $m$ is divisible by $N$. The product-to-sum identity therefore makes distinct cosines orthogonal for the weights $t_j$. Their squared norms are $pi$ inside and $2 pi$ at orders zero and $n$. Hence $"diag"(t) B_N$ is symmetric positive semidefinite with kernel the constants. Since $W Lambda^(-1)="diag"(t)$,
  $ f^T W C_N f = f^T "diag"(t) B_N f + (w^T f)^2/(2L) + norm(U^T W f)^2. $
  The first two nonnegative terms vanish together only at zero. This also proves positivity and symmetry for $C_0$.

  *Step 2.* To solve $C_0 y=f$, put $S_w=w^T bold(1)$ and $a=w^T f/S_w$. Multiplication by $w^T$ gives $w^T y=2L a$, because $t^T B_N=0$. Thus
  $ B_N y=Lambda(f-a bold(1)), quad t^T Lambda(f-a bold(1))=0. $
  Divide each nonzero cosine by its order and set the zero coefficient to zero, giving $y_0$. The unique solution is
  $ G_0 f=y_0+ (2L a-w^T y_0)/S_w bold(1). $
  This formula keeps the actual sum of weights even when quadrature gives $S_w != 2L$.

  *Step 3.* In $C_N y=f$ put $r=U^T W y$. Multiplication by $G_0$ gives $y=G_0 f-V r$. Substitution yields
  $ (I+U^T W V) r = U^T W G_0 f. $
  The matrix is positive definite since $r^T U^T W V r=(U r)^T W G_0 (U r) gt.eq.slant 0$ by Step 1. Eliminating $r$ gives the Woodbury formula @eq-woodbury. For $P>n+1$ the equivalent solve $(I+V U^T W)y=G_0 f$ is smaller. Finally $C_N^T W=W C_N$ implies $A^T W=W A$ by multiplication with the two inverses. Setting $f=C_N y$ gives $f^T W A f=y^T W C_N y>0$ for $f!=0$.
]

The alternating samples $(-1)^j$ explain the use of $B_N$. Their interpolant $cos(n u)$ differentiates to a sine that vanishes at every node. Applying two sampled odd operators would lose the whole mode. The single even multiplier returns $n(-1)^j$. The same distinction applies to @eq-xs. Evaluate the tangent with $1+C_N eta$ even though the primitive of the highest angular cosine vanishes at the nodes. At $q=1$ the uniform operator can use the full strip symbol and its reciprocal $tanh(k)/k$ directly, with unit value at zero.

Exact matrix inversion still incurs rounding error. For example, take binary64 arithmetic, $L=40$, $P=281$ and $v_j=1/(cosh^2 (xi_j))$. At $(N,q)=(512,0.08)$ the maximum errors in $C_N A v-v$ and $A C_N v-v$ were $2.36 times 10^(-13)$ and $2.55 times 10^(-15)$. At $(4096,0.004)$ they were $1.91 times 10^(-11)$ and $1.89 times 10^(-15)$. Replacing $v_j$ on the latter grid by $(-1)^j$ raised the second error to $2.60 times 10^(-13)$. The test depends on the vector and the order of application.

== How many bed modes are enough? <sec-bed-accuracy>

The inverse above is exact for the stated matrix. The continuous bed operator has infinitely many positive eigenvalues. For $k>0$ its symbol decreases, since the numerator in its derivative has the sign of $1-2k-e^(-2k)<0$. Orthogonality of the original strip cosines therefore bounds the omitted operator in the square-integrable norm by $sigma_"bed" (k_(P+1))$. The clustered calculation takes
$ K_* = ceil((-log epsilon_"mach"+7)/2), quad P=ceil(K_* L/pi), $
where $epsilon_"mach"$ is the floating-point spacing at one. This controls the bed multiplier. Resolution of the integrands in the new angle needs a separate check.

#lemma[For fixed $L$ and $q>0$ suppose $g=f compose xi$ is even, periodic and analytic in a neighbourhood of the real circle. With exact arithmetic the nodal error in @eq-split using $C_N$ is bounded by $C_1 (n+1)e^(-delta n)+C_2 sigma_"bed" (k_(P+1))$ for some $delta>0$ and constants independent of $n,P$.] <lem-clustering>

#proof[
  We estimate the angle interpolation and the bed quadrature separately.

  *Step 1.* Choose a closed strip $abs(Im u) lt.eq.slant delta$ of analyticity for $g$, $ell$ and the lifted angle, shrinking it until $abs(Im theta(u)) < pi/L$. Such a strip exists by @eq-mobius and compactness over one period. Shifting the Fourier integral up or down by $delta$ bounds each coefficient of a periodic analytic $p$ by $M_p e^(-delta abs(m))$, where $M_p$ bounds its modulus there. Sampling identifies modes congruent modulo $N$. For $abs(m)>n$ the folded order has magnitude at most $n$, so the change in the absolute multiplier costs at most $2 abs(m)$. Summing both tails gives
  $ 4 M_g sum_(m>n) m e^(-delta m)
    = 4 M_g e^(-delta (n+1)) ((n+1)/(1-e^(-delta))+e^(-delta)/(1-e^(-delta))^2). $
  Division by $ell gt.eq.slant L q/pi$ preserves the claimed rate.

  *Step 2.* The trapezoidal mean keeps precisely the multiples of $N$. Its error is at most $2 M_p e^(-delta N)/(1-e^(-delta N))$. For $p=ell g cos(m theta)$ one may take $M_p lt.eq.slant M_(ell g) e^(m pi/L)$. The weighted sum of these bounds converges uniformly in $P$ since $sigma_"bed" (k_m) e^(m pi/L)=O(m e^(-m pi/L))$. The mean uses $m=0$. The omitted exact sum is bounded at every point by $sigma_"bed" (k_(P+1)) sum_(m>P) abs(f_m)$, where smoothness makes the sum of cosine amplitudes finite. Adding both estimates proves the bound.
]

A smaller $q$ can narrow the analytic strip near the distant ends. In @fig-mobius-efficiency compare the height against a finer calculation. An integrated balance alone can hide an unresolved crest. At the two coarsest uniform resolutions the virial defects are below $8 times 10^(-16)$ but the pointwise Bernoulli defects reach $0.232$ and $0.218$. The velocity diagnostic gives $omega approx 0.764$ and $0.868$ despite the imposed targets of $0.90$ and $0.983$.

#drawing("mobius-efficiency", placement: none, caption: [The ordinate is absolute crest error at fixed $L=40$. The targets use $omega=1-s+2 a/d$. The reference grids $(N,q)$ are $(2048,0.04)$ at $0.90$ and $(4096,0.01)$ at $0.983$. The largest uniform-grid errors are $0.246$ and $0.166$. Reducing $q$ concentrates points at the crest. All 45 samples are shown with a display floor of $10^(-16)$.]) <fig-mobius-efficiency>

== The exact Fréchet derivative <sec-frechet>

Newton's method requires the change of the residual as the entire shape varies. Rotating the unit tangent accounts for both surface-tension terms with one scalar.

#theorem[For smooth real traces with $R$ bounded below by a positive constant, take $P_v=C v$, $Q_v=D v$ and $h_v=(X Q_v-Y P_v)/R^3$. At fixed $s="Fr"^2$ and $b="Bo" gt.eq.slant 0$ the derivative is
$ D_eta cal(B)_"CG" [v] = s P_v-X v-eta P_v-C(eta v)
                           +b [C(Y h_v)+D(X h_v)]. $ <eq-frechet>
The derivative is variationally self-adjoint on smooth periodic or decaying variations. The discrete Jacobian is self-adjoint in the same quadrature weights as $C_N$.] <thm-self-adjoint>

#proof[
  We compute the first-order change and put the two test directions on equal terms in the second variation of @eq-action.

  *Step 1.* The multipliers $C,D$ take $H^r$ continuously to $H^(r-1)$ by their symbols. Take integer $r gt.eq.slant 3$. Products in $H^(r-1)$ are bounded by the product rule and the one-dimensional bound $norm(f)_infinity lt.eq.slant c norm(f)_(H^1)$, obtained by summing the absolute Fourier coefficients with weights $(1+k^2)^(±1/2)$. On the line use the same integral estimate and separate constant backgrounds. The positive lower bound on $R$ persists for small variations. Taylor's formula for the smooth unit-vector map away from zero leaves a quadratic remainder in $H^(r-1)$ by the chain and product rules. Applying the outer multipliers leaves a quadratic remainder in $H^(r-2)$, so the derivative there is Fréchet.

  *Step 2.* Differentiate $R^2=X^2+Y^2$ to get $delta R=(X P_v+Y Q_v)/R$. Thus
  $ delta(X/R) &= (R^2 P_v-X(X P_v+Y Q_v))/R^3 = -Y h_v, \
    delta(Y/R) &= (R^2 Q_v-Y(X P_v+Y Q_v))/R^3 = X h_v. $
  The product $eta X$ contributes $X v+eta P_v$, and $C(eta^2)/2$ contributes $C(eta v)$. This proves @eq-frechet.

  *Step 3.* Move $C$ across the pairing and integrate $D$ by parts. There is no boundary term by periodicity or decay. For $T_v=X D v-Y C v$ the surface part becomes
  $ integral w [C(Y h_v)+D(X h_v)] = integral (Y C w-X D w) h_v
    = -integral (T_w T_v)/R^3. $
  The complete form is
  $ integral w D_eta cal(B)_"CG" [v]
      &= s integral w C v-integral X w v \
      &quad -integral eta(w C v+v C w)-b integral (T_w T_v)/R^3. $ <eq-hessian>
  Every term is unchanged under exchange of $v$ and $w$. This is the symmetry of the second variation. Complex variations use conjugation in the first slot.

  *Step 4.* On the full angular grid the imaginary odd differentiation symbol is skew-adjoint, with zero at zero and Nyquist. Multiplication by $1/ell$ is cancelled by $W$ in the pairing. Even extension for the trace and odd extension for its derivative give exactly the endpoint weights above, with zero endpoints for odd fields. Thus the odd-to-even derivative is the negative weighted adjoint of the even-to-odd derivative. Together with @prop-woodbury this reproduces @eq-hessian with weighted sums, including the highest cosine.
]

For gravity alone there is a useful consequence for continuation. With $A=C^(-1)$ and $[C,eta]v=C(eta v)-eta C v$, expansion gives
$ A D_eta cal(B)[v] = (s-2 eta)v + A([C,eta]v-X v). $ <eq-principal>
The Fourier kernel of the commutator contains $(C(k)-C(l))hat(eta)(k-l)$. The derivative of $k coth k$ is bounded, including at zero by continuity. Hence this kernel is bounded by a constant times $abs(k-l) abs(hat(eta)(k-l))$, which is summable for smooth periodic profiles. The inverse then gains one derivative. The leading multiplier $s-2 eta$ becomes small at a nearly stagnant gravity crest by @eq-bernoulli. Left multiplication changes the pairing too. The operator $A D_eta cal(B)$ is symmetric for $chevron.l w,C v chevron.r$ by @eq-hessian.
