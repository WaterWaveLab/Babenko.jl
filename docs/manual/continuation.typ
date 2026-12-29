// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Following the wave through the speed and energy folds <sec-continuation>

A crest can keep rising after the speed has reached its maximum. At the turning point speed ceases to be a local coordinate on this family. Allowing both speed and shape to vary lets us ask a more informative question. Which observable turns first as the crest sharpens? The computations below locate the first maximum and the next minimum of each of four quantities on the positive-speed gravity branch.

== Branch parametrization and bordered regularity <sec-cont-bordered>

Use the depth units of @sec-strip and the even half-grid of @sec-woodbury. Here $u$ is the vector of $n+1=N/2+1$ sampled elevations $eta$, distinct from the angle in @sec-mobius and the horizontal velocity in @sec-strip. Its first entry is the relative crest height $a/d$. Write $p=s="Fr"^2$, $C=C_N$ and $A=C_N^(-1)$. The Hadamard product $(f dot.o g)_j=f_j g_j$ multiplies corresponding entries. We suppress its sign in products of sampled functions and take their powers pointwise.

The general constructor #name("babenko_problem") uses the original residual. Set $X=1+C u$. The gravity trace uses the equivalent system obtained by left multiplication by $A$,
$ F(u,p)=A[p C u-u-C(u^2)/2-u C u]=(p-u/2)u-A(u X)=0. $ <eq-cont-precond-res>
The inverse in @eq-woodbury preserves the zeros. Differentiation gives $F_u v=(p-u)v-A(X v+u C v)$ and $F_p=u$. The leading multiplier at high frequency is now $p-2u$, by @sec-frechet.

Let $(v,mu)$ denote the derivative of $(u,p)$ along the branch and $(v_0,mu_0)$ the previous oriented unit tangent. The quadrature weights are $w$ and $e_1=(1,0,...,0)^T$ selects the crest. Set $w_m=w+e_1$ and give $p$ the scalar weight $w_p=1$. The squared tangent norm is $w_m^T (v dot.o v)+w_p mu^2$. The extra crest weight keeps that node influential even when $w_1$ shrinks with $q$. The pseudo-arclength corrector constrains the displacement from its predictor to be orthogonal to the previous tangent in this metric. Its Jacobian is
$ cal(A)=mat(F_u,u;r^T,d_0), quad r=w_m dot.o v_0, quad d_0=w_p mu_0. $ <eq-cont-bordered>
The construction follows @Keller1986, @Allgower2003 and @Dankowicz2013.

#proposition[
  At a solution suppose $F_u$ has nullity one, with right and left nullvectors $phi$ and $chi$. If $chi^T u != 0$ and $r^T phi != 0$, the border in @eq-cont-bordered gives an invertible matrix for any $d_0$. The fixed-crest row $(e_1^T,0)$ works when $phi_1 != 0$.
] <prop-bordered-regularity>

#proof[
  Apply the bordering argument of #cite(<Keller1986>, supplement: [p. 67, Lemma 4.9]) and @Govaerts1991. A nullvector $(v,mu)$ must satisfy $F_u v+mu u=0$. Multiplying by $chi^T$ forces $mu=0$. Thus $v=lambda phi$, and the last row gives $lambda r^T phi=0$. Hence $lambda=0$. The square matrix has trivial kernel.
]

At a speed fold the tangent has $mu=0$. This alone does not establish the rank and transversality hypotheses. For a tangent aligned with $phi$ the positivity of $w_m$ ensures the second condition. Continuation can therefore pass a simple fold under these hypotheses.

The restarted GMRES method of @Saad1986 applies the border through products with vectors. The right preconditioner leaves the scalar unchanged. It applies $(p I-A)^(-1)$ on the uniform mesh and divides componentwise by $max(p-2u,10^(-4))$ on a clustered mesh, freezing the coefficients for a continuation stage. As a reproducible cost check, rebuild the preconditioner at each of the 56 returned states and solve the fixed-crest tangent system below with right side $(0,1)$ and relative tolerance $2 times 10^(-9)$. These solves took 10 to 20 iterations, with 41 in the range 12 to 14. The count depends on the state and the grid.

#block(breakable: false)[
== Adaptive eight-stage Möbius continuation schedule <sec-cont-schedule>

Denote the relative crest speed in @sec-wave-notation by $q_c^"dim"$. Here $q_c$ is the dimensionless ratio $r_c=q_c^"dim"/abs(c)$ of that table, distinct from the grid parameter $q$. The crest parameter of #cite(<Longuet-Higgins1974>, supplement: [p. 481, (5.1)]) used by @Tanaka1986 follows from the gravity Bernoulli condition,
$ q_c=1/R(0), quad omega=1-p q_c^2 = 1-p+2 a/d. $ <eq-cont-omega>
The trace imposes the height form and `invariants` evaluates the velocity form. Their difference tests the crest boundary condition.
]

#block(breakable: false)[
  Starting at $a/d=0.05$, #name("trace_gravity_branch") uses the following schedule for $omega_"max"=0.9961$. The last column bounds the adaptive step in the weighted metric.

  #align(center)[
    #set text(size: 9.5pt)
    #table(
      columns: 6, align: (center, right, right, right, right, right), inset: (x: 9pt, y: 3pt),
      table.header([Stage], [Final $omega$], [Nodes $N$], [Clustering $q$], [Half-length $L$], [Max. step]),
      [1], [0.16],   [1152],  [1],     [110], [0.05],
      [2], [0.45],   [1152],  [0.46],  [68],  [0.05],
      [3], [0.70],   [1280],  [0.20],  [46],  [0.04],
      [4], [0.84],   [1536],  [0.075], [40],  [0.015],
      [5], [0.925],  [2048],  [0.04],  [40],  [0.009],
      [6], [0.975],  [3584],  [0.02],  [40],  [0.005],
      [7], [0.990],  [6144],  [0.009], [40],  [0.002],
      [8], [0.9961], [12288], [0.004], [40],  [0.0005],
    )
  ]
]

The interval shortens as the tail steepens. Later stages concentrate nodes at the crest using @eq-mobius. At a stage endpoint solve for the specified $omega$ with the last row $(e_1^T,-1/2)$. Transfer the state and the state tangent by evaluating their old cosine series at the angles of the new points. For instance, set $t=pi xi/(2L_"old")$ and take the old angle to be $2 "atan2"(sin t,q_"old" cos t)$. Correct the transferred state at fixed crest height with at least two Newton steps and a limit of fifteen. The transferred tangent preserves orientation. The final wave has $a/d=#number("maxHeight")$, about 99.8% of the limiting height.

#drawing("turning-points", placement: none, caption: [The window starts at $omega=0.75$. On the speed and energy curves, circles mark maxima and squares mark minima. Triangles mark the extrema of impulse, plotted as $I/2.6$. The dotted line is the limiting speed from #cite(<Maklakov2002>, supplement: [p. 89]). The mass extrema appear in @tab-turning-points.]) <fig-turning-points>

#animation("anim-branch-steepening", placement: none, caption: [The four profiles show states 1, 9, 17 and 24 of the selection over $abs(x)/d lt.eq.slant 3.5$. The online animation shows 24 distinct forward states played forward and back across 46 frames, over $abs(x)/d lt.eq.slant 3.8$. The sequence advances along the steady family. Its frame interval has no physical time scale.]) <fig-anim-branch-steepening>

== Analytical observable derivatives and fold refinement <sec-cont-folds>

The dimensionless mass $m$ is $M$ from @sec-invariants in units of $rho d^2$. Measure impulse in $rho d^2 sqrt(g d)$ and energy in $rho g d^3$. Put $Q=w^T (u C u)$. Then $m=w^T (u X)$, $I=sqrt(p)m$ and $E=(p Q+w^T (u^2 X))/2$. A prime here means differentiation along $(v,mu)$, so that $Q'=2w^T (v C u)$ by weighted symmetry. The four slopes are
$ m' &= w^T (v X+u C v), quad & I' &= sqrt(p)m'+frac(mu m,2 sqrt(p)), \
  E' &= frac(mu Q+p Q',2)+w^T (u v X+u^2 C v/2), quad & "Fr"' &= frac(mu,2 sqrt(p)). $ <eq-cont-derivs>

To refine a change of sign, use relative height as the local coordinate, writing $a$ for $a/d$ in the next two systems. Define the fixed-crest Jacobian $R_a$ by replacing the bottom row of @eq-cont-bordered. Differentiating $F=0$ and $u_1=a$ once and twice gives
$ R_a=mat(F_u,u;e_1^T,0), quad R_a binom(u_a,p_a)=binom(0,1), $
$ R_a binom(u_(a a),p_(a a))=binom(u_a^2+2 A(u_a C u_a)-2 p_a u_a,0). $
These derivatives exist locally when $R_a$ is invertible. Substituting them in the observable formulas yields the slope and curvature at a corrected wave. For each $h in {m,I,E,"Fr"}$, `WaveContinuation.locate_fold` finds a fold of $h(a)-y=0$ in the scalar parameter $y$ (@Moore1980 and @Govaerts2000). The code checks the bracket, the small slope and the sign of the curvature.

#figure(numbers-table("turningPointsTable", compact: true), placement: none, caption: [These are the first maxima and following minima found up to $omega=#number("maxOmega")$. The last column gives the extremal quantity in depth units. Doubling the stage sizes $N$ and reducing the step bounds by 20% left all nine displayed decimal places unchanged.]) <tab-turning-points>

The order in each group is $omega_M < omega_I < omega_E < omega_F$, with subscripts denoting mass, impulse, energy and speed. At the mass maximum, $I'="Fr"' m>0$ because speed still increases. The identity $dif E="Fr" dif (I-Gamma)$ of #cite(<Longuet-Higgins1974a>, supplement: [p. 6, (3.7)]) relates energy to impulse and circulation. Inferring the order of their extrema would also require the sign and size of the circulation derivative.

The bounds below Table II of #cite(<Tanaka1986>, supplement: [p. 652]) are $0.8447<omega_I<0.8451$, $0.8878<omega_E<0.8881$ and $0.9166<omega_F<0.9170$. The three maxima lie strictly inside them. Repeating the calculation at the twelve tabulated ratios within the trace gives 47 matches out of 48 five-decimal entries. At $q_c=0.150$ we obtain $I=2.558642930218$, rounding to $2.55864$ against the printed $2.55865$.

The limiting values in the eighth table of #cite(<Maklakov2002>, supplement: [pp. 88–89]) are $"Fr"=1.2908904558$ and $a/d=0.8331990844$. Our speed minimum is about $0.000040407$ below that speed. The preceding table describes the oscillations. The four minima in @tab-turning-points are computed here.

For waves with surface tension, #name("trace_capillary_gravity_branch") continues a converged state in $p$ at fixed $"Bo"$ or in $"Bo"$ at fixed speed. The far-field distinction in @sec-capillary-gravity matters when interpreting that branch.
