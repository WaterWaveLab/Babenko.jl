// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

#pagebreak(weak: true)
= Numerical checks and working precision <sec-evidence>

How many digits of the crest can we trust? The discrete equation may be solved to working precision while the mesh still misses the crest. Compare @eq-bernoulli at the nodes with the integrated balance, repeat on a finer mesh and only then ask how much extra precision buys.

== Gravity benchmarks and independent calculations <sec-ev-benchmarks>

The first three rows of @tab-benchmarks prescribe speed. The last prescribes height beyond the first speed maximum. In depth units the virial column reports $abs(3 V_g-("Fr"^2-1)M)/abs(M)$ from the identity of @Starr1947. It tests a different quantity from the largest pointwise Bernoulli defect.

#figure(numbers-table("benchmarkTable", compact: true), placement: none, caption: [The gravity waves use $d=g=rho=1$. The first two uniform grids have $N=2048$ and $4096$. The steep waves use $L=40$ with $(N,q)=(2048,0.10)$ and $(3072,0.015)$. The parameter $omega$ comes from the crest velocity. The residuals are measured values and can vary in the last places.]) <tab-benchmarks>

At $"Fr"=1.25$ we obtain $a/d=#number("fr125Amp")$, $M=#number("fr125Mass")$, $I=#number("fr125Impulse")$ and $E=#number("fr125Energy")$, with virial defect #number("fr125Virial"). The formulation and comparisons are due to @Clamond2013 and @Dutykh2013b. The figures on pp. 93–96 of the latter paper illustrate the family. The numerical values here come from the present solves.

An independent Fourier calculation in 100-digit arithmetic gives $a/d approx 0.600027628283356$ at the running speed and $0.1382189387245734239592556073767537$ at $"Fr"=1.066365888477383$ (@sec-erratum-crest). The precision of the arithmetic alone gives no bound on truncation. For the steep rows a separate angular calculation at $(N,L)=(4096,44)$ gives $a/d approx 0.758393855116042$ at $"Fr"=1.290941713543984$ and $omega approx 0.958432699744434$ at $a/d=0.815$. In the latter case check that $omega$ rounds to $0.958433$ and the Bernoulli defect falls below $10^(-12)$. On the coarser grid $(N,L,q)=(1024,36,0.04)$ the defect was about $3.5 times 10^(-6)$ despite a virial defect below $5 times 10^(-13)$.

== Multi-precision convergence ladder <sec-ev-precision>

Take the gentle wave at $"Fr"=1.066365888477383$. Each row of @tab-precision is a fresh solve. In row order the uniform grids $(N,L)$ are $(1024,31.87368)$, $(2048,65.69733542134097)$, $(2048,130)$ and $(4096,160)$. The first two half-lengths are given as round-trip decimals in their respective types. They use $L=(3-ln epsilon_"mach")/kappa$. Here $epsilon_"mach"$ is the spacing at one reported by `eps(T)`. The last two solves read the speed directly from its decimal string. Both the arithmetic and the spatial grid change.

#drawing("precision-ladder", placement: none, caption: [The horizontal axis lists four arithmetic types. From the first to the last, the Babenko and virial residuals decrease by about 49.2 and 50.7 decades respectively. The downward triangle marks the imposed $10^(-34)$ floor for the difference from the 34-digit crest reference. The dotted line shows spacing at one.]) <fig-precision-ladder>

#let precision-table = {
  let (head, ..rows) = data.tables.at("precisionTable")
  set text(size: 9pt)
  set table(inset: (x: 4pt, y: 4pt))
  set par(justify: false)
  table(
    columns: head.len(), align: (left, right, right, right, right, right),
    table.header(..head.enumerate().map(((j, title)) => if j == 2 { $epsilon_"mach"$ } else { strong(title) })),
    ..rows.flatten(),
  )
}
#figure(precision-table, kind: table, placement: none, caption: [The third column gives the floating-point spacing at one. The final crest entry is $max(abs(a/d-a_"ref"),10^(-34))$ with the dimensionless reference from @sec-erratum-crest. The raw difference is about $1.70 times 10^(-35)$. Both residuals are shown without a floor.]) <tab-precision>

The `Double64` crest agrees with the reference in 29 consecutive decimal places. At 192 bits the two residuals reach about $2.95 times 10^(-55)$ and $1.18 times 10^(-56)$. The reference cannot resolve a crest error this small. To improve a computed wave, #name("refine_precision") solves again. The three-argument `WaterWaveBase.escalate_precision` promotes the stored problem and wave on a fixed grid. Promotion cannot restore digits lost when the input speed was rounded.

== Dimensional scaling and time-stepping handoff <sec-ev-handoff>

Supply depth $d$ in metres, gravity $g$ in metres per second squared, density $rho$ in kilograms per cubic metre and surface tension $tau="Bo" rho g d^2$ in newtons per metre. The surface coordinates are dimensional in #name("sample_uniform"). For a resolved single-valued surface, give targets inside $abs(x) lt.eq.slant d x_s (L)$. The routine inverts the horizontal map in @sec-reconstruction on the angular mesh. A uniform grid in $xi$ would give unequal physical spacings.

Here write $eta(x)$ for the dimensional surface graph called $h$ in @sec-strip. The returned `psi` is the surface velocity potential $psi(x)=phi(x,eta(x))$ in square metres per second. In @sec-strip the symbol $psi$ instead denotes the streamfunction in the complex potential. With the laboratory velocity $(u,w)$ in metres per second, the returned `flux` is the unnormalised Dirichlet--Neumann value
$ G(eta) psi=(phi_y-eta_x phi_x) bar.v_(y=eta)=w-u eta_x=-c eta_x. $ <eq-ev-flux>
The last equality follows from the travelling kinematic condition. For unit normal velocity divide by $sqrt(1+eta_x^2)$. Check the units, horizontal period and surface potential convention before transferring the samples to `ClamondGrue.jl`, `HighOrderSpectral.jl` or `ConformalWaterWaves.jl`.
