// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#set cite(form: "prose")
#show: manual.with(
  subtitle: "Steady solitary water waves in conformal coordinates",
  opening: [
    A solitary gravity wave can grow taller while its speed falls. Near the fastest wave, prescribing the speed alone can therefore give two different crests. How can we follow both, and how can we tell whether a computed crest is resolved?

    #drawing("conformal-strip", placement: none, width: 97%, caption: [This schematic shows a solitary wave travelling at speed $c$ over a bed at depth $d$. In panel (b) the free surface, the bed and the interior streamlines $beta=beta_0$ of the moving flow become horizontal lines. The dots illustrate crest clustering and share the same horizontal positions in both sketches. The figure and the Julia interface use $z$ for height. The derivation uses $y$, reserving $z$ for the complex map.]) <fig-conformal-strip>

    The surface alone determines the flow. We first compute a wave travelling at $1.25 sqrt(g d)$ and check its mass and energy (@sec-formulation). Concentrating points near the crest lets us follow the family through eight turning points to $a/d=#number("maxHeight")$ (@sec-operators and @sec-continuation).

    The same map gives the pressure beneath the crest and the distance a particle travels as the wave passes (@sec-kinematics). Surface tension can leave ripples far from the crest (@sec-capillary-gravity). Numerical checks, four worked examples and a model catalogue complete the guide (@sec-evidence to @sec-models).
  ],
  guide: [
    #set text(size: 10pt)
    #v(2mm)
    *Where to start.* For a wave tank use the example below and @sec-tut-solitary. For a steep wave compare the meshes in @fig-mobius-efficiency before following the folds in @sec-continuation. For particle paths turn to @sec-kinematics. For ripples compare the tail and spectrum in @sec-capillary-gravity. The #link("https://waterwavelab.org/docs/Babenko/")[online guide] includes runnable examples.

    #block(breakable: false)[
      *Install in Julia 1.10 or later.* Add each registry once. The last tutorial uses `DoubleFloats`.

      ```julia
      import Pkg
      Pkg.Registry.add("General")
      url = "https://github.com/WaterWaveLab/WaterWaveRegistry.git"
      Pkg.Registry.add(Pkg.RegistrySpec(url=url))
      Pkg.add(["Babenko", "WaterWaveBase", "DoubleFloats"])
      ```
    ]

    #block(breakable: false)[
      *Coastal quickstart.* Take a four-metre channel. Sample the wave every 0.375 m, place a pressure gauge two metres below still water under the crest and follow the streamline that starts halfway down the undisturbed water column.

      ```julia
      using Babenko
      p = BabenkoProblem(; depth=4.0, gravity=9.80665, density=1025.0, N=4096)
      w = solitary_wave(p; froude=1.25)
      i = invariants(w)
      s = sample_uniform(w, range(-48.0, 48.0; length=257))
      gauge = only(bulk_fields(w, [(0.0, -2.0)]))
      drift = stokes_drift(w, -0.5)
      (; i.amplitude, gauge.pressure, drift)
      ```

      Expect a crest height of 2.40011 m and a pressure excess of 17.310 kPa above the still-water reading. The particle moves 7.49681 m over the full passage. The gauge position is in metres, whereas the drift argument is the dimensionless streamline level. Use `s.eta`, `s.psi` and `s.flux` for the surface data described in @sec-ev-handoff.
    ]
  ],
)
#include "formulation.typ"
#include "operators.typ"
#include "continuation.typ"
#include "kinematics.typ"
#include "capillary_gravity.typ"
#include "evidence.typ"
#include "tutorials.typ"
#pagebreak(weak: true)
#include "models.typ"
#pagebreak()
= Public names and sources <sec-names>
#reference()
#heading(level: 2, numbering: none, outlined: false)[Sources]
#bibliography("/refs.bib", style: "/WaterWaveDocs/references.csl", title: none)
