<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Documentation data, figures, and manual build

Every number, table, vector figure, and animation in the `Babenko.jl`
mathematical manual and online pages is regenerated from deterministic scripts
under `docs/`:

- `docs/measure.jl` computes all benchmark, turning-point, Möbius efficiency,
  subsurface kinematics, Stokes drift, capillary–gravity, and multi-precision
  CSV tables under `docs/data/`. Run with `make measure`.
- `docs/plots/draw.py` reads `docs/data/*.csv`, writes the shared rounded values
  and tables to `docs/numbers.json`, and draws all nine transparent vector SVGs
  plus the synchronized branch-steepening GIF and key-frame montage SVG under
  `docs/figures/` with automated label-overlap and SVG-sanitization checks via
  `docs/plots/style.py`. Run with `make figures`.
- `docs/examples/tut_*.jl` hold the four progressive five-act tutorials,
  verified standalone with `make tutorials` and in a single combined session
  during `make docs check`.
- `make docs check` invokes `WaterWaveDocs` to compile the Typst PDF manual
  (`docs/build/manual.pdf`), its standalone Typst source archive
  (`docs/build/manual-source/`), and all fourteen synchronized online pages.
