<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Conformal operators and Möbius clustering

Clustering spends more points on the steep crest, where a uniform mesh can miss the correct height even when the integrated balance looks excellent.

## Choose the mesh

Use the angular map `tan(πξ/(2L)) = q tan(u/2)` of [Lushnikov2017](@cite). The uniform angle `u` is unrelated to fluid velocity. The parameter `0 < q ⩽ 1` sets the near-centre spacing to about `2Lq/N`. Smaller values coarsen the far field. Check the tail as well as the crest.

For `q = 1` the operator [`apply_C`](@ref) acts directly by Fourier multiplication. On a clustered grid the identity `k coth(k) = k + 2k/(exp(2k) − 1)` for positive `k` separates a deep-water term from a smooth bed correction. The even discrete operator takes the form

```math
C v = J^{-1} K v + \frac{w^T v}{2L} + U\,(U^T W v).
```

Here `J = dξ/du` is the angular Jacobian and `K` multiplies the angular Fourier mode by its absolute index, including the Nyquist cosine. The vector `w = grid.weights_half` contains the conformal quadrature weights. The reflected interior nodes contribute twice and each endpoint once. The diagonal matrix `W = diag(w)` defines the inner product `vᵀ W z`. The weighted matrix `W C` is symmetric positive definite in exact arithmetic. See [sec-operators](@manual).

The columns of `U` represent the retained bed harmonics. The Float64 cutoff uses `P = ceil(22L/π)` on clustered grids. This truncates the continuum kernel. For `L = 40` and `N = 512` there are 281 harmonics and only 257 half-grid points. A small correction matrix relative to the mesh is therefore a regime-dependent advantage.

## Test the discrete inverse

The Woodbury formula in [`apply_Cinv`](@ref) inverts the chosen discrete matrix in exact arithmetic. A cached factorization avoids refactoring the correction at every step. Truncation, quadrature and floating-point errors remain. Test both multiplication orders on a representative vector.

```text
using Babenko
g = BabenkoGrid(512, 40.0; clustering = 0.08)
v = exp.(-g.xi_half .^ 2)
ac = maximum(abs, apply_Cinv(g, apply_C(g, v)) - v)
ca = maximum(abs, apply_C(g, apply_Cinv(g, v)) - v)
```

The two maximum errors were about `1.78 × 10⁻¹⁵` and `2.40 × 10⁻¹³` on this grid. Different vectors and sharper clustering can increase them.

## Compare crest resolution

The plot uses `L = 40` throughout. For imposed `ω = 0.90` and `0.983` the reference grids `(N,q)` are `(2048,0.04)` and `(4096,0.01)` respectively. The errors compare sampled crest heights with these numerical references.

[Amplitude error versus node count comparing uniform grids with Möbius crest clustering at omega = 0.90 and omega = 0.983.](@drawing:mobius-efficiency)

On the coarsest uniform grids the errors reach 0.246 at 128 nodes and 0.166 at 256 nodes respectively. The corresponding velocity estimates of `ω` are only 0.7643 and 0.8677. The Bernoulli defects exceed 0.21 even though the virial defects are below `8 × 10⁻¹⁶`. The imposed elevation constraint can then disagree with `ω` reconstructed from velocity.

The function [`reconstruct_x`](@ref) integrates `dx_s/dξ = 1 + Cη` with `x_s(0) = 0`. For a resolved graph use [`sample_uniform`](@ref) inside the physical interval. It interpolates the boundary in the angular variable. The separate bulk reconstruction can lose detail on strongly clustered meshes. Compare the two surfaces before probing a very steep crest.

## Check derivatives

The functions [`babenko_jvp`](@ref) and [`babenko_jacobian`](@ref) provide the analytical Jacobian action and matrix. The variational structure of [Luke1967](@cite) gives symmetry of the raw derivative in the conformal inner product. Check `vᵀ W DB[z] = zᵀ W DB[v]` separately from derivative accuracy. The [evidence page](evidence.md) distinguishes real finite differences from the complex-step check of [Squire1998](@cite).
