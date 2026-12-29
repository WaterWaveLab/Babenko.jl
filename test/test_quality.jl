# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Aqua
using Documenter
using ExplicitImports

@testset "Aqua quality checks" begin
    Aqua.test_all(Babenko; ambiguities = false)
end

@testset "ExplicitImports cleanliness" begin
    @test check_no_implicit_imports(Babenko) === nothing
    @test check_no_stale_explicit_imports(Babenko) === nothing
end

@testset "Docstring jldoctests" begin
    Documenter.DocMeta.setdocmeta!(Babenko, :DocTestSetup, :(using Babenko, WaterWaveBase); recursive = true)
    Documenter.doctest(Babenko; manual = false)
end
