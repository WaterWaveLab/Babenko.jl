# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Test
using Babenko
using DoubleFloats
using LinearAlgebra
using WaterWaveBase
using WaterWaveTestSuite
using WaveContinuation

@testset "Babenko.jl" begin
    @testset "Dispersion and tail decay" begin
        include("test_dispersion.jl")
    end
    @testset "Conformal operators and Möbius clustering" begin
        include("test_operators.jl")
    end
    @testset "Gravity solitary solvers and invariants" begin
        include("test_solvers.jl")
    end
    @testset "Turning-point branch continuation" begin
        include("test_continuation.jl")
    end
    @testset "Capillary–gravity depression and generalized solitary waves" begin
        include("test_capillary_gravity.jl")
    end
    @testset "Subsurface kinematics, streamlines, and Stokes drift" begin
        include("test_kinematics.jl")
    end
    @testset "Generic precision (Float32, Float64, Double64, BigFloat)" begin
        include("test_precision.jl")
    end
    @testset "WaterWaveBase interface and uniform resampling" begin
        include("test_interface.jl")
    end
    @testset "Package quality, imports, and doctests" begin
        include("test_quality.jl")
    end
end
