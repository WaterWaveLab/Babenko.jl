# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
TOOL ?= $(if $(wildcard ../WaterWaveDocs/build.jl),$(abspath ../WaterWaveDocs),$(if $(wildcard $(HOME)/workspace/WaterWaveLab/WaterWaveDocs/build.jl),$(abspath $(HOME)/workspace/WaterWaveLab/WaterWaveDocs),$(error Set TOOL to the absolute path of WaterWaveDocs)))
JULIA ?= julia
PYTHON ?= python3
export JULIA_LOAD_PATH := @:@stdlib
export OMP_NUM_THREADS = 1
export OPENBLAS_NUM_THREADS = 1
export MKL_NUM_THREADS = 1
export JULIA_NUM_THREADS = 1
export RAYON_NUM_THREADS = 1
PAGES = index models tutorial-solitary tutorial-turning-points tutorial-kinematics tutorial-capillary-gravity conventions formulation operators continuation kinematics capillary-gravity evidence reference
.NOTPARALLEL:
.PHONY: docs check tutorials measure figures test
docs check:
	$(JULIA) --startup-file=no -O0 --project="$(TOOL)" "$(TOOL)/build.jl" $@ $(PAGES)
tutorials:
	$(JULIA) --startup-file=no --project=. docs/examples/tut_solitary.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_turning_points.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_kinematics.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_capillary_gravity.jl
measure:
	$(JULIA) --startup-file=no --project=. docs/measure.jl
figures:
	$(PYTHON) -B docs/plots/draw.py
	PYTHON="$(PYTHON)" $(JULIA) --startup-file=no --project=. docs/plots/tutorials.jl
test:
	$(JULIA) --startup-file=no --project=test -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate(); include(joinpath(pwd(), "test", "runtests.jl"))'
