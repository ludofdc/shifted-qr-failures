# RUNME.jl: regenerates every figure and table of the report.
# Run from anywhere with:  julia --project=. RUNME.jl
# Outputs: figures/ (PDF) and results/ (tables as .txt). Takes less than a minute.

cd(@__DIR__)    # safety: work in the repo folder, wherever the script is launched from

include("experiments/e0_validation.jl")
include("experiments/e1_pathological.jl")
include("experiments/e2_perturbations.jl")