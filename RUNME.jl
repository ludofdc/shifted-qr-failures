# RUNME.jl: regenerates every figure and table of the report.
# Run from anywhere with:  julia --project=. RUNME.jl
# Outputs: figures/ (PDF) and results/ (tables as .txt). Takes about 1 minute.

cd(@__DIR__)    # work in the repository folder, wherever the script is launched from

include("experiments/e1_pathological.jl")
include("experiments/e2_perturbations.jl")