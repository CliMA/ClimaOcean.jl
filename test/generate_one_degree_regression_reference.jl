# Run the one-degree regression simulation and store its summary as the reference, shared by all architectures:
#
#     julia --project=test test/generate_one_degree_regression_reference.jl            # CPU
#     GPU_TEST=true julia --project=test test/generate_one_degree_regression_reference.jl

include("one_degree_regression_setup.jl")

simulation = one_degree_regression_simulation(regression_architecture)
run!(simulation)

open(io -> TOML.print(io, regression_summary(simulation); sorted = true), regression_reference_path, "w")
