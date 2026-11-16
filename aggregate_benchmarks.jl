# Script to aggregate the results of all benchmarks into one file
## import packages
include("load_packages.jl")

using CSV
using DataFrames
using Plots
using StatsPlots
using Statistics

## the following aggregates all results
experiments = [
    "100_benchmark",
    "1000_benchmark",
    "10000_benchmark",
    "100000_benchmark",
    "1000000_benchmark",
]
dependencies = ["HD-VF", "MD-VF", "ID-VF", "HD-SF", "MD-SF", "ID-SF"]
weight_suffixes = ["", "_frequency", "_random"]

function load_data(folder::String, suffixes::Vector{String})
    frame = DataFrame[]
    files = 0
    for experiment in experiments
        for dependency in dependencies
            for suffix in suffixes
                file = "$folder/$(experiment)_$dependency$suffix.csv"
                isfile(file) || continue
                files += 1
                loadframe = CSV.read(file, DataFrame; stringtype = String)
                isempty(frame) ? frame = loadframe : frame = append!(frame, loadframe)
            end
        end
    end
    files > 0 || error(
        "no benchmark csv files with suffixes $(join(repr.(suffixes), ", ")) found in " *
        "$(joinpath(pwd(), folder)) - " *
        "run this script from the repository root and check the folder exists",
    )
    print("$folder: loaded $files files, $(nrow(frame)) rows\n")
    return frame
end

is_chi(mode) = startswith(mode, "CHI")

# Every row of the main runs goes into overall_results.csv; their CHI rows are the
# gated ones. A separate run writes CHI without the independence gate into the files
# tagged _gateoff, which provide the ungated rows for the gate comparison.
frame = load_data("results", weight_suffixes)
CSV.write("results/overall_results.csv", frame)

frame_gateoff = load_data("results", ["_gateoff"])
chi_gateoff = frame_gateoff[is_chi.(frame_gateoff.mode), :]
CSV.write("results/overall_results_chiungated.csv", chi_gateoff)
