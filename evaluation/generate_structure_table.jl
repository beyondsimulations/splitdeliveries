using Pkg
Pkg.activate("splitdeliveries")
using CSV, DataFrames, Statistics, Printf

# Read the CSV file from the results folder (optional first argument)
folder = get(ARGS, 1, "results")
df = CSV.read("$folder/overall_results.csv", DataFrame)

# Uniform-weight tables only; the weighted modes get dedicated tables.
df = df[df.weight_mode .== "uniform", :]

# Success definition: constructive heuristics count as successful if they
# returned a feasible allocation (every written row is one). For the
# solver-based methods (OPT, QMK) and KL, the run must additionally finish
# within the practical wall-clock cap; the solver time limit is 900 s and
# the cap adds tolerance for model building. OPT further requires a proven
# optimum (gap <= 1e-6).
SUCCESS_CAP = 1.5 * 900
CAPPED_MODES = ["OPT", "QMK", "QMKJ", "KL"]
function is_success(row)
    if row.mode in CAPPED_MODES
        row.duration < SUCCESS_CAP || return false
        row.mode == "OPT" && return row.gap <= 1e-6
        return true
    end
    return true
end

# Define mapping from mode names to table headers
mode_mapping = Dict(
    "OPT" => "OPT",
    "QMK" => "QMK-OPT",
    "QMKJ" => "QMK",
    "CHI_1.0e-5" => "CHI",
    "KL" => "KL",
    "GO" => "GO",
    "GP" => "GP",
    "GS" => "GS",
    "BS" => "BS",
    "EMCI" => "EMCI",
    "RND" => "RND",
)

# Filter for relevant modes and map to standard names
filtered_df = df[in.(df.mode, Ref(keys(mode_mapping))), :]
filtered_df.heuristic = [mode_mapping[mode] for mode in filtered_df.mode]

# Add split ratio calculation for test
filtered_df.split_ratio = filtered_df.parcel_test ./ (filtered_df.orders .* (1 .- filtered_df.train_test))

# Define heuristics in order for table
heuristics = ["QMK", "CHI", "KL", "GO", "GP", "GS", "BS", "EMCI", "RND"]

# Get unique dependency structures in desired order (ID, MD, HD)
all_deps = unique(filtered_df.dependency)
dependency_levels = []
for prefix in ["ID", "MD", "HD"]
    for dep in sort(all_deps)
        if startswith(dep, prefix)
            push!(dependency_levels, dep)
        end
    end
end

# Calculate results for each dependency structure and heuristic
results = DataFrame(;
    dependency = String[], heuristic = String[], split_ratio = Any[], sample_size = Int[]
)

println("Dataset structure analysis:")
println("="^60)

for dep in dependency_levels
    println("\nDependency structure: $dep")

    for heur in heuristics
        subset = filtered_df[
            (filtered_df.dependency .== dep) .& (filtered_df.heuristic .== heur), :,
        ]

        if nrow(subset) > 0
            # Calculate success rate and average split ratio
            success_mask = is_success.(eachrow(subset))
            successful_ratios = subset.split_ratio[success_mask]
            total_runs = nrow(subset)
            success_rate = sum(success_mask) / total_runs * 100

            println(
                "  $heur: $(length(successful_ratios))/$(total_runs) successful ($(round(success_rate, digits=1))%)",
            )

            if length(successful_ratios) > 0
                # Calculate actual split ratio as percentage
                avg_ratio = mean(successful_ratios)
                split_ratio = round(avg_ratio * 100; digits = 2)
                sample_size = length(successful_ratios)
            else
                split_ratio = nothing
                sample_size = 0
            end
        else
            split_ratio = nothing
            sample_size = 0
        end

        # Add to results if we have a valid result
        if split_ratio !== nothing
            push!(
                results,
                (
                    dependency = dep,
                    heuristic = heur,
                    split_ratio = split_ratio,
                    sample_size = sample_size,
                ),
            )
        end
    end
end

# Display the table
println("\n\n")
println("\\caption{Average split ratio (in \\%) depending on the dataset structure}")
println("\\label{tab:dep}")
println("\\begin{threeparttable}")
println("\\begin{tabular}{l" * "r"^length(heuristics) * "}")
println("\\toprule")
print("\t \t")
for heur in heuristics
    print(" & $heur")
end
println("\\\\")
println("\\midrule")

# Print data rows
used_a = false
for (i, dep) in enumerate(dependency_levels)
    dep_results = results[results.dependency .== dep, :]

    # Format dependency name
    dep_formatted = dep * "\$^b\$"

    # Split ratios
    print("$dep_formatted")
    for heur in heuristics
        heur_data = dep_results[dep_results.heuristic .== heur, :]
        if nrow(heur_data) > 0
            ratio = @sprintf("%.2f", heur_data[1, :split_ratio])
            sample_size = heur_data[1, :sample_size]

            # Check if this algorithm has reduced sample size compared to others
            all_samples = [row.sample_size for row in eachrow(dep_results)]
            max_sample = maximum(all_samples)
            has_reduced_sample = sample_size < max_sample * 0.9  # Less than 90% of max

            if has_reduced_sample && heur != "RND"
                print(" & $ratio\$^a\$")
                global used_a = true
            else
                print(" & $ratio")
            end
        else
            print(" & --")
        end
    end
    println(" \\\\")

    # Add midrule after ID and MD groups
    if i == 2 || i == 4
        println("\\midrule")
    end
end

println("\\bottomrule")
println("\\end{tabular}")
println("\\begin{tablenotes}")
println("      \\smaller")
println(
    "      \\item \\textit{Notes.} The split ratio is calculated using the number of split parcels and the number of orders of the evaluated half of the dataset.",
)
used_a && println(
    "      \\item \$^a\$ Smaller sample: QMK runs up to 1,000 SKUs and KL up to 10,000 SKUs, where its runs end at the time limit of 900 seconds; means cover successful runs only.",
)
println("      \\item \$^b\$ The dataset structures are parameterized in Table~\\ref{tab:generator_configs}\\ec.")
println("\\end{tablenotes}")
println("\\end{threeparttable}")
