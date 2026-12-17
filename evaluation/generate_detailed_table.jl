using Pkg
Pkg.activate("splitdeliveries")
using CSV, DataFrames, Statistics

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
    "IIH" => "IIH",
)

# Filter for relevant modes and map to standard names
filtered_df = df[in.(df.mode, Ref(keys(mode_mapping))), :]
filtered_df.heuristic = [mode_mapping[mode] for mode in filtered_df.mode]

# Define heuristics in order for table
heuristics = ["QMK", "CHI", "KL", "GO", "GP", "GS", "BS", "EMCI", "IIH", "OPT"]

# Get unique SKU levels and sort them
sku_levels = sort(unique(filtered_df.skus))

# Calculate results for each SKU level and heuristic
results = DataFrame(;
    skus = Int[], heuristic = String[], avg_duration = Any[], success_rate = Any[]
)

println("Computation time analysis:")
println("="^50)

for sku in sku_levels
    println("\nSKU level: $sku")

    for heur in heuristics
        subset = filtered_df[
            (filtered_df.skus .== sku) .& (filtered_df.heuristic .== heur), :,
        ]

        if nrow(subset) > 0
            # Calculate success rate and average duration
            successful_runs = subset.duration[is_success.(eachrow(subset))]  # success definition, see header
            total_runs = nrow(subset)
            success_rate = length(successful_runs) / total_runs * 100

            if length(successful_runs) > 0
                avg_duration = round(mean(successful_runs); digits = 1)
            else
                avg_duration = "^b"
                success_rate = ""  # Empty for ^b cases
            end

            # Format success rate
            if success_rate isa Number
                if success_rate == 100.0
                    success_rate_str = "100\\%"
                else
                    success_rate_str = "$(round(Int, success_rate))\\%"
                end
            else
                success_rate_str = success_rate
            end
        else
            avg_duration = "--"
            success_rate_str = ""
        end

        push!(
            results,
            (
                skus = sku,
                heuristic = heur,
                avg_duration = avg_duration,
                success_rate = success_rate_str,
            ),
        )
    end
end

# KL runs at this scale end at the 900 s time limit
KL_TIME_LIMITED_SKUS = 10_000
used_b = false
used_kl = false

# Display the table
println("\n\n")
println("\\begin{threeparttable}")
println("\\begin{tabular}{l" * "r"^length(heuristics) * "}")
println("\\toprule")
print("\$|\\mathcal{I}|\$")
for heur in heuristics
    print(" & $heur")
end
println(" \\\\")
println("\\midrule")

# Print data rows
for (s_idx, sku) in enumerate(sku_levels)
    sku_results = results[results.skus .== sku, :]
    if nrow(sku_results) > 0
        # Computation times row
        print(replace(string(sku), r"(?<=\d)(?=(\d{3})+(?!\d))" => ","))
        for heur in heuristics
            heur_data = sku_results[sku_results.heuristic .== heur, :]
            if nrow(heur_data) > 0
                duration = heur_data[1, :avg_duration]

                marker = ""
                if heur == "KL" && sku == KL_TIME_LIMITED_SKUS && duration isa Number
                    marker = "^a"
                    global used_kl = true
                end
                if duration == "^b"
                    print(" & \$^b\$")
                    global used_b = true
                elseif duration isa Number
                    # Format the duration
                    if duration == 0.0
                        print(" & \$<0.1$marker\$")
                    elseif duration >= 1000
                        formatted = replace(
                            string(duration), r"(?<=\d)(?=(\d{3})+(?!\d))" => "{,}"
                        )
                        print(" & \$$formatted$marker\$")
                    else
                        print(" & \$$duration$marker\$")
                    end
                else
                    print(" & $duration")
                end
            else
                print(" & --")
            end
        end
        println(" \\\\")

        # Second row: success rates in smaller font
        print(" ")
        for heur in heuristics
            heur_data = sku_results[sku_results.heuristic .== heur, :]
            if nrow(heur_data) > 0
                success_rate = heur_data[1, :success_rate]
                if success_rate == ""
                    print(" & ")
                else
                    print(" & {\\footnotesize \$$success_rate\$}")
                end
            else
                print(" & ")
            end
        end
        println(" \\\\")
        s_idx < length(sku_levels) && println("\\midrule")
    end
end

println("\\bottomrule")
println("\\end{tabular}")
println("\\begin{tablenotes}")
println("      \\smaller")
println(
    "      \\item \\textit{Notes.} The computation time is displayed in seconds in the first row, with the success rate shown in the second row. Times below 0.1 seconds are shown as \$<0.1\$. A dash marks methods not run at the respective scale by design: QMK, IIH and OPT run up to 1,000 SKUs and KL up to 10,000 SKUs. We used a server with an AMD Ryzen Threadripper 3990X CPU (64 cores, 128 threads) and 251 GB RAM under Ubuntu 24.04, with the benchmark runs executed as parallel processes.",
)
used_kl && println(
    "      \\item \$^a\$ The runs of KL at 10,000 SKUs end at the time limit of 900 seconds.",
)
used_b && println(
    "      \\item \$^b\$ No run finished within the time limit of 900 seconds.",
)
println("\\end{tablenotes}")
println("\\end{threeparttable}")
