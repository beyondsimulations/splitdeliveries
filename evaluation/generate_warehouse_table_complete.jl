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
    "RND" => "RND",
)

# Filter for relevant modes and map to standard names
filtered_df = df[in.(df.mode, Ref(keys(mode_mapping))), :]
filtered_df.heuristic = [mode_mapping[mode] for mode in filtered_df.mode]

# Add split ratio calculation
filtered_df.split_ratio = filtered_df.parcel_test ./ (filtered_df.orders .* (1 .- filtered_df.train_test))

# Define key heuristics for comparison (including RND as baseline)
heuristics = ["QMK", "CHI", "KL", "GO", "GP", "GS", "BS", "EMCI", "RND"]

# Get unique values and sort them
warehouse_levels = sort(unique(filtered_df.wareh))
diff_levels = sort(unique(filtered_df.diff))
buffer_levels = sort(unique(filtered_df.buffer))

println("Complete Warehouse Configuration Analysis")
println("="^60)
println("Warehouses: ", warehouse_levels)
println("Diff levels: ", diff_levels)
println("Buffer levels: ", buffer_levels)

# Calculate results for each combination
results = DataFrame(;
    wareh = Int[],
    diff = Float64[],
    buffer = Float64[],
    heuristic = String[],
    split_ratio = Any[],
    success_rate = Float64[],
    sample_size = Int[],
)

for wareh in warehouse_levels
    for diff in diff_levels
        for buffer in buffer_levels
            for heur in heuristics
                subset = filtered_df[
                    (filtered_df.wareh .== wareh) .& (filtered_df.diff .== diff) .& (filtered_df.buffer .== buffer) .& (filtered_df.heuristic .== heur),
                    :,
                ]

                if nrow(subset) > 0
                    # Calculate success rate and average split ratio
                    success_mask = is_success.(eachrow(subset))
                    successful_ratios = subset.split_ratio[success_mask]
                    total_runs = nrow(subset)
                    success_rate = sum(success_mask) / total_runs * 100

                    if length(successful_ratios) > 0
                        avg_ratio = mean(successful_ratios)
                        split_ratio = round(avg_ratio * 100; digits = 1)
                        sample_size = length(successful_ratios)
                    else
                        split_ratio = nothing
                        sample_size = 0
                    end

                    push!(
                        results,
                        (
                            wareh = wareh,
                            diff = diff,
                            buffer = buffer,
                            heuristic = heur,
                            split_ratio = split_ratio,
                            success_rate = success_rate,
                            sample_size = sample_size,
                        ),
                    )
                end
            end
        end
    end
end

# Generate the complete table
println("\n\n")
println("\\caption{Split ratio (\\%) by warehouse configuration and algorithm}")
println("\\label{tab:warehouse_full}")
println("\\begin{threeparttable}")
println("\\begin{tabular}{lll" * "r"^length(heuristics) * "}")
println("\\toprule")
print("\$|\\mathcal{K}|\$ & Dist & Cap")
for heur in heuristics
    print(" & $heur")
end
println(" \\\\")
println("\\midrule")

# All four combinations for each warehouse level
config_combinations = [(0.0, 0.0), (0.0, 0.2), (0.2, 0.0), (0.2, 0.2)]
used_a = false
used_b = false
used_c = false

for (w_idx, wareh) in enumerate(warehouse_levels)
    for (c_idx, (diff, buffer)) in enumerate(config_combinations)
        config_results = results[
            (results.wareh .== wareh) .& (results.diff .== diff) .& (results.buffer .== buffer),
            :,
        ]

        # Print warehouse number only for first configuration
        if c_idx == 1
            print("$wareh")
        else
            print(" ")
        end

        # Homogeneous/heterogeneous size distribution and exact/buffered capacity
        diff_str = diff == 0.0 ? "HO" : "HE"
        buffer_str = buffer == 0.0 ? "E" : "B"
        print(" & $diff_str & $buffer_str")

        max_sample = nrow(config_results) > 0 ? maximum(config_results.sample_size) : 0
        for heur in heuristics
            heur_data = config_results[config_results.heuristic .== heur, :]
            if nrow(heur_data) > 0
                ratio = heur_data[1, :split_ratio]
                success_rate = heur_data[1, :success_rate]

                if ratio !== nothing
                    # Mark failed runs and samples below 90% of the largest in the row
                    if success_rate < 100.0 ||
                       (heur_data[1, :sample_size] < max_sample * 0.9 && heur != "RND")
                        print(" & $ratio\$^a\$")
                        global used_a = true
                    else
                        print(" & $ratio")
                    end
                else
                    print(" & --\$^b\$")
                    global used_b = true
                end
            else
                print(" & --\$^c\$")
                global used_c = true
            end
        end
        println(" \\\\")
    end

    # Add spacing between warehouse groups except for the last one
    if w_idx < length(warehouse_levels)
        println("\\midrule")
    end
end

println("\\bottomrule")
println("\\end{tabular}")
println("\\begin{tablenotes}")
println("      \\smaller")
println(
    "      \\item \\textit{Notes.} Split ratios are percentages (lower is better). Dist denotes homogeneous (HO) or heterogeneous (HE) warehouse sizes, Cap exact (E) or buffered (B) capacity.",
)
used_a && println(
    "      \\item \$^a\$ Smaller sample: QMK runs up to 1,000 SKUs and KL up to 10,000 SKUs, where its runs end at the time limit of 900 seconds; means cover successful runs only.",
)
used_b && println("      \\item \$^b\$ No solutions found within the time limit.")
used_c && println("      \\item \$^c\$ Algorithm not evaluated for this configuration.")
println("\\end{tablenotes}")
println("\\end{threeparttable}")

# Generate detailed analysis
println("\n% Detailed Analysis by Configuration:")
println("% ===================================")

for wareh in warehouse_levels
    println("% Warehouse $wareh:")
    for (diff, buffer) in config_combinations
        config_results = results[
            (results.wareh .== wareh) .& (results.diff .== diff) .& (results.buffer .== buffer),
            :,
        ]

        if nrow(config_results) > 0
            println("%   Config ($(diff), $(buffer)):")
            for heur in heuristics
                heur_data = config_results[config_results.heuristic .== heur, :]
                if nrow(heur_data) > 0
                    ratio = heur_data[1, :split_ratio]
                    success_rate = heur_data[1, :success_rate]
                    if ratio !== nothing
                        println(
                            "%     $heur: $ratio% ($(round(success_rate, digits=1))% success)",
                        )
                    else
                        println(
                            "%     $heur: No solutions ($(round(success_rate, digits=1))% success)",
                        )
                    end
                else
                    println("%     $heur: Not tested")
                end
            end
        end
    end
    println("%")
end

# Summary table: Panel A pools each size distribution and capacity regime over all
# warehouse counts, Panel B the smallest and the largest warehouse count over all
# configurations. Each cell pools all solved instances.
used_summary_b = false
function print_summary_row(label, mask)
    cells = Dict{String,Tuple{Float64,Int}}()
    for heur in heuristics
        subset = filtered_df[mask .& (filtered_df.heuristic .== heur), :]
        successful_ratios = subset.split_ratio[is_success.(eachrow(subset))]
        if length(successful_ratios) > 0
            cells[heur] = (round(mean(successful_ratios) * 100; digits = 1), length(successful_ratios))
        end
    end
    max_sample = maximum(last, values(cells))
    print(label)
    for heur in heuristics
        if haskey(cells, heur)
            ratio, sample_size = cells[heur]
            # Mark columns with less than 90% of the largest sample in the row
            if sample_size < max_sample * 0.9 && heur != "RND"
                print(" & $ratio\$^a\$")
            else
                print(" & $ratio")
            end
        else
            print(" & \$^b\$")
            global used_summary_b = true
        end
    end
    println(" \\\\")
end

println("\n\n")
println("\\caption{Average split ratio (in \\%) by warehouse configuration}")
println("\\label{tab:warehouse_summary}")
println("\\begin{threeparttable}")
println("\\begin{tabular}{ll" * "r"^length(heuristics) * "}")
println("\\toprule")
print(" & ")
for heur in heuristics
    print(" & $heur")
end
println(" \\\\")
println("\\midrule")
println(
    "\\multicolumn{$(length(heuristics) + 2)}{l}{\\textit{Panel A: Size distribution and capacity regime (mean over $(first(warehouse_levels)) to $(last(warehouse_levels)) warehouses)}} \\\\",
)
println("\\midrule")
for (diff, buffer) in config_combinations
    diff_str = diff == 0.0 ? "HO" : "HE"
    buffer_str = buffer == 0.0 ? "E" : "B"
    print_summary_row(
        "$diff_str & $buffer_str", (filtered_df.diff .== diff) .& (filtered_df.buffer .== buffer)
    )
end
println("\\midrule")
println(
    "\\multicolumn{$(length(heuristics) + 2)}{l}{\\textit{Panel B: Number of warehouses (mean over all configurations)}} \\\\",
)
println("\\midrule")
for wareh in (first(warehouse_levels), last(warehouse_levels))
    print_summary_row("\$|\\mathcal{K}| = $wareh\$ & ", filtered_df.wareh .== wareh)
end
println("\\bottomrule")
println("\\end{tabular}")
println("\\begin{tablenotes}")
println("      \\smaller")
println(
    "      \\item \\textit{Notes.} Split ratios as percentages (split parcels/test orders \$\\times\$ 100) are shown for each algorithm (lower is better). HO/HE denotes homogeneous/heterogeneous warehouse sizes, E/B exact/buffered capacity.",
)
println(
    "      \\item \$^a\$ Smaller sample: QMK runs up to 1,000 SKUs and KL up to 10,000 SKUs, where its runs end at the time limit of 900 seconds; means cover successful runs only. Cells pool all solved instances and can deviate from averages over Table~\\ref{tab:warehouse_full}.",
)
used_summary_b && println("      \\item \$^b\$ Algorithm not evaluated for this configuration.")
println("\\end{tablenotes}")
println("\\end{threeparttable}")
