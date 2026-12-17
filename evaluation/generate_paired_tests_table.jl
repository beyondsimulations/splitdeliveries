using Pkg
Pkg.activate("splitdeliveries")
using CSV, DataFrames, Statistics, Printf

# Read the CSV file from the results folder (optional first argument)
folder = get(ARGS, 1, "results")
df = CSV.read("$folder/overall_results.csv", DataFrame)

# Paired comparison of CHI with each scalable competitor on the dependency-bearing
# structures (MD, HD), per storage mode. A pair evaluates both heuristics on the
# identical generated dataset and configuration.
weight_modes = ["uniform", "frequency", "random"]
weight_labels = Dict(
    "uniform" => "Uniform storage requirements",
    "frequency" => "Frequency-proportional storage requirements",
    "random" => "Random storage requirements",
)
competitors = ["GS", "BS", "GP", "GO", "EMCI"]
instance = [:dependency, :skus, :wareh, :diff, :buffer, :weight_mode, :benchiter, :orders]

df = df[startswith.(df.dependency, "MD") .| startswith.(df.dependency, "HD"), :]
df.split_ratio = df.parcel_test ./ (df.orders .* (1 .- df.train_test))

# Two-sided exact sign test: ties are dropped, and the p-value is twice the binomial
# probability of at most min(wins, losses) successes in wins + losses fair trials.
function sign_test(wins, losses)
    n = wins + losses
    tail = sum(binomial(big(n), k) for k in 0:min(wins, losses))
    return min(big(1.0), 2 * tail / big(2)^n)
end

# p-values below 0.001 as the smallest power of ten they fall below
format_p(p) = p < 0.001 ? "\$<10^{-$(floor(Int, -log10(p)))}\$" : @sprintf("%.3f", p)

chi = df[df.mode .== "CHI_1.0e-5", vcat(instance, :split_ratio)]
results = DataFrame(;
    weight_mode = String[],
    heuristic = String[],
    n = Int[],
    wins = Int[],
    losses = Int[],
    mean = Float64[],
    median = Float64[],
    sd = Float64[],
    p = BigFloat[],
)

println("Paired comparison of CHI on the dependency-bearing structures:")
println("="^60)

for wm in weight_modes
    for heur in competitors
        other = df[(df.mode .== heur) .& (df.weight_mode .== wm), vcat(instance, :split_ratio)]
        pairs = innerjoin(
            chi, other; on = instance, renamecols = "_chi" => "_other", validate = (true, true)
        )
        # Paired differences (competitor minus CHI) in pp of split ratio
        d = (pairs.split_ratio_other .- pairs.split_ratio_chi) .* 100
        wins, losses = count(d .> 0), count(d .< 0)
        p = sign_test(wins, losses)
        push!(results, (wm, heur, length(d), wins, losses, mean(d), median(d), std(d), p))
        println(
            "$wm $heur: $(nrow(other)) competitor rows, $(length(d)) pairs, ties $(length(d) - wins - losses), p = $(@sprintf("%.3e", p))",
        )
    end
end

# Holm correction across all comparisons
m = nrow(results)
holm = maximum((m - j + 1) * p for (j, p) in enumerate(sort(results.p)))
println("largest Holm-adjusted p-value over $m comparisons: $(@sprintf("%.3e", min(holm, 1)))")
# The note states the Holm result only if every adjusted p-value stays below 0.05
holm_sentence = ""
if holm < 0.05
    holm_sentence = " A Holm correction across all $m comparisons leaves every conclusion unchanged \\citep{holmSimpleSequentiallyRejective1979}."
else
    println("largest Holm-adjusted p-value not below 0.05: the note omits the Holm sentence")
end

thousands(x) = replace(string(x), r"(?<=\d)(?=(\d{3})+(?!\d))" => ",")

# Display the table
println("\n\n")
println(
    "\\caption{Paired comparison of CHI with each scalable competitor on the dependency-bearing structures}",
)
println("\\label{tab:paired_tests}")
println("\\begin{threeparttable}")
println("\\begin{tabular}{lrrrrrrl}")
println("\\toprule")
println(" & \$n\$ & Wins & Losses & Mean & Median & SD & \$p\$ \\\\")

for wm in weight_modes
    println("\\midrule")
    println("\\multicolumn{8}{l}{\\textit{$(weight_labels[wm])}} \\\\")
    println("\\midrule")
    for row in eachrow(results[results.weight_mode .== wm, :])
        println(
            "$(row.heuristic) & $(thousands(row.n)) & $(thousands(row.wins)) & $(thousands(row.losses)) & ",
            @sprintf("%.2f & %.2f & %.2f", row.mean, row.median, row.sd),
            " & $(format_p(row.p)) \\\\",
        )
    end
end

println("\\bottomrule")
println("\\end{tabular}")
println("\\begin{tablenotes}")
println("      \\smaller")
println(
    "      \\item \\textit{Notes.} Each row compares \\code{CHI} with one competitor over all instances of the dependency-bearing structures (\\code{MD}/\\code{HD}). A pair evaluates both heuristics on the identical generated dataset and configuration. Wins (losses) count instances on which \\code{CHI} attains the strictly lower (higher) test split ratio. The remainder are ties. Mean, median, and SD describe the paired differences (competitor minus \\code{CHI}) in pp of split ratio. \$p\$ is the two-sided exact sign-test \$p\$-value for the null hypothesis that either heuristic is equally likely to attain the lower split ratio.$holm_sentence",
)
println("\\end{tablenotes}")
println("\\end{threeparttable}")
