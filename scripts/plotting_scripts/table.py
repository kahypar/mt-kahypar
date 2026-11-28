import pandas as pd

df = pd.read_csv("parameter-tuning_combi_table.csv")

Display_names = {
    "greedy": "Greedy",
    "no_localFM": "Incremental Refiner",
    "only_localFM": "Localized FM",
    "repartition": "Static Repartition",
    "greedy_vcycle_5": "Greedy + V-cycle 5\\%",
    "greedy_vcycle_10": "Greedy + V-cycle 10\\%",
    "vcycle_5": "Localized FM + V-cycle 5\\%",
    "vcycle_10": "Localized FM + V-cycle 10\\%"
}

df["strategy"] = df["strategy"].map(Display_names)

latex = r"""
\begin{tabular}{l|rr|rr|rr}
\toprule 
         & \multicolumn{2}{c|}{Mixed} & \multicolumn{2}{c|}{Random Walk} & \multicolumn{2}{c}{Remove then Add} \\
Strategy & Connectivity & Time [s] & Connectivity & Time [s] & Connectivity & Time [s] \\
\midrule
"""

for strategy in ["Incremental Refiner", "Localized FM", "Localized FM + V-cycle 10\\%", "Localized FM + V-cycle 5\\%", "Greedy", "Greedy + V-cycle 10\\%", "Greedy + V-cycle 5\\%", "Static Repartition"]:
    if strategy == "Greedy":
        latex += "\\midrule\n"
    latex += f"{strategy}"
    for changelist in ["Mixed", "Random Walk", "Remove then Add"]:
        km1 = df[(df["changelist"] == changelist) & (df["strategy"] == strategy)]["km1"].values[0]
        time = df[(df["changelist"] == changelist) & (df["strategy"] == strategy)]["time"].values[0]
        if strategy == "Static Repartition":
            latex += f" & \\num{{{km1:.0f}}} & \\num{{{round(time)}}}"
        else:
            latex += f" & \\num{{{km1:.0f}}} & \\num{{{time:.2f}}}"
    latex += "\\\\\n"

latex += r"""
\bottomrule
\end{tabular}
"""

with open("../../benchmark_results/plots/parameter-tuning_combi_table.tex", "w") as f:
    f.write(latex)

print("LaTeX table (table 2) saved to: benchmark_results/plots/parameter-tuning_combi_table.tex")