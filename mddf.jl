# Activate environment in current directory
import Pkg;
Pkg.activate(".");

# Run this once, to install necessary packages:
#Pkg.add(["ComplexMixtures", "PDBTools", "Plots", "LaTeXStrings"])


# Load packages
using ComplexMixtures
using PDBTools
using Plots, Plots.Measures
using LaTeXStrings

# The example output file is available at:
# 
# Load PDB file of the system
atoms1 = readPDB("./system.pdb")


# Select the protein and the GLYC molecules
protein1 = select(atoms1, "resname TRP")

glyc = select(atoms1, "resname SBT")
water = select(atoms1, "resname SOL")

# Setup solute and solvent structures
solute = AtomSelection(protein1, nmols=8)
solvent = AtomSelection(glyc, nmols=1)
solvent_h2o = AtomSelection(water, nmols=3959)

# Path to the trajectory file
trajectory_file1 = "./traj_trp-sbt.dcd"

# Run mddf calculation, and save results
trajectory1 = Trajectory(trajectory_file1, solvent, solute)
results1 = mddf(trajectory1, Options(bulk_range=(10.0, 20.0)))
save(results1, "trp-sbt_results.json")
println("Results saved to trp-sbt_results.json")

#
# Produce plots
#
# Default options for plots 
Plots.default(
    fontfamily="Computer Modern",
    linewidth=3,
    framestyle=:box,
    label=nothing,
    grid=false
)


# The complete MDDF and the Kirkwood-Buff Integral
#
plot(layout=(1, 1))
# vline!([1.65], color=:blue, linestyle=:dash, label="Cutoff at 1.70 Å")
# vline!([2.45], color=:blue, linestyle=:dash, label="Cutoff at 2.40 Å")
# Set border line width
border_line_width = 3

# Adjust the border line widths by setting framestyle and framelinewidth
plot!(framestyle=:box, framelinewidth=border_line_width)
# plot mddf
plot!(results1.d, results1.mddf,
    xlabel=L"r/\AA",
    ylabel="MDDF",
    xlims= (0,15),
    ylims= (0,50),
    xtickfont=font(15, "Arial", :bold),
    ytickfont=font(15, "Arial", :bold),
    #guidefont=font(10, "Arial", :bold),
    guidefont=font(14, "Arial"),
    framestyle=:box,
    linewidth=3,
    legend=true,
    tickfont=font(20, "Arial",:bold),
    title="Minimum-Distance Distribution Function",
    grid=false,
    subplot=1
)

plot(layout=(1, 1))
# plot mddf
plot!(results1.d, results1.rdf,
    xlabel=L"r/\AA",
    ylabel="RDF",
    tickfont=font(15, "Arial",:bold),
    subplot=1
)

plot(layout=(1, 1))
# plot mddf
plot!(results1.d, results1.kb_rdf,
    xlabel=L"r/\AA",
    ylabel="RDF",
    tickfont=font(15, "Arial",:bold),
    subplot=1
)

# size and margin
plot!(size=(500, 400), margin=4mm,dpi=1000)
savefig("./MDDF.png")
println("Created plot mddf.png")


#The complete MDDF and the Kirkwood-Buff Integral

plot(layout=(1, 1))
#plot mddf
plot!(results1.d, results1.mddf,
   xlabel=L"r/\AA",
   ylabel="mddf",
   subplot=1
)
# plot!(results1.d,results1.coordination_number, 
#     yaxis="Coordination number", 
#     linewidth=2, label=nothing, color=2
# )

hline!([1], linestyle=:dash, linecolor=:gray, subplot=1)
# plot KB integral
plot!(results1.d, results1.kb / 1000, #to L/mol
    xlabel=L"r/\AA",
    ylabel=L"G_{ta-trp}/\mathrm{L~mol^{-1}}",
    subplot=1
)

hline!([1], linestyle=:dash, linecolor=:gray, subplot=1)
# plot KB integral
#vline!([1.8], color=:blue, linestyle=:dash, label="Cutoff at 1.8 Å")

plot!(results1.d, results1.kb / 1000, #to L/mol
    xlabel=L"r/\AA",
    ylabel=L"G_{ta-trp}/\mathrm{L~mol^{-1}}",
    xlims= (0,15),
    # ylims= (-10,45),
    xtickfont=font(15, "Arial", :bold),
    ytickfont=font(15, "Arial", :bold),
    #guidefont=font(10, "Arial", :bold),
    guidefont=font(14, "Arial"),
    framestyle=:box,
    linewidth=2,
    legend=true,
    tickfont=font(20, "Arial",:bold),
    subplot=1
)

# size and margin
plot!(size=(500, 400), margin=4mm,dpi=1000)
savefig("./MDDF_KB_ta-trp1.png")
println("Created plot mddf.png")


