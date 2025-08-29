# Activate environment in current directory
import Pkg;
Pkg.activate(".");

# Run this once, to install necessary packages:
# Pkg.add(["ComplexMixtures", "PDBTools", "Plots", "LaTeXStrings"])

# Load packages
using ComplexMixtures
using PDBTools
using Plots, Plots.Measures
using LaTeXStrings


# The example output file is available at:
# 
# Load PDB file of the system
atoms = readPDB("./system.pdb")

# Select the protein and the GLYC molecules
protein = select(atoms, "resname TRP")
glyc = select(atoms, "resname SBT")

# Setup solute and solvent structures
solute = AtomSelection(protein, nmols=8)
solvent = AtomSelection(glyc, nmols=1)

# Path to the trajectory file
trajectory_file = "./traj_trp-sbt.dcd"

# Run mddf calculation, and save results
#trajectory = Trajectory(trajectory_file, solvent, solute)
trajectory = Trajectory(trajectory_file,solute, solute)
results = mddf(trajectory, Options(bulk_range=(10.0, 15.0)))
save(results, "trp-sbt_results.json")
println("Results saved to trp-sbt_results.json")

#
# Produce plots
#
# Default options for plots 
Plots.default(
    fontfamily="Computer Modern",
    linewidth=2,
    framestyle=:box,
    label=nothing,
    grid=false
)


#
# The complete MDDF and the Kirkwood-Buff Integral
#
plot(layout=(1, 2))
# plot mddf
plot!(results.d, results.mddf,
    xlabel=L"r/\AA",
    ylabel="MDDF",
    tickfont=font(15, "Arial",:bold),
    subplot=1
)
#
# The complete MDDF and the Kirkwood-Buff Integral
#
#plot(layout=(1, 2))
# plot mddf
#plot!(results.d, results.mddf,
#    xlabel=L"r/\AA",
#    ylabel="mddf",
#    subplot=1
#)
hline!([1], linestyle=:dash, linecolor=:gray, subplot=1)
# plot KB integral
plot!(results.d, results.kb / 1000, #to L/mol
    xlabel=L"r/\AA",
    ylabel=L"G_{sbt-trp}/\mathrm{L~mol^{-1}}",
    subplot=2
)
# size and margin
plot!(size=(800, 300), margin=4mm,dpi=1000)
savefig("./mddf_test.png")
println("Created plot mddf.png")

#
# Atomic contributions to the MDDF
#
#hydroxyls = ["O1", "O2", "O3", "H1", "H2", "H3"]
#aliphatic = ["C1", "C2", "HA", "HB", "HC", "HD"]
#hydr_contrib = contributions(results, SolventGroup(hydroxyls))
#aliph_contrib = contributions(results, SolventGroup(aliphatic))

#plot(results.d, results.mddf,
#    xlabel=L"r/\AA",
#    ylabel="mddf",
#    size=(600, 400)
#)
#plot!(results.d, hydr_contrib, label="Hydroxyls")
#plot!(results.d, aliph_contrib, label="Aliphatic chain")
#hline!([1], linestyle=:dash, linecolor=:gray)
#savefig("./mddf_atom_contrib.png")
#println("Created plot mddf_atom_contrib.png")
