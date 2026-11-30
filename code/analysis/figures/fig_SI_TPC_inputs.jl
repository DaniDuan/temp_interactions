## SI robustness figure: TPCs of effective interactions under constant, leaching and chemostat supply, without and with leakage
## (left block L = 0, right block L = 0.3; the constant L = 0.3 row is the main run)
include(joinpath(@__DIR__, "tpc_panels.jl"))
blocks = [("Without Leakage", ["nol_const", "nol_leach", "nol_chemo"]), ("With Leakage (L = 0.3)", ["main", "leach", "chemo"])]
row_names = ["Constant Resource", "Leaching Resource", "Chemostat Resource"]
letters = 'a':'i'
for (title, sets) in blocks
    f = Figure(fontsize = 30, size = (1800, 1900));
    for (r, s) in enumerate(sets)
        Label(f[r, 0], row_names[r], fontsize = 45, rotation = pi/2, tellheight = false)
        tpc_row!(f, r, tpc_data(s); labels = Tuple("($(letters[3(r-1)+c]))" for c in 1:3), first_row = true)
    end
    Label(f[0, 1:3], title, fontsize = 55, font = :bold, tellwidth = false)
    display(f)
    save_fig("TPCα_inputs_" * (occursin("Without", title) ? "nol" : "L03"), f)
end
