## Fig. 2 (TPCs of effective interactions; TPCα_rho_v5 layout) for one run set: SET = "main", "rho0" or "rho1"
include(joinpath(@__DIR__, "tpc_panels.jl"))
D = tpc_data(SET)
f = Figure(fontsize = 30, size = (1800, 700));
tpc_row!(f, 1, D)
f
save_fig("TPCα_$(SET)", f)
