## Empirical thermal performance curves of bacterial growth and respiration (Smith et al. 2019, 2021 data), used to set the trait
## distributions in temp.jl and for the SI figure of the empirical distributions of B0 and E of growth rate.
## Prints: the median carbon use efficiency and the mean and median log respiration rate at Tr = 10 °C (aerobic_tpc_data.csv, strains with
## more than 3 temperatures before both peaks), and the mean, median and standardised variance of E and log B0 of growth and respiration and
## their correlation (summary.csv). Saves ../results/figures/density_growth_B0.pdf and density_growth_E.pdf.
## Data: ../data/smith/aerobic_tpc_data.csv (Smith et al. 2021, Systematic variation in the temperature dependence of bacterial carbon
## use efficiency) and ../data/smith/summary.csv (Smith et al. 2019, Community-level respiration of prokaryotic microbes may rise with
## global warming). usage (from code/): Rscript analysis/empirical_B0_E.R
library(ggplot2)

k = 0.0000862 # Boltzmann constant (eV/K)
Schoolfield = function(Temp, B0, T_pk, Ea, E_D, Tr) {
  return(B0*exp(-Ea*(1/Temp-1/Tr)/k)/(1+(Ea/(E_D-Ea))*exp(E_D*(1/T_pk-1/Temp)/k)))
}
fig_dir = Sys.getenv("FIG_DIR", "../results/figures/"); dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)   # FIG_DIR: optional other output folder

###### growth and respiration of the same strains (Smith et al. 2021), fitted with Tr = 0 °C ######
data = read.csv("../data/smith/aerobic_tpc_data.csv")
data = data[-which(data$temps_before_peak_resp<=3 | data$temps_before_peak_growth<=3),]
res_data = data.frame(Ea = data$E_resp, B0 = data$B0_resp, E_D = data$E_D_resp, T_pk = data$Tpk_resp)
grow_data = data.frame(Ea = data$E_growth, B0 = data$B0_growth, E_D = data$E_D_growth, T_pk = data$Tpk_growth)
## rates at Tr = 10 °C
Bm = Schoolfield(283.15, res_data$B0, res_data$T_pk, res_data$Ea, res_data$E_D, 273.15)
G = Schoolfield(283.15, grow_data$B0, grow_data$T_pk, grow_data$Ea, grow_data$E_D, 273.15)
CUE10 = G/(G+Bm)
cat("strains:", nrow(data), "\n")
cat("median CUE at 10 °C:", median(CUE10), "\n")
cat("log respiration rate at 10 °C: mean", mean(log(Bm)), " median", median(log(Bm)), "\n")

###### growth and respiration rates across studies (Smith et al. 2019), fitted with Tr = 10 °C ######
summ = read.csv("../data/smith/summary.csv")
s_data = summ[summ$source == "growth", ]
m_data = summ[summ$source == "res", ]
for (x in list(list("growth", s_data), list("respiration", m_data))) {
  d = x[[2]]
  cat(x[[1]], " (n = ", nrow(d), "): E mean ", mean(d$E), ", median ", median(d$E), ", var(E)/mean(E) ", var(d$E)/mean(d$E),
      "; log B0 mean ", mean(log(d$B0_ss)), ", median ", median(log(d$B0_ss)),
      ", var(log B0)/|mean(log B0)| ", var(log(d$B0_ss))/abs(mean(log(d$B0_ss))), "; cor(log B0, E) ", cor(log(d$B0_ss), d$E), "\n", sep = "")
}

###### SI figure: empirical distributions of B0 and E of growth rate ######
p <- ggplot(s_data, aes(x = B0_ss)) +
  geom_density(fill = "#E5ACA5", alpha = 0.5) +
  labs(tag = "(a)",title = "Empirical growth rate", x = expression(B[0]), y = "Probability Density") +
  theme_bw() + theme(panel.background = element_blank(), text = element_text(size = 50))
ggsave(paste0(fig_dir, "density_growth_B0.pdf"), plot = p, width = 16, height = 12)

p <- ggplot(s_data, aes(x = E)) +
  geom_density(fill = "#B7CAB7", alpha = 0.5) +
  labs(tag = "(b)",title = "Empirical growth rate", x = "E", y = "Probability Density") +
  theme_bw() + theme(panel.background = element_blank(), text = element_text(size = 50))
ggsave(paste0(fig_dir, "density_growth_E.pdf"), plot = p, width = 16, height = 12)
cat("saved", paste0(fig_dir, "density_growth_B0.pdf"), "and", paste0(fig_dir, "density_growth_E.pdf"), "\n")
