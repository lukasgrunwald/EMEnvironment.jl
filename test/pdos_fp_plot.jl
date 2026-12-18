#=
Visual comparison of the Fabry-Perot PDOS at the cavity center: analytical (closed form)
pdos(ω) against numerical (mode sum) pdos(ω, z = 1/2), in plane (∥) and out of plane (⊥).
=#
using PConv
using EMEnvironment
@plot_setup :paper

# ————————————————————————————————————— Evaluate PDOS ———————————————————————————————————— #

# prefactor = wc = 1: ω in units of ωc, pdos in units of rho_0 ωc²
pdos   = (PdosFabryPerotParallel(1.0; prefactor = 1.0), PdosFabryPerotOrthogonal(1.0; prefactor = 1.0))
vacuum = PdosVacuum(1 / 3) # large-ω limit of both orientations: ω² / 3
titles = (L"{\rm in~plane}~\rho_\parallel", L"{\rm out~of~plane}~\rho_\perp")

z     = 0.5                # cavity center, z = z_phys / d
x     = 0.0:1e-3:8.0       # ω / ωc
x_num = 0.0:0.1:8.0        # sparse grid for the numerical markers

pdos_ana = [p.(x) for p in pdos]
pdos_num = [p.(x_num, z) for p in pdos]
Δpdos    = [p.(x) .- p.(x, z) for p in pdos]

# ——————————————————————————————————————— Plotting ——————————————————————————————————————— #

colors = sns.color_palette("Set1")

plt.close()
fig, ax = plt.subplots(; nrows = 2, ncols = 2, figsize = (14CM, 8CM), layout = "constrained",
                       sharex = true, gridspec_kw = Dict("height_ratios" => [1, 0.45]))

for i in 1:2
    ax[1, i].plot(x, vacuum.(x); c = "gray", ls = "--", lw = 0.8, zorder = 0, label = L"\omega^2 / 3")
    ax[1, i].plot(x, pdos_ana[i]; c = colors[i], lw = 1.0, label = L"{\rm analytical}~\rho(\omega)")
    ax[1, i].plot(x_num, pdos_num[i]; ls = "None", marker = "o", ms = 2.5, mfc = "none", mec = "black",
                  mew = 0.6, label = L"{\rm numerical}~\rho(\omega, d/2)")
    ax[1, i].set_xlim(extrema(x)...)
    ax[1, i].set_ylim(0, )
    ax[1, i].set_title(titles[i]; fontsize = 8)
    ax[1, i].legend(; loc = "upper left", fontsize = 6)

    ax[2, i].axhline(0; lw = 0.7, color = "gray", zorder = 0)
    ax[2, i].plot(x, Δpdos[i]; c = colors[i], lw = 0.8)
    ax[2, i].ticklabel_format(; axis = "y", style = "sci", scilimits = (0, 0))
    ax[2, i].set_xlabel(L"\omega / \omega_{\rm c}")
end
ax[1, 1].set_ylabel(L"\rho~[\rho_0 \omega_{\rm c}^2]")
ax[2, 1].set_ylabel(L"\rho(\omega) - \rho(\omega, d/2)")

for (a, label) in zip((ax[1, 1], ax[1, 2]), (L"\rm (a)", L"\rm (b)"))
    a.annotate(label; xy = (0.97, 0.05), xycoords = "axes fraction", ha = "right", va = "bottom", fontsize = 8)
end
for (a, label) in zip((ax[2, 1], ax[2, 2]), (L"\rm (c)", L"\rm (d)"))
    a.annotate(label; xy = (0.02, 0.95), xycoords = "axes fraction", ha = "left", va = "top", fontsize = 8)
end

# plt.savefig("photonic_density_comparison.pdf")
plt.show()

##
using PConv
