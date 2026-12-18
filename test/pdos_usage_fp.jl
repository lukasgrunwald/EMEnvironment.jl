#=
Minimal script showing how to use the interface of the PDOS
=#
using PConv
using EMEnvironment

@plot_setup :std

Γ0, wc = 1.0, 1.0
add_quadratic = true
pdos_par = PdosFabryPerotParallel(Γ0, wc, add_quadratic)
pdos_ort = PdosFabryPerotOrthogonal(Γ0, wc, add_quadratic)

x = 0.0:1e-3:8.0

plt.close()
GC.gc()

fig, ax = plt.subplots(dpi = 300)

ax.axhline(1 / 3; color = "black")
ax.plot(x, pdos_par.(x))
ax.plot(x, pdos_par.(x, 1 / 2); ls = "--", color = "grey")

ylim = ax.get_ylim()

ax.plot(x, pdos_ort.(x))
ax.plot(x, pdos_ort.(x, 1 / 2); ls = "--", color = "grey")

ax.set_ylim(ylim...)

plt.show()
