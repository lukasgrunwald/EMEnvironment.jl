#=
Minimal script showing how to use the surface mode PDOS. Bare SI inputs: frequencies in 1/s,
dipole distance z in m.
=#
using PConv
using EMEnvironment
@plot_setup :std

wLO, wTO = 32.04e12, 7.92e12
pdos = PdosSurfaceParallel(wLO, wTO; prefactor = 1.0, omega_squared = false) # ρ_surf / ρ_0

_, wInf = support(pdos)
surface_frequency(pdos)
l0 = surface_wavelength(wLO, wTO)

w = range(wTO, wInf; length = 10_001)

plt.close()
GC.gc()

fig, ax = plt.subplots(dpi = 300)
ax.set_yscale("log")

for z in (0.1, 0.01, 0.001) .* l0
    ax.plot(w ./ 1e12, pdos.(w, z))
end
ax.axvline(wInf / 1e12; color = "black")

plt.show()
