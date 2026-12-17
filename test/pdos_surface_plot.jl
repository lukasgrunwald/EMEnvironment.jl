#=
Parity check of the surface-mode implementation (src/pdos_surface.jl) against the original code
(Resumation.jl/surface_modes/surface_modes.jl), reproduced verbatim in module Reference below.

Reproduces the dispersion plot (Resumation.jl/production_plots/surface_dispersion.jl) and the
analytical surface PDOS (panel (b) of Resumation.jl/production_plots/pdos_surface.jl). The new
implementation is drawn as lines, the reference as markers; the lower rows show the difference.

Intended deviations from the original:
    - no damping Γ in the dielectric function
    - pdos is 0 at ω = w_∞ and where |ε| ≤ 1 by rounding just below it (the original can
      give 0 / 0 or call sqrt with a negative argument there)
    - scalar functions only, vectors via broadcasting
=#
using PConv
using EMEnvironment
using Test
@plot_setup :paper

const E = EMEnvironment

# ——————————————————————————————————— Reference code ——————————————————————————————————— #

module Reference
const consts = (c = 299_792_458.0,) # SciPy.constants.c

"""Lorenzian Dieclectric functions"""
ε(w, wLO, wTO, epsInf = 1.0, Γ = 0.0) = epsInf * (wLO^2 - Γ^2 - w^2) / (wTO^2 - w^2 - Γ^2)

"""Asymptotic frequency ω_∞"""
w_∞(wLO, wTO, epsInf = 1.0) = sqrt(epsInf * wLO^2 + wTO^2) / sqrt(epsInf + 1)

"""Characteristic length scale of the system"""
λ_0(wLO, wTO, epsInf = 1.0) = 2π * consts.c / w_∞(wLO, wTO, epsInf)

function dispersion_polariton(sgn, wq, wLO, wTO)
    _sqrt = @. sqrt((wq^2 + wLO^2)^2 - 4 * wq^2 * wTO^2)
    w²_dispersion = @. (wq^2 + wLO^2 + sgn * _sqrt) / 2

    return sqrt.(w²_dispersion)
end

function dispersion_polariton_surface(wq, wLO, wTO)
    _sqrt = @. sqrt(wLO^4 + 4 * wq^4 - 4 * wq^2 * wTO^2 )
    w²_dispersion = @. (wLO^2 + 2 * wq^2 - _sqrt) / 2

    return sqrt.(w²_dispersion)
end

function hopfield_factor(omega, wLO, wTO, epsInf=1.0)
    frac = (wLO^2 - wTO^2) / (wTO^2 - omega^2)^2
    return epsInf * (1 + wTO^2 * frac)
end

function pdos_parallel_original(omega::Number, z, wLO, wTO, epsInf = 1.0, Γ = 0.0)
    if omega <= wTO || omega > w_∞(wLO, wTO, epsInf)
        return 0.0
    end

    epsAbs = abs(ε(omega, wLO, wTO, epsInf, Γ))
    normPrefac = hopfield_factor(omega, wLO, wTO, epsInf)

    fac1 = π / sqrt(1 - 1 / epsAbs)^3
    fac2 = sqrt(epsAbs) / (epsAbs + normPrefac / epsAbs)
    expFac = exp(-2 * omega * z / (consts.c * sqrt(epsAbs - 1)))
    diffExtraFac = 1 + (1 / epsInf) * omega^2 / (1 - 1 / epsAbs) * (wLO^2 - wTO^2) / (wLO^2 - omega^2)^2

    return 3 / 2 * fac1 * fac2 * expFac * diffExtraFac * 1 / (1 + epsAbs)
end

function pdos_parallel(omega::Number, z, wLO, wTO, epsInf = 1.0)
    if omega <= wTO || omega > w_∞(wLO, wTO, epsInf)
        return 0.0
    end

    eps_abs = abs(ε(omega, wLO, wTO, epsInf))
    exp_fac = exp(-2 * omega * z / (consts.c * sqrt(eps_abs - 1)))
    eps_prod = (1 + eps_abs) * sqrt(eps_abs) * sqrt(1 - 1 / eps_abs)^5

    return 3π / 2 * exp_fac / eps_prod
end

function pdos_parallel(w_vec::AbstractVector, z, wLO, wTO, epsInf = 1.0)
    pdos_ana = Vector{Float64}(undef, length(w_vec))
    for i in eachindex(w_vec)
        pdos_ana[i] = pdos_parallel(w_vec[i], z, wLO, wTO, epsInf)
    end

    return pdos_ana
end
end # module Reference

const R = Reference

# ———————————————————————————————————— Parity tests ———————————————————————————————————— #

@testset "surface modes: parity with original code" begin
    rtol = 1e-12

    for _ in 1:1000
        _ws = rand(1:1e-3:100, 2)
        wTO, wLO = minimum(_ws) * 1e12, maximum(_ws) * 1e12
        wTO == wLO && continue
        epsInf = rand(0.1:1e-3:5)
        wInf = R.w_∞(wLO, wTO, epsInf)

        @test isapprox(E.surface_frequency(wLO, wTO, epsInf), wInf; rtol)
        @test isapprox(E.surface_wavelength(wLO, wTO, epsInf), R.λ_0(wLO, wTO, epsInf); rtol)

        # inside and outside the band (wTO, w_∞)
        w_vec = [range(0, 1.2wLO; length = 101); range(wTO, wInf; length = 102)[2:(end - 1)]]
        z = rand(1e-10:1e-10:1e-6)

        @test isapprox(E.dielectric_lorentz.(w_vec, wLO, wTO, epsInf), R.ε.(w_vec, wLO, wTO, epsInf); rtol)

        p_dimless = E.PdosSurfaceParallel(wLO, wTO; epsInf, prefactor = 1.0, omega_squared = false)
        p_full = E.PdosSurfaceParallel(wLO, wTO; epsInf)
        ref = R.pdos_parallel(w_vec, z, wLO, wTO, epsInf)

        @test isapprox(p_dimless.(w_vec, z), ref; rtol)
        @test isapprox(p_dimless.(w_vec, z), R.pdos_parallel_original.(w_vec, z, wLO, wTO, epsInf); rtol)
        @test isapprox(p_full.(w_vec, z), E.rho_0 .* w_vec .^ 2 .* ref; rtol)
        @test isapprox(p_full.(w_vec[2:end], z) ./ PdosVacuum().(w_vec[2:end]), ref[2:end]; rtol) # ω > 0

        @test all(isapprox.(support(p_full), (wTO, wInf); rtol))
        @test isapprox(breakpoints(p_full), [0, wTO, wInf]; rtol)
        @test isapprox(pdos_scale(p_full), E.rho_0 * wInf^2; rtol)

        # intended deviation: 0 at and (by rounding) just below w_∞, where the original
        # can give sqrt(< 0) or 0 / 0
        w_edge = support(p_full)[2]
        @test p_full(w_edge, z) == 0
        @test all(isfinite, p_full.(prevfloat.(w_edge, 0:50), z))
        @test all(isfinite, p_full.(prevfloat.(wInf, 0:50), z))
    end

    # dispersions, epsInf = 1 only
    for _ in 1:100
        _ws = rand(1:1e-3:100, 2)
        wTO, wLO = minimum(_ws) * 1e12, maximum(_ws) * 1e12
        wq = range(0, 3wLO; length = 1001)

        for sgn in (+1, -1)
            @test isapprox(E.dispersion_polariton.(sgn, wq, wLO, wTO), R.dispersion_polariton(sgn, wq, wLO, wTO); rtol)
        end
        wqs = filter(x -> x > wTO, wq)
        @test isapprox(E.dispersion_polariton_surface.(wqs, wLO, wTO), R.dispersion_polariton_surface(wqs, wLO, wTO); rtol)
    end
end

# ———————————————————————————————————— Dispersion plot ——————————————————————————————————— #

# All frequencies in THz, as in surface_dispersion.jl (the dispersions are unit agnostic)
wq  = 0.0:1e-3:6
wLO = 3
wTO = 1
wInf = E.surface_frequency(wLO, wTO)

wqs = filter(x -> x > wTO, wq)
branches = (
    (wq,  E.dispersion_polariton.(+1, wq, wLO, wTO),     R.dispersion_polariton(+1, wq, wLO, wTO)),
    (wq,  E.dispersion_polariton.(-1, wq, wLO, wTO),     R.dispersion_polariton(-1, wq, wLO, wTO)),
    (wqs, E.dispersion_polariton_surface.(wqs, wLO, wTO), R.dispersion_polariton_surface(wqs, wLO, wTO)),
)

colors = sns.color_palette("Set1")
branch_colors = (colors[2], colors[2], colors[1])

plt.close()
fig, ax = plt.subplots(; nrows = 2, figsize = (8.5CM, 8CM), layout = "constrained", sharex = true,
                       gridspec_kw = Dict("height_ratios" => [1, 0.35]))

ax[1].plot(wq, wq; lw = 0.7, color = "gray", ls = "--")
for ((k, w_new, w_ref), c) in zip(branches, branch_colors)
    ax[1].plot(k, w_new; lw = 0.7, color = c)
    ax[1].plot(k[1:150:end], w_ref[1:150:end]; ls = "None", marker = "o", ms = 2, mfc = "none", mec = "black", mew = 0.4)
    ax[2].plot(k, w_new .- w_ref; lw = 0.7, color = c)
end
ax[1].plot([], []; ls = "None", marker = "o", ms = 2, mfc = "none", mec = "black", mew = 0.4, label = "original")

ax[1].axhline(wInf; color = "black", lw = 0.4)
ax[1].fill_between(wq; y1 = wTO, y2 = wLO, color = "oldlace", alpha = 1.0)

ax[1].set_xlim(wq[1], wq[end])
ax[1].set_ylim(wq[1], wq[end])
ax[1].set_ylabel(L"$\omega(|k|)$")
ax[1].set_yticks([0.0, wTO, wInf, wLO])
ax[1].set_yticklabels([L"$0$", L"$\omega_{\rm TO}$", L"$\omega_{\infty}$", L"$\omega_{\rm LO}$"])

ax[1].text(0.1 * wTO, 1.5 * wLO, L"$\varepsilon(\omega) > 0$"; fontsize = 8)
ax[1].text(1.3 * wLO, 0.3 * wTO, L"$\varepsilon(\omega) > 0$"; fontsize = 8)
ax[1].text(1.3 * wLO, 1.2 * wTO, L"$\varepsilon(\omega) < 0$"; fontsize = 8)
ax[1].text(1.7 * wLO, 1.5 * wLO, L"$c|k|$"; fontsize = 8)
ax[1].legend(; loc = "upper left", fontsize = 6)

# y-range from the actual maximum: an all-zero residual would otherwise get matplotlib's
# default range ±0.05 and a misleading 1e-2 scale label
Δω_max = maximum(maximum(abs.(w_new .- w_ref)) for (_, w_new, w_ref) in branches)
ax[2].set_ylim(-2 * max(Δω_max, eps()), 2 * max(Δω_max, eps()))
ax[2].annotate(L"$\max |\Delta \omega| = %$(Δω_max)$"; xy = (0.98, 0.9), xycoords = "axes fraction", ha = "right", va = "top", fontsize = 6)
ax[2].axhline(0; lw = 0.7, color = "gray", zorder = 0)
ax[2].ticklabel_format(; axis = "y", style = "sci", scilimits = (0, 0))
ax[2].set_ylabel(L"\omega_{\rm new} - \omega_{\rm orig}")
ax[2].set_xlabel(L"$c |k|$")
ax[2].set_xticks([0, wTO, wLO])
ax[2].set_xticklabels([L"$0$", L"$\omega_{\rm TO}$", L"$\omega_{\rm LO}$"])

plt.show()

# ——————————————————————————————————————— PDOS plot —————————————————————————————————————— #

# Parameters of pdos_wLO32.04_wTO7.92_surface.h5, bare SI inputs
wLO    = 32.04e12
wTO    = 7.92e12
epsInf = 1.0

l0   = E.surface_wavelength(wLO, wTO, epsInf)
wInf = E.surface_frequency(wLO, wTO, epsInf)
WTO, WINF = wTO / 1e12, wInf / 1e12 # THz

z_tars = [1, 0.5, 0.1, 0.05, 0.01, 0.005, 0.001] .* l0
w_vec  = collect(range(wTO - 2e12, wInf + 2e12; length = 20001))

pdos   = E.PdosSurfaceParallel(wLO, wTO; epsInf)
vacuum = PdosVacuum()
ρ_new  = [pdos.(w_vec, z) ./ vacuum.(w_vec) for z in z_tars] # ρ_surf / ρ_0
ρ_ref  = [R.pdos_parallel(w_vec, z, wLO, wTO, epsInf) for z in z_tars]
Δρ_rel = [@. ifelse(r > 0, n / r - 1, 0.0) for (n, r) in zip(ρ_new, ρ_ref)]

x = 4
Reds = sns.color_palette("Reds", length(z_tars) + x)[(x + 1):end]
mark = 1:400:length(w_vec)

plt.close()
fig, ax = plt.subplots(; nrows = 2, figsize = (8.5CM, 8CM), layout = "constrained", sharex = true,
                       gridspec_kw = Dict("height_ratios" => [1, 0.35]))
ax[1].set_yscale("log")

for i in eachindex(z_tars)
    cls, = ax[1].plot(w_vec ./ 1e12, ρ_new[i]; lw = 1.2, color = Reds[i], zorder = 10 - i)
    idx = argmax(ρ_new[i])
    ax[1].plot(w_vec[idx] / 1e12, ρ_new[i][idx]; marker = "o", ms = 3, color = cls.get_color(), zorder = 20)
    ax[1].plot(w_vec[mark] ./ 1e12, ρ_ref[i][mark]; ls = "None", marker = "o", ms = 2, mfc = "none",
               mec = "black", mew = 0.4, zorder = 30)
    ax[2].plot(w_vec ./ 1e12, Δρ_rel[i]; lw = 0.7, color = Reds[i])
end

# Manual legend
ax[1].plot([], []; lw = 1.2, color = Reds[1], label = L"$ 1.0 \cdot 10^0$")
ax[1].plot([], []; label = L"\dots", ls = "None")
ax[1].plot([], []; color = Reds[end - 1], label = L"$1.0 \cdot 10^{-3}$")
ax[1].plot([], []; ls = "None", marker = "o", ms = 2, mfc = "none", mec = "black", mew = 0.4, label = "original")
ax[1].legend(; fontsize = 6, title = L"z / \lambda_\infty", title_fontsize = 6)

ax[1].set_xlim(WTO - 2, WINF + 2)
ax[1].set_ylim(1e-6, 1e11)
ax[1].set_ylabel(L"$\rho_{\rm surf} / \rho_{0}$")

Δρ_max = maximum(maximum(abs, d) for d in Δρ_rel)
ax[2].set_ylim(-2 * max(Δρ_max, eps()), 2 * max(Δρ_max, eps()))
ax[2].annotate(L"$\max |\Delta \rho / \rho| = %$(Δρ_max)$"; xy = (0.98, 0.9), xycoords = "axes fraction", ha = "right", va = "top", fontsize = 6)
ax[2].axhline(0; lw = 0.7, color = "gray", zorder = 0)
ax[2].ticklabel_format(; axis = "y", style = "sci", scilimits = (0, 0))
ax[2].set_ylabel(L"\rho_{\rm new} / \rho_{\rm orig} - 1")
ax[2].set_xticks([WTO, WINF])
ax[2].set_xticklabels([L"$\omega_{\rm TO}$", L"$\omega_{\infty}$"])

plt.show()
