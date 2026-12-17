#=
Dipole at distance z above a polar half-space with Lorentz dielectric function

    ε(ω) = epsInf * (wLO² - ω²) / (wTO² - ω²).

Only the surface phonon polaritons contribute, so the pdos is nonzero only for
ω ∈ (wTO, w_∞), with w_∞ the surface frequency where ε(w_∞) = -1.

In-plane, relative to the free-space pdos in one direction ρ_0(ω) = prefactor * ω²:
    ρ_∥(ω, z) = prefactor * ω² * F(ω, z),
    F(ω, z)   = 3π/2 * exp(-2ωz / (c √(|ε|-1))) / ((1 + |ε|) √|ε| (1 - 1/|ε|)^(5/2))

Requires z > 0: for ω → w_∞, F ∝ (w_∞ - ω)^(-5/2) is only cut off by the exponential.
In dimensionless units (ω in units of w_∞), pdos is in units of prefactor * w_∞².

Units: bare SI inputs, frequencies in 1/s (e.g. wTO = 7.92e12 for 7.92 THz) and z in m.

With omega_squared = false the global ω² is divided out.
=#

# Concrete subtypes carry the fields prefactor, wLO, wTO, epsInf and omega_squared
abstract type AbstractPdosSurface <: AbstractPdos end;
pdos_scale(p::AbstractPdosSurface) =
    p.omega_squared ? p.prefactor * surface_frequency(p.wLO, p.wTO, p.epsInf)^2 : p.prefactor

"""Lorentzian dielectric function"""
dielectric_lorentz(ω, wLO, wTO, epsInf = 1.0) = epsInf * (wLO^2 - ω^2) / (wTO^2 - ω^2)

"""Surface frequency w_∞ with ε(w_∞) = -1"""
surface_frequency(wLO, wTO, epsInf = 1.0) = sqrt((epsInf * wLO^2 + wTO^2) / (epsInf + 1))

"""Characteristic length scale λ_0 = 2πc / w_∞ of the system, in m"""
surface_wavelength(wLO, wTO, epsInf = 1.0) = 2π * c_0 / surface_frequency(wLO, wTO, epsInf)

"""
Dispersion of propagating polariton modes (epsInf = 1), with wq = c q. sgn = ± for upper and
lower polariton respectively. Return value has the same units as the input frequencies.
"""
function dispersion_polariton(sgn, wq, wLO, wTO)
    _sqrt = sqrt((wq^2 + wLO^2)^2 - 4 * wq^2 * wTO^2)
    return sqrt((wq^2 + wLO^2 + sgn * _sqrt) / 2)
end

"""
Dispersion of surface polariton modes (epsInf = 1), with wq = c q. Only exists for ε(ω) < 0,
viz. ω ∈ (wTO, wLO). Return value has the same units as the input frequencies.
"""
function dispersion_polariton_surface(wq, wLO, wTO)
    _sqrt = sqrt(wLO^4 + 4 * wq^4 - 4 * wq^2 * wTO^2)
    return sqrt((wLO^2 + 2 * wq^2 - _sqrt) / 2)
end

# Thin wrappers taking the material parameters from a surface pdos
dielectric_lorentz(ω, p::AbstractPdosSurface) = dielectric_lorentz(ω, p.wLO, p.wTO, p.epsInf)
surface_frequency(p::AbstractPdosSurface) = surface_frequency(p.wLO, p.wTO, p.epsInf)
surface_wavelength(p::AbstractPdosSurface) = surface_wavelength(p.wLO, p.wTO, p.epsInf)

_check_epsInf(p) = p.epsInf == 1 || throw(ArgumentError("dispersions are only implemented for epsInf = 1"))
dispersion_polariton(sgn, wq, p::AbstractPdosSurface) =
    (_check_epsInf(p); dispersion_polariton(sgn, wq, p.wLO, p.wTO))
dispersion_polariton_surface(wq, p::AbstractPdosSurface) =
    (_check_epsInf(p); dispersion_polariton_surface(wq, p.wLO, p.wTO))

struct PdosSurfaceParallel <: AbstractPdosSurface
    prefactor::Float64
    wLO::Float64
    wTO::Float64
    epsInf::Float64
    omega_squared::Bool
end
PdosSurfaceParallel(wLO, wTO; epsInf = 1.0, prefactor = rho_0, omega_squared = true) =
    PdosSurfaceParallel(prefactor, wLO, wTO, epsInf, omega_squared)

# dipole distance z > 0 from the surface, in m
function (pdos::PdosSurfaceParallel)(ω, z)
    wTO, wInf = support(pdos)
    (ω <= wTO || ω >= wInf) && return 0.0  # no surface mode outside (wTO, w_∞)

    eps_abs = abs(dielectric_lorentz(ω, pdos.wLO, pdos.wTO, pdos.epsInf))
    eps_abs <= 1 && return 0.0             # rounding just below w_∞, would give sqrt(< 0)
    exp_fac = exp(-2 * ω * z / (c_0 * sqrt(eps_abs - 1)))
    F = 3π / 2 * exp_fac / ((1 + eps_abs) * sqrt(eps_abs) * sqrt(1 - 1 / eps_abs)^5)

    return pdos.prefactor * (pdos.omega_squared ? ω^2 * F : F)
end

support(p::PdosSurfaceParallel) = (p.wTO, surface_frequency(p.wLO, p.wTO, p.epsInf))

function breakpoints(p::PdosSurfaceParallel; last_inf = false)
    intervals = Float64[0, support(p)...]
    last_inf && push!(intervals, Inf)

    return intervals
end

#- ————————————————————————————————— end surface cavity ————————————————————————————————— #
