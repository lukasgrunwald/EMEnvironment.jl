#=
Ideal (perfect-mirror) planar cavity with fundamental frequency wc = πc/d, x = ω/wc and
dipole position z ∈ [0, 1] in units of the mirror spacing d (z = z_phys / d). Both orientations
approach prefactor * ω² / 3 for ω ≫ wc.
In dimensionless units (ω in units of wc), pdos is in units of prefactor * wc².

Full version, pdos(ω, z), summing over all modes n ≤ x:
    in-plane:      ρ_∥(ω, z) = prefactor * wc² * (x/2) Σ_{n=1}^{⌊x⌋} (1 + n²/x²) sin²(nπz)
    out of plane:  ρ_⊥(ω, z) = prefactor * wc² * x [1/2 + Σ_{n=1}^{⌊x⌋} (1 - n²/x²) cos²(nπz)]

Cavity-center version, pdos(ω) = pdos(ω, 1/2): only odd (∥) or even (⊥) modes survive and
the sums are evaluated in closed form.

With omega_squared = false the global ω² is divided out.
=#

# Concrete subtypes carry the fields prefactor, wc and omega_squared
abstract type AbstractPdosFabryPerot <: AbstractPdos end;
pdos_scale(p::AbstractPdosFabryPerot) = p.omega_squared ? p.prefactor * p.wc^2 : p.prefactor

# —————————————————————————————————————— Parallel —————————————————————————————————————— #
struct PdosFabryPerotParallel <: AbstractPdosFabryPerot
    prefactor::Float64
    wc::Float64
    omega_squared::Bool
end
PdosFabryPerotParallel(wc; prefactor = rho_0, omega_squared = true) =
    PdosFabryPerotParallel(prefactor, wc, omega_squared)

# cavity center, closed form
function (pdos::PdosFabryPerotParallel)(ω)
    x = ω / pdos.wc
    x < 1 && return 0.0                    # no mode below wc, also for ω = 0
    y = floor((floor(x) - 1) / 2)          # odd modes n = 2k + 1, k = 0..y
    S = 1 + y + (1 + y) * (1 + 2y) * (3 + 2y) / (3x^2)
    return pdos.prefactor * (pdos.omega_squared ? pdos.wc^2 * x / 2 * S : S / (2x))
end

# dipole position z = z_phys / d ∈ [0, 1], d the mirror spacing; mode sum
function (pdos::PdosFabryPerotParallel)(ω, z)
    x = ω / pdos.wc
    x < 1 && return 0.0                    # no mode below wc, also for ω = 0
    S = sum((1 + (n / x)^2) * sinpi(n * z)^2 for n in 1:floor(Int, x))
    return pdos.prefactor * (pdos.omega_squared ? pdos.wc^2 * x / 2 * S : S / (2x))
end

function breakpoints(p::PdosFabryPerotParallel, ncut; last_inf = false)
    intervals = Float64[0, [(2n + 1) * p.wc for n in 0:ncut]...]
    last_inf && push!(intervals, Inf)

    return intervals
end

# ————————————————————————————————————— Orthogonal ————————————————————————————————————— #
struct PdosFabryPerotOrthogonal <: AbstractPdosFabryPerot
    prefactor::Float64
    wc::Float64
    omega_squared::Bool
end
PdosFabryPerotOrthogonal(wc; prefactor = rho_0, omega_squared = true) =
    PdosFabryPerotOrthogonal(prefactor, wc, omega_squared)

# cavity center, closed form
function (pdos::PdosFabryPerotOrthogonal)(ω)
    x = ω / pdos.wc
    M = floor(x / 2)                       # even modes n = 2m, m = 1..M
    S = M < 1 ? 1 / 2 : 1 / 2 + M - 2M * (M + 1) * (2M + 1) / (3x^2)
    # ω = 0: ρ_⊥ = 0, ρ_⊥ / ω² = S / x → ∞ (TEM mode, ρ_⊥ ∝ ω)
    return pdos.prefactor * (pdos.omega_squared ? pdos.wc^2 * x * S : S / x)
end

# dipole position z = z_phys / d ∈ [0, 1], d the mirror spacing; mode sum
function (pdos::PdosFabryPerotOrthogonal)(ω, z)
    x = ω / pdos.wc
    S = 1 / 2 + sum((1 - (n / x)^2) * cospi(n * z)^2 for n in 1:floor(Int, x); init = 0.0)
    # ω = 0: ρ_⊥ = 0, ρ_⊥ / ω² = S / x → ∞ (TEM mode, ρ_⊥ ∝ ω)
    return pdos.prefactor * (pdos.omega_squared ? pdos.wc^2 * x * S : S / x)
end
