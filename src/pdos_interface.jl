#=
Photonic density of states pdos(ω, r) with opaque position r.
=#

abstract type AbstractPdos end;
(pdos::AbstractPdos)(ω, r) = error("$(typeof(pdos)) must implement (pdos::$(typeof(pdos)))(ω, r)")
(pdos::AbstractPdos)(ω) = error("$(typeof(pdos)) must implement (pdos::$(typeof(pdos)))(ω)")
Base.broadcastable(p::AbstractPdos) = Ref(p) # scalar when passed as an argument in broadcasts

support(p::AbstractPdos) = (0.0, Inf)
breakpoints(p::AbstractPdos) = error("Not implemented for this setup!")
"""
    pdos_scale(p)

Prefactor restoring units when the pdos is written dimensionless with ω in units of the setup's
characteristic frequency w_⋆: p(ω, r) = pdos_scale(p) * ρ̃(ω / w_⋆, r).
"""
pdos_scale(p::AbstractPdos) = error("$(typeof(p)) must implement pdos_scale(p::$(typeof(p)))")

# ——————————————————————————————————————— Vacuum ——————————————————————————————————————— #
const c_0 = 299_792_458.0             # m/s
const rho_0 = 1 / (3π^2 * c_0^3)      # s³/m³, free-space pdos in one direction: rho_0 ω²

struct PdosVacuum <: AbstractPdos
    prefactor::Float64
end
PdosVacuum() = PdosVacuum(rho_0)

(pdos::PdosVacuum)(ω) = pdos.prefactor * ω^2
(pdos::PdosVacuum)(ω, _) = pdos(ω) # there is no spatial dependence!
