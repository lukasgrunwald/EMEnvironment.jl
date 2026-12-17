#=
Collection of regulizers used in integrals over PDOS
=#

abstract type AbstractRegularizer end;
(reg::AbstractRegularizer)(ω) = error("$(typeof(reg)) must implement (reg::$(typeof(reg)))(ω)")
support(reg::AbstractRegularizer) = (0.0, Inf)

# —————————————————————————————————————— Regulizer ————————————————————————————————————— #
struct GaussRegularizer <: AbstractRegularizer
    Λ::Float64
end
(reg::GaussRegularizer)(ω) = exp(-ω^2 / reg.Λ^2)

struct ExponentialRegularizer <: AbstractRegularizer
    Λ::Float64
end
(reg::ExponentialRegularizer)(ω) = exp(-ω / reg.Λ)

struct SharpRegularizer <: AbstractRegularizer
    Λ::Float64
end
(reg::SharpRegularizer)(ω) = ω ≤ reg.Λ ? 1.0 : 0.0
support(reg::SharpRegularizer) = (0.0, reg.Λ)
