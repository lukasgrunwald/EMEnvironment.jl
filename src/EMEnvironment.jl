"""
    EMEnvironment

Theoretical modeling of electrodynamic environments, e.g. photonic densities of states.
"""
module EMEnvironment

include("pdos_interface.jl")
export AbstractPdos, PdosVacuum
export support, breakpoints, pdos_scale

include("pdos_fabry_perot.jl")
export PdosFabryPerotParallel, PdosFabryPerotOrthogonal

include("pdos_surface.jl")
export PdosSurfaceParallel
export dielectric_lorentz, surface_frequency, surface_wavelength
export dispersion_polariton, dispersion_polariton_surface

include("regularizer.jl")
export AbstractRegularizer, GaussRegularizer, ExponentialRegularizer, SharpRegularizer


end # module EMEnvironment
