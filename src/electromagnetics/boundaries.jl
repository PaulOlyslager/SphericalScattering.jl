
"""
    PEC(monopole::Symbol=:vpie_v)

Perfect electric conductor: the tangential electric field vanishes on the surface.

The fields are determined by this condition alone, the potentials scattered for a [`PotentialExcitation`](@ref) are
not: the constant ``V = ∇ ⋅ \\mathbf{A}^\\mathrm{tot}`` on the surface, and with it the monopole of the scattered
potentials, is a residual gauge freedom. It is fixed as in the formulation `monopole` of the vector potential integral
equation (VPIE), which is named after its extra degree of freedom:

- `:vpie_v`: ``V`` is the extra unknown, fixed by ``∫ \\hat{\\mathbf{n}} ⋅ \\mathbf{A}^\\mathrm{tot} \\mathrm{d}S = 0``
  (default),
- `:vpie_c`: ``V = 0``, the extra unknown being the constant part ``c`` of the density
  ``\\hat{\\mathbf{n}} ⋅ \\mathbf{A}^\\mathrm{tot}``,

see [Monopole Gauges](@ref potentialsGauge).
"""
struct PEC <: ElectromagneticBoundary
    monopole::Symbol

    # inner constructor: check the condition on the monopole of the scattered potentials
    function PEC(monopole::Symbol=:vpie_v)

        checkMonopole(monopole)

        return new(monopole)
    end
end


"""
    checkMonopole(monopole::Symbol)

Ensure that the formulation fixing the monopole of the scattered potentials is `:vpie_v` or `:vpie_c`, see
[`PEC`](@ref).
"""
function checkMonopole(monopole::Symbol)

    monopole in (:vpie_v, :vpie_c) ||
        error("Unknown formulation `$monopole` fixing the monopole of the scattered potentials: use :vpie_v or :vpie_c.")

    return nothing
end


"""
    Dielectric{C} <: ElectromagneticBoundary

The surface encloses a homogeneous, isotropic `filling`, see [`Medium`](@ref): the tangential electric and
magnetic fields are continuous across it.
"""
struct Dielectric{C} <: ElectromagneticBoundary
    filling::Medium{C}
end


"""
    ThinImpedanceLayer{R,C} <: ElectromagneticBoundary

The surface encloses a homogeneous, isotropic `filling` coated by a thin layer of the medium `thinlayer` and of
the given `thickness`, see [`Medium`](@ref).

The condition is an approximate one: the displacement field in the layer is assumed to be radial, see
[`DielectricSphereThinImpedanceLayer`](@ref).
"""
struct ThinImpedanceLayer{R,C} <: ElectromagneticBoundary
    thickness::R
    thinlayer::Medium{C}
    filling::Medium{C}
end


"""
    Layered{Core,N,R,C} <: ElectromagneticBoundary

The surface encloses `N` concentric shells around a core, on whose surface the condition `core` holds, a
[`Dielectric`](@ref) or a [`PEC`](@ref) one.

Seen from outside, the shells form a condition on the outer surface, whose radius is that of the
[`Sphere`](@ref) carrying it. Hence only the inner interfaces are stored, ascendingly: the shell `k` extends
from `radii[k]` to `radii[k + 1]`, the outermost one to the radius of the sphere, and is filled by
`filling[k]`. The core fills the interior of `radii[1]`, or that of the sphere if there are no shells.
"""
struct Layered{Core<:ElectromagneticBoundary,N,R,C} <: ElectromagneticBoundary
    radii::SVector{N,R}
    filling::SVector{N,Medium{C}}
    core::Core
end
