"""
    field(excitation::PotentialExcitation, quantity::Field; parameter::Parameter=Parameter())

Compute the vector potential, the scalar potential, the electric, or the magnetic field of an incident field given by
its potentials.

The electric and the magnetic field require `curlcurlA` and `curlA`, respectively, see [`PotentialExcitation`](@ref).
"""
function field(excitation::PotentialExcitation, quantity::Field; parameter::Parameter=Parameter(), zeroRadius=0.0)

    checkQuantity(excitation, quantity)

    F = zeros(fieldType(float(typeof(excitation.frequency)), quantity), size(quantity.locations))

    points = quantity.locations

    # --- compute field in Cartesian representation, in parallel, as the potentials may be expensive to evaluate
    @tasks for ind in eachindex(points)
        norm(points[ind]) < zeroRadius || (F[ind] = field(excitation, points[ind], quantity; parameter=parameter))
    end

    return F
end



"""
    checkQuantity(excitation::PotentialExcitation, quantity::Field)

Ensure that the incident quantity can be evaluated.

The fields require the optional curls of the vector potential, and the far fields are not defined, as the sources of
the potentials are not known. This is checked before the locations are looped over, since inside the parallel loop an
error would be wrapped in a `TaskFailedException`.
"""
function checkQuantity(excitation::PotentialExcitation, quantity::Field)

    return error("The quantity $(typeof(quantity)) is not available for a `PotentialExcitation`.")
end

checkQuantity(excitation::PotentialExcitation, quantity::Union{VectorPotential,ScalarPotential}) = nothing

function checkQuantity(excitation::PotentialExcitation, quantity::ElectricField)

    isnothing(excitation.curlcurlA) && error("The incident electric field requires `curlcurlA` of the `PotentialExcitation`.")

    return nothing
end

function checkQuantity(excitation::PotentialExcitation, quantity::MagneticField)

    isnothing(excitation.curlA) && error("The incident magnetic field requires `curlA` of the `PotentialExcitation`.")

    return nothing
end

function checkQuantity(excitation::PotentialExcitation, quantity::PotentialFarQuantity)

    return error("The incident far field of a `PotentialExcitation` is not defined.")
end



"""
    field(excitation::PotentialExcitation, point, quantity::VectorPotential; parameter::Parameter=Parameter())

Evaluate the vector potential of the excitation.

The point and the returned potential are in Cartesian coordinates.
"""
function field(excitation::PotentialExcitation, point, quantity::VectorPotential; parameter::Parameter=Parameter())

    return excitation.A(point)
end



"""
    field(excitation::PotentialExcitation, point, quantity::ScalarPotential; parameter::Parameter=Parameter())

Compute the scalar potential ``Φ = \\mathrm{j} ∇ ⋅ \\mathbf{A} / (ωεμ)`` of the excitation, which follows from the
Lorenz gauge.

The point is in Cartesian coordinates.
"""
function field(excitation::PotentialExcitation, point, quantity::ScalarPotential; parameter::Parameter=Parameter())

    ω = 2π * excitation.frequency
    ε = excitation.embedding.ε
    μ = excitation.embedding.μ

    return im / (ω * ε * μ) * excitation.divA(point)
end



"""
    field(excitation::PotentialExcitation, point, quantity::ElectricField; parameter::Parameter=Parameter())

Compute the electric field ``\\mathbf{E} = -\\mathrm{j}ω\\mathbf{A} - ∇Φ = ∇ × ∇ × \\mathbf{A} / (\\mathrm{j}ωεμ)``
of the excitation.

The point and the returned field are in Cartesian coordinates.
"""
function field(excitation::PotentialExcitation, point, quantity::ElectricField; parameter::Parameter=Parameter())

    ω = 2π * excitation.frequency
    ε = excitation.embedding.ε
    μ = excitation.embedding.μ

    return excitation.curlcurlA(point) / (im * ω * ε * μ)
end



"""
    field(excitation::PotentialExcitation, point, quantity::MagneticField; parameter::Parameter=Parameter())

Compute the magnetic field ``\\mathbf{H} = ∇ × \\mathbf{A} / μ`` of the excitation.

The point and the returned field are in Cartesian coordinates.
"""
function field(excitation::PotentialExcitation, point, quantity::MagneticField; parameter::Parameter=Parameter())

    return excitation.curlA(point) / excitation.embedding.μ
end
