struct PotentialExcitation{R,C,FA,FD,FC,FCC} <: ElectromagneticExcitation
    embedding::Medium{C}
    frequency::R
    A::FA
    divA::FD
    curlA::FC
    curlcurlA::FCC

    # inner constructor: check the frequency, as the potentials are not defined in the static limit
    function PotentialExcitation(
        embedding::Medium{C}, frequency::R, A::FA, divA::FD, curlA::FC, curlcurlA::FCC
    ) where {R,C,FA,FD,FC,FCC}

        frequency > 0 || error("The frequency has to be positive: the potentials are not defined in the static limit.")

        new{R,C,FA,FD,FC,FCC}(embedding, frequency, A, divA, curlA, curlcurlA)
    end
end


"""
    ex = PotentialExcitation(;
            embedding = Medium(ε0, μ0),
            frequency = error("missing argument `frequency`"),
            A         = error("missing argument `A`"),
            divA      = error("missing argument `divA`"),
            curlA     = nothing,
            curlcurlA = nothing,
    )

Incident field given by its vector potential in the Lorenz gauge: `A(x)` returns the complex vector potential at the
point `x`, both in Cartesian coordinates, and `divA(x)` its divergence. The scalar potential follows from the Lorenz
gauge as ``Φ = \\mathrm{j} ∇ ⋅ \\mathbf{A} / (ωεμ)``.

Only `A`, `divA` and, if given, `curlA` enter the scattered fields. The curl `curlA` and the double curl `curlcurlA`
of the vector potential are optional: they are required to evaluate the incident magnetic and electric field,
respectively, and with them the total ones. The curl is moreover used for the curl part of the incident data, see
[`incidentProjection`](@ref), which keeps the scattered fields accurate at low frequencies also for a vector
potential in a gauge growing like ``1/ω``.

The sources of the incident field have to lie outside the sphere, see [Potentials](@ref potentialsEx). The functions
are evaluated in parallel.
"""
PotentialExcitation(;
    embedding=Medium(ε0, μ0),
    frequency=error("missing argument `frequency`"),
    A=error("missing argument `A`"),
    divA=error("missing argument `divA`"),
    curlA=nothing,
    curlcurlA=nothing,
) = PotentialExcitation(embedding, frequency, A, divA, curlA, curlcurlA)



# the quantities available for an excitation given by its potentials: the incident ones exist for the near fields
# alone, the scattered ones for the far fields as well
const PotentialNearQuantity = Union{VectorPotential,ScalarPotential,ElectricField,MagneticField}
const PotentialFarQuantity  = Union{FarField,VectorPotentialFarField,ScalarPotentialFarField}
const PotentialQuantity     = Union{PotentialNearQuantity,PotentialFarQuantity}


"""
    fieldType(T::Type, quantity::Field)

Returns the type of the value of a quantity at one location for the real type `T`: a complex number for the scalar
potential and its far field, a vector of three complex Cartesian components otherwise.
"""
fieldType(::Type{T}, quantity::Field) where {T} = SVector{3,Complex{T}}

fieldType(::Type{T}, quantity::Union{ScalarPotential,ScalarPotentialFarField}) where {T} = Complex{T}
