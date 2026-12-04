# below this |kr|, and hence |ka|, the radial factors of the divergence channel are evaluated from the bivariate
# polynomials, see `radialFactors!`; above it the direct differences lose at most about log10(n / 0.25) digits
const cancellationThreshold = 0.5


"""
    PotentialMieSolution{T,K}

The coefficients of the potentials scattered by a sphere for one excitation, see [`potentialsolution`](@ref).

Stored are the `radius` of the sphere, the wavenumber `k`, the angular frequency `ω`, the medium `ε`, `μ` of the
embedding, the truncation degree `L`, and the coefficients `α`, `β`, and `d` of the incident data, see
[`incidentProjection`](@ref), where `d[1, L + 1]` is the effective datum of the monopole, see [`monopoleDatum`](@ref).
Per degree ``n``, they are complemented by

- `qa`, `sa`: ``\\hat{q}_n(ka)`` and ``\\hat{s}_n(ka)``, or their scaled counterparts if `scaled`, see
  [`hankelPolynomials!`](@ref),
- `σ`: the ratio ``σ_n = (z h_n)'(ka) / h_n(ka)``,
- `Fq`, `Fs`: the limits ``\\mathrm{j}^{n+1} / h_n(ka)`` and ``\\mathrm{j}^{n+1} / (z h_n)'(ka)``, which make up the far
  fields,
- `ξX`, `ξY`: the coefficients of the polynomials ``X(z, ka)`` and ``Y(z, ka)`` in ``z``, see
  [`bivariatePolynomials`](@ref), if ``|ka|`` does not exceed `cancellationThreshold`; empty otherwise.

Evaluate the solution by `scatteredfield(solution, quantity)`, see [`scatteredfield`](@ref).
"""
struct PotentialMieSolution{T,K}
    radius::T
    k::K
    ω::T
    ε::T
    μ::T
    L::Int
    α::Matrix{ComplexF64}
    β::Matrix{ComplexF64}
    d::Matrix{ComplexF64}
    scaled::Bool
    qa::Vector{ComplexF64}
    sa::Vector{ComplexF64}
    σ::Vector{ComplexF64}
    Fq::Vector{ComplexF64}
    Fs::Vector{ComplexF64}
    ξX::Vector{Vector{ComplexF64}}
    ξY::Vector{Vector{ComplexF64}}
end



"""
    potentialsolution(sphere::Scatterer, excitation::PotentialExcitation; parameter::Parameter=Parameter(), monopole=nothing)

Descriptive error for the scatterers other than the PEC sphere.

At a penetrable interface the conditions which the potentials satisfy are not implied by Maxwell's equations alone,
they have to be fixed first.
"""
function potentialsolution(sphere::Scatterer, excitation::PotentialExcitation; kwargs...)

    return error(
        "The scattered potentials are implemented for a `PECSphere` only, not for a $(typeof(sphere)): the conditions the potentials satisfy at a penetrable interface have to be fixed first.",
    )
end



"""
    potentialsolution(sphere::Sphere{PEC}, excitation::PotentialExcitation; parameter::Parameter=Parameter(), monopole=nothing)

Compute the coefficients of the potentials scattered by a PEC sphere, see [`PotentialMieSolution`](@ref), which can be
evaluated repeatedly by [`scatteredfield`](@ref).

The residual gauge of the potentials is fixed as in the formulation of the VPIE stored with the conductor, `:vpie_v` or
`:vpie_c`, see [`PEC`](@ref) and [Monopole Gauges](@ref potentialsGauge). The keyword `monopole` overrides it. The
fields do not depend on it.

The truncation degree is the `nmax` of the `parameter`, if it is given. Otherwise it is doubled, starting from
``\\max(10, ⌈|ka| + 4 \\sqrt[3]{|ka|} + 6⌉)``, until the coefficients of the incident data have decayed below the
`relativeAccuracy`, see [`isConverged`](@ref), up to the degree 600.
"""
function potentialsolution(
    sphere::Sphere{PEC}, excitation::PotentialExcitation; parameter::Parameter=Parameter(), monopole::Union{Symbol,Nothing}=nothing
)

    # --- the formulation fixing the monopole is that of the conductor, unless it is overridden
    monopole = something(monopole, sphere.boundary.monopole)
    checkMonopole(monopole)

    a = float(sphere.radius)
    k = wavenumber(excitation)
    ω = 2π * excitation.frequency
    ka = k * a

    T = typeof(a)

    # --- the truncation: given, or raised until the incident data have converged
    if parameter.nmax >= 0
        L = parameter.nmax
        α, β, d = incidentProjection(excitation, a, L)
    else
        L = max(10, ceil(Int, abs(ka) + 4 * cbrt(abs(ka)) + 6))
        Lmax = 600

        while true
            α, β, d = incidentProjection(excitation, a, L)
            isConverged(α, β, d, parameter.relativeAccuracy) && break

            if L >= Lmax
                @warn "The expansion of the incident potentials on the sphere has not converged up to the degree $L: are the sources outside the sphere?"
                break
            end

            L = min(2L, Lmax)
        end
    end

    d[1, L + 1] = monopoleDatum(monopole, excitation, ka)

    # --- the radial functions on the surface
    qa = zeros(ComplexF64, L + 1)
    sa = zeros(ComplexF64, L + 1)
    scaled = hankelPolynomials!(qa, sa, L, complex(ka))

    σ = zeros(ComplexF64, L + 1)
    Fq = zeros(ComplexF64, L + 1)
    Fs = zeros(ComplexF64, L + 1)

    eka = cis(ka)
    tn = complex(1.0) # tₙ = (2j ka)ⁿ n! / (2n)! = kaⁿ τₙ, the ratio tₙ / tₙ₋₁ being j ka / (2n - 1)

    for n in 0:L
        n > 0 && !scaled && (tn *= im * ka / (2n - 1))

        if scaled
            σ[n + 1] = ka * sa[n + 1] / qa[n + 1]
            Fq[n + 1] = eka * ka / qa[n + 1]
            Fs[n + 1] = eka / sa[n + 1]
        else
            σ[n + 1] = sa[n + 1] / qa[n + 1]
            Fq[n + 1] = eka * ka * tn / qa[n + 1]
            Fs[n + 1] = eka * ka * tn / sa[n + 1]
        end
    end

    # --- the polynomials of the cancelling channel, evaluated at ka
    ξX = [ComplexF64[] for _ in 0:L]
    ξY = [ComplexF64[] for _ in 0:L]

    if abs(ka) <= cancellationThreshold
        for n in 1:L
            X, Y = bivariatePolynomials(n)
            kaPowers = [complex(ka)^j for j in 0:(size(X, 2) - 1)]

            ξX[n + 1] = X * kaPowers
            ξY[n + 1] = Y * kaPowers
        end
    end

    return PotentialMieSolution(
        a, k, T(ω), T(excitation.embedding.ε), T(excitation.embedding.μ), L, α, β, d, scaled, qa, sa, σ, Fq, Fs, ξX, ξY
    )
end



"""
    scatteredfield(sphere::Scatterer{<:ElectromagneticBoundary}, excitation::PotentialExcitation, quantity::Field; parameter::Parameter=Parameter(), monopole=nothing)

Compute the vector potential, the scalar potential, the electric or the magnetic field, or one of their far fields
scattered by a sphere, for an incident field given by its potentials.

The coefficients are computed by [`potentialsolution`](@ref), where the keyword `monopole` overrides the formulation
stored with the sphere, which fixes the residual gauge of the potentials. In order to evaluate several quantities, compute them once and
pass the solution instead.
"""
function scatteredfield(
    sphere::Scatterer{<:ElectromagneticBoundary},
    excitation::PotentialExcitation,
    quantity::Field;
    parameter::Parameter=Parameter(),
    monopole::Union{Symbol,Nothing}=nothing,
)

    checkQuantity(quantity)

    solution = potentialsolution(sphere, excitation; parameter=parameter, monopole=monopole)

    return scatteredfield(solution, quantity)
end



"""
    field(sphere::Scatterer{<:ElectromagneticBoundary}, excitation::PotentialExcitation, quantity::Field; parameter::Parameter=Parameter(), monopole=nothing)

Compute the total potential or field in the presence of a sphere for an incident field given by its potentials, where
the keyword `monopole` overrides the formulation stored with the sphere, which fixes the residual gauge of the scattered
potentials, see
[`potentialsolution`](@ref).
"""
function field(
    sphere::Scatterer{<:ElectromagneticBoundary},
    excitation::PotentialExcitation,
    quantity::Field;
    parameter::Parameter=Parameter(),
    monopole::Union{Symbol,Nothing}=nothing,
)

    # incident and scattered field
    F = field(excitation, quantity; parameter=parameter, zeroRadius=inside(sphere))
    F .+= scatteredfield(sphere, excitation, quantity; parameter=parameter, monopole=monopole)

    return F
end



"""
    checkQuantity(quantity::Field)

Ensure that the scattered potentials provide the quantity, before the locations are looped over in parallel.
"""
function checkQuantity(quantity::Field)

    quantity isa PotentialQuantity || error("The quantity $(typeof(quantity)) is not available for the scattered potentials.")

    return nothing
end



"""
    PotentialBuffers

Tables for the evaluation of a [`PotentialMieSolution`](@ref) at one point, which are reused from point to point: the
normalized Legendre functions `P`, `dP`, and `mQ`, see [`normalizedLegendre!`](@ref), the azimuthal phases `eimφ` of the
orders ``m ≥ 0``, the polynomial parts `q` and `s` of the spherical Hankel functions, see [`hankelPolynomials!`](@ref),
and the radial factors `ρq`, `ρs`, `TD`, and `RD`, see [`radialFactors!`](@ref), each for the degrees ``n = 0, …, L``.

Each task evaluating the solution employs buffers of its own.
"""
struct PotentialBuffers
    P::Matrix{Float64}
    dP::Matrix{Float64}
    mQ::Matrix{Float64}
    eimφ::Vector{ComplexF64}
    q::Vector{ComplexF64}
    s::Vector{ComplexF64}
    ρq::Vector{ComplexF64}
    ρs::Vector{ComplexF64}
    TD::Vector{ComplexF64}
    RD::Vector{ComplexF64}
end

PotentialBuffers(L::Int) = PotentialBuffers((zeros(L + 1, L + 1) for i in 1:3)..., (zeros(ComplexF64, L + 1) for i in 1:7)...)



"""
    scatteredfield(solution::PotentialMieSolution, quantity::Field)

Evaluate the potentials or fields of a solution computed by [`potentialsolution`](@ref) at the locations of
`quantity`.
"""
function scatteredfield(solution::PotentialMieSolution{T}, quantity::Field) where {T}

    checkQuantity(quantity)

    points = quantity.locations

    F = zeros(fieldType(T, quantity), size(points))

    p = progress(length(points))

    # --- compute field in Cartesian representation
    @tasks for ind in eachindex(points)
        @local buffers = PotentialBuffers(solution.L)

        F[ind] = scatteredfield(solution, points[ind], quantity, buffers)
        next!(p)
    end
    finish!(p)

    return F
end



"""
    scatteredfield(solution::PotentialMieSolution, point, quantity::Field, buffers::PotentialBuffers)

Evaluate the series of the scattered potentials or fields at a point.

The scattered vector potential is expanded in the outgoing solutions ``\\mathbf{M}_{nm} = h_n(kr) \\mathbf{Φ}_{nm}``,
``\\mathbf{N}_{nm} = ∇ × ∇ × (\\mathbf{r} h_n(kr) Y_{nm}) / k``, and ``\\mathbf{L}_{nm} = ∇(h_n(kr) Y_{nm}) / k`` of the
vector Helmholtz equation, see [Series](@ref potentialsSeries). The terms are expressed in the coefficients of the
incident data, see [`incidentProjection`](@ref), and in the angular functions ``Y_{nm} \\hat{\\mathbf{r}}``,
``\\mathbf{Ψ}_{nm}``, and ``\\mathbf{Φ}_{nm}``:

```math
\\mathbf{F} = c \\sum_{n=0}^{L} \\sum_{m=-n}^{n} \\begin{pmatrix} Y_{nm} \\hat{\\mathbf{r}} & \\mathbf{Ψ}_{nm} &
    \\mathbf{Φ}_{nm} \\end{pmatrix} \\mathbf{W}_n \\begin{pmatrix} α_{nm} \\\\ β_{nm} \\\\ d_{nm} \\end{pmatrix} \\,,
```

where the factor ``c`` is given by [`amplitude`](@ref) and the matrix ``\\mathbf{W}_n`` of radial weights by
[`radialWeights`](@ref). The scalar quantities are the component along ``Y_{nm}``.

Inside the sphere zero is returned. Points on its surface, up to a relative ``10^{-12}``, are evaluated as the limit
from outside. The far fields depend on the direction of the point alone.

The point and the returned quantity are in Cartesian coordinates.
"""
function scatteredfield(solution::PotentialMieSolution{T}, point, quantity::Field, buffers::PotentialBuffers) where {T}

    point_sph = cart2sph(point) # [r ϑ φ]

    r = point_sph[1]
    a = solution.radius
    L = solution.L

    z = solution.k * max(r, a) # points on the surface, up to rounding, are evaluated on it

    if !(quantity isa PotentialFarQuantity)
        r < a * (1 - 1e-12) && return zero(fieldType(T, quantity)) # inside the sphere the field is 0

        radialFactors!(buffers, solution, max(r, a))
    end

    normalizedLegendre!(buffers.P, buffers.dP, buffers.mQ, L, point_sph[2])

    for m in 0:L
        buffers.eimφ[m + 1] = cis(m * point_sph[3])
    end

    Fr = zero(Complex{T})
    Fϑ = zero(Complex{T})
    Fφ = zero(Complex{T})

    for n in 0:L

        W = radialWeights(solution, quantity, buffers, n, z)

        for m in (-n):n
            p, dp, mq = normalizedLegendre(buffers.P, buffers.dP, buffers.mQ, n, m)
            eᵐ = m >= 0 ? buffers.eimφ[m + 1] : conj(buffers.eimφ[-m + 1])

            col = m + L + 1
            wY, wΨ, wΦ = W * SVector(solution.α[n + 1, col], solution.β[n + 1, col], solution.d[n + 1, col])

            # the components (ϑ, φ) of Ψ and Φ are (dP̄, j mQ) e^{jmφ} and (-j mQ, dP̄) e^{jmφ}
            Fr += wY * p * eᵐ
            Fϑ += (wΨ * dp - im * wΦ * mq) * eᵐ
            Fφ += (im * wΨ * mq + wΦ * dp) * eᵐ
        end
    end

    F = amplitude(solution, quantity) * SVector(Fr, Fϑ, Fφ)

    fieldType(T, quantity) <: Number && return F[1]

    return convertSpherical2Cartesian(F, point_sph)
end



"""
    radialFactors!(buffers::PotentialBuffers, solution::PotentialMieSolution, r)

Tabulate the radial factors of the series of the scattered potentials at the radius ``r ≥ a`` for the degrees
``n = 0, …, L``, see [Series](@ref potentialsSeries).

These are the ratios of the spherical Hankel functions ``h_n = h_n^{(2)}`` and of their Riccati derivatives

```math
ρ_q = \\cfrac{h_n(z)}{h_n(ka)} \\,, \\qquad ρ_s = \\cfrac{(z h_n)'(z)}{(z h_n)'(ka)}
```

with ``z = kr``, which are bounded outside the sphere, and the factors of the divergence channel

```math
T_D = \\cfrac{ρ_q - ρ_s}{kz} \\,, \\qquad R_D = \\cfrac{σ_n ρ_s - ρ_q - n(n+1) ρ_q / σ_n}{kz} \\,.
```

Both differences cancel catastrophically for ``z → 0``. For ``|z|`` below `cancellationThreshold` they are therefore
evaluated as ``T_D = C X(z, ka)`` and ``R_D = C Y(z, ka)`` with ``C = \\mathrm{e}^{-\\mathrm{j}(z - ka)} (ka / z)^{n+1} /
(kz \\, \\hat{q}_n(ka) \\hat{s}_n(ka))``, the leading terms of the [`bivariatePolynomials`](@ref) ``X`` and ``Y`` being
exactly zero.
"""
function radialFactors!(buffers::PotentialBuffers, solution::PotentialMieSolution, r)

    k = solution.k
    z = k * r
    ka = k * solution.radius

    scaled = hankelPolynomials!(buffers.q, buffers.s, solution.L, complex(z))

    e = cis(-(z - ka))
    lowFrequency = abs(z) <= cancellationThreshold

    pw = complex(one(z)) # (ka / z)ⁿ⁺¹
    tn = complex(one(z)) # tₙ = kaⁿ τₙ, for a scaled z and an unscaled ka

    for n in 0:(solution.L)
        pw *= ka / z
        n > 0 && (tn *= im * ka / (2n - 1))

        q = buffers.q[n + 1]
        s = buffers.s[n + 1]

        qa = solution.qa[n + 1]
        sa = solution.sa[n + 1]

        # --- the ratios, with q̂(z) = zⁿ τₙ q̆(z) for a scaled z; ka is scaled only if z is, as |z| ≥ |ka|
        if !scaled
            ρq = e * pw * q / qa
            ρs = e * pw * s / sa
        elseif !solution.scaled
            ρq = e * (ka * tn / z) * q / qa
            ρs = e * (ka * tn) * s / sa
        else
            ρq = e * (ka / z) * q / qa
            ρs = e * s / sa
        end

        σ = solution.σ[n + 1]

        # --- the divergence channel
        if n == 0
            RD = (σ * ρs - ρq) / (k * z)
            TD = zero(RD)
        elseif lowFrequency
            C = e * pw / (k * z * qa * sa)
            TD = C * evalpoly(complex(z), solution.ξX[n + 1])
            RD = C * evalpoly(complex(z), solution.ξY[n + 1])
        else
            TD = (ρq - ρs) / (k * z)
            RD = (σ * ρs - ρq - n * (n + 1) * ρq / σ) / (k * z)
        end

        buffers.ρq[n + 1] = ρq
        buffers.ρs[n + 1] = ρs
        buffers.TD[n + 1] = TD
        buffers.RD[n + 1] = RD
    end

    return nothing
end



"""
    radialWeights(solution::PotentialMieSolution, quantity::Field, buffers::PotentialBuffers, n, z)

Returns the radial weights ``\\mathbf{W}_n`` of the terms of degree ``n`` of the series of the quantity at ``z = kr``,
see [`scatteredfield`](@ref), as a matrix whose rows belong to the angular functions ``Y_{nm} \\hat{\\mathbf{r}}``,
``\\mathbf{Ψ}_{nm}``, and ``\\mathbf{Φ}_{nm}``, and whose columns to the coefficients ``α_{nm}``, ``β_{nm}``, and
``d_{nm}`` of the incident data, see [Series](@ref potentialsSeries).

The near fields are expressed in the radial factors tabulated by [`radialFactors!`](@ref), the far fields in their
limits for ``r → ∞``, see [`PotentialMieSolution`](@ref), which do not depend on ``z``.
"""
function radialWeights(solution::PotentialMieSolution, quantity::VectorPotential, buffers::PotentialBuffers, n, z)

    ρq, ρs, TD, RD = buffers.ρq[n + 1], buffers.ρs[n + 1], buffers.TD[n + 1], buffers.RD[n + 1]

    σ = solution.σ[n + 1]
    ka = solution.k * solution.radius

    # the monopole is the gradient of an outgoing wave
    n == 0 && return SMatrix{3,3}(0, 0, 0, 0, 0, 0, RD, 0, 0)

    return SMatrix{3,3}(-n * (n + 1) * (ka / z) * ρq / σ, -(ka / z) * ρs, 0, 0, 0, -ρq, RD, TD, 0)
end

function radialWeights(solution::PotentialMieSolution, quantity::ScalarPotential, buffers::PotentialBuffers, n, z)

    return SMatrix{3,3}(0, 0, 0, 0, 0, 0, buffers.ρq[n + 1], 0, 0)
end

function radialWeights(solution::PotentialMieSolution, quantity::ElectricField, buffers::PotentialBuffers, n, z)

    # the gradients, among them the monopole, do not contribute: E = -jω(aM + bN) in the Lorenz gauge
    n == 0 && return zero(SMatrix{3,3,ComplexF64})

    ρq, ρs = buffers.ρq[n + 1], buffers.ρs[n + 1]

    σ = solution.σ[n + 1]
    k = solution.k
    ka = k * solution.radius

    return SMatrix{3,3}(n * (n + 1) * (ka / z) * ρq / σ, (ka / z) * ρs, 0, 0, 0, ρq, n * (n + 1) * ρq / (σ * k * z), ρs / (k * z), 0)
end

function radialWeights(solution::PotentialMieSolution, quantity::MagneticField, buffers::PotentialBuffers, n, z)

    # the gradients, among them the monopole, do not contribute: μH = -k(aN + bM)
    n == 0 && return zero(SMatrix{3,3,ComplexF64})

    ρq, ρs = buffers.ρq[n + 1], buffers.ρs[n + 1]

    σ = solution.σ[n + 1]
    k = solution.k
    ka = k * solution.radius

    return SMatrix{3,3}(0, 0, ka * ρq / σ, n * (n + 1) * ρq / z, σ * ρs / z, 0, 0, 0, ρq / (k * σ))
end

function radialWeights(solution::PotentialMieSolution, quantity::VectorPotentialFarField, buffers::PotentialBuffers, n, z)

    Fq, Fs = solution.Fq[n + 1], solution.Fs[n + 1]

    k = solution.k
    a = solution.radius

    # the gradients, among them the monopole, carry a radial component
    n == 0 && return SMatrix{3,3}(0, 0, 0, 0, 0, 0, -im * Fq / k^2, 0, 0)

    return SMatrix{3,3}(0, im * a * Fs, 0, 0, 0, -Fq / k, -im * Fq / k^2, im * Fs / k^2, 0)
end

function radialWeights(solution::PotentialMieSolution, quantity::FarField, buffers::PotentialBuffers, n, z)

    n == 0 && return zero(SMatrix{3,3,ComplexF64})

    Fq, Fs = solution.Fq[n + 1], solution.Fs[n + 1]

    k = solution.k
    a = solution.radius

    return SMatrix{3,3}(0, im * a * Fs, 0, 0, 0, -Fq / k, 0, im * Fs / k^2, 0)
end

function radialWeights(solution::PotentialMieSolution, quantity::ScalarPotentialFarField, buffers::PotentialBuffers, n, z)

    return SMatrix{3,3}(0, 0, 0, 0, 0, 0, solution.Fq[n + 1] / solution.k, 0, 0)
end



"""
    amplitude(solution::PotentialMieSolution, quantity::Field)

Returns the factor ``c`` common to all terms of the series of the quantity, see [`scatteredfield`](@ref).

The potentials are related by the Lorenz gauge, ``Φ = \\mathrm{j} ∇ ⋅ \\mathbf{A} / (ωεμ)``, and the fields follow as
``\\mathbf{E} = -\\mathrm{j}ω\\mathbf{A} - ∇Φ`` and ``\\mathbf{H} = ∇ × \\mathbf{A} / μ``.
"""
amplitude(solution::PotentialMieSolution, quantity::Union{VectorPotential,VectorPotentialFarField}) = 1

amplitude(solution::PotentialMieSolution, quantity::Union{ScalarPotential,ScalarPotentialFarField}) = -im * solution.ω / solution.k^2

amplitude(solution::PotentialMieSolution, quantity::ElectricField) = im * solution.ω

amplitude(solution::PotentialMieSolution, quantity::FarField) = -im * solution.ω

amplitude(solution::PotentialMieSolution, quantity::MagneticField) = solution.k / solution.μ
