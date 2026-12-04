"""
    incidentProjection(excitation::PotentialExcitation, radius, L)

Project the incident data on the surface of the sphere onto the (vector) spherical harmonics up to the degree `L`,

```math
\\hat{\\mathbf{r}} × \\mathbf{A}^\\mathrm{in} × \\hat{\\mathbf{r}}
    = \\sum_{nm} α_{nm} \\mathbf{Ψ}_{nm} + β_{nm} \\mathbf{Φ}_{nm} \\,, \\qquad
∇ ⋅ \\mathbf{A}^\\mathrm{in} = \\sum_{nm} d_{nm} Y_{nm} \\,,
```

with the surface gradient ``\\mathbf{Ψ}_{nm} = r ∇ Y_{nm}`` and ``\\mathbf{Φ}_{nm} = \\hat{\\mathbf{r}} × \\mathbf{Ψ}_{nm}``,
see [`normalizedLegendre!`](@ref) for the spherical harmonics ``Y_{nm}``. Returned are the coefficients ``α``, ``β``,
and ``d`` as matrices indexed by `[n + 1, m + L + 1]`.

The integrals over the sphere are evaluated by a Gauss-Legendre rule in ``\\cos ϑ`` and by the trapezoidal rule in
``φ``, with ``L + 2`` and ``2L + 4`` nodes, which integrate the products of harmonics up to the degree ``L`` exactly.
Hence any incident field whose sources lie outside the sphere can be expanded, at any position and orientation.

If the curl of the incident vector potential is given, see [`PotentialExcitation`](@ref), ``β_{nm}`` is taken from
its normal component instead, as the surface curl of ``\\mathbf{Φ}_{nm}`` is ``-n(n+1) Y_{nm}`` and that of
``\\mathbf{Ψ}_{nm}`` vanishes:

```math
β_{nm} = -\\frac{a}{n(n+1)} \\int \\hat{\\mathbf{r}} ⋅ (∇ × \\mathbf{A}^\\mathrm{in}) \\, \\overline{Y_{nm}} \\, \\mathrm{d}Ω \\,.
```

The two agree up to the quadrature error. At low frequencies, however, the incident vector potential of a gauge in
which it grows like ``1/ω`` (e.g. ``\\mathbf{A} = \\mathbf{E} / (-\\mathrm{j}ω)`` for a plane wave) has a curl part which
is a small remainder of its gradient part: projected from ``\\mathbf{A}``, it is lost in the rounding errors of the
latter, while the curl does not contain the gradient part at all.

The monopole ``d_{00}`` is replaced afterwards, see [`monopoleDatum`](@ref).
"""
function incidentProjection(excitation::PotentialExcitation, radius, L)

    Nϑ = L + 2
    Nφ = 2L + 4

    x, w = gausslegendre(Nϑ)

    ϑs = acos.(x)
    φs = [2π * (j - 1) / Nφ for j in 1:Nφ]

    points_sph = [SVector(radius, ϑ, φ) for ϑ in ϑs, φ in φs]

    # --- sample the data on the sphere, in parallel, as the potentials may be expensive to evaluate
    A = zeros(SVector{3,ComplexF64}, Nϑ, Nφ)
    D = zeros(ComplexF64, Nϑ, Nφ)
    curl = !isnothing(excitation.curlA)
    C = zeros(ComplexF64, Nϑ, Nφ)              # r̂ ⋅ ∇ × A, if the curl is given

    @tasks for ind in eachindex(points_sph)
        point = sph2cart(points_sph[ind])

        A[ind] = convertCartesian2Spherical(excitation.A(point), points_sph[ind])
        D[ind] = excitation.divA(point)
        curl && (C[ind] = sum(excitation.curlA(point) .* point) / radius)
    end

    # --- Fourier coefficients on each circle of latitude, m = -L, …, L
    E = [cis(-m * φ) * (2π / Nφ) for φ in φs, m in (-L):L]

    Aϑm = getindex.(A, 2) * E
    Aφm = getindex.(A, 3) * E
    Dm = D * E
    Cm = C * E

    # --- quadrature in ϑ
    α = zeros(ComplexF64, L + 1, 2L + 1)
    β = zeros(ComplexF64, L + 1, 2L + 1)
    d = zeros(ComplexF64, L + 1, 2L + 1)

    P = zeros(L + 1, L + 1)
    dP = zeros(L + 1, L + 1)
    mQ = zeros(L + 1, L + 1)

    for i in 1:Nϑ

        normalizedLegendre!(P, dP, mQ, L, ϑs[i])

        for n in 0:L, m in (-n):n
            p, dp, mq = normalizedLegendre(P, dP, mQ, n, m)
            col = m + L + 1

            d[n + 1, col] += w[i] * p * Dm[i, col]

            n == 0 && continue

            # the integrals of A ⋅ conj(Ψ) and A ⋅ conj(Φ), the components (ϑ, φ) of Ψ and Φ being
            # (dP̄, j mQ) e^{jmφ} and (-j mQ, dP̄) e^{jmφ}, normalized by |Ψ|² = |Φ|² = n(n + 1)
            α[n + 1, col] += w[i] * (dp * Aϑm[i, col] - im * mq * Aφm[i, col]) / (n * (n + 1))
            β[n + 1, col] += if curl
                -radius * w[i] * p * Cm[i, col] / (n * (n + 1))
            else
                w[i] * (im * mq * Aϑm[i, col] + dp * Aφm[i, col]) / (n * (n + 1))
            end
        end
    end

    return α, β, d
end



"""
    monopoleDatum(monopole::Symbol, excitation::PotentialExcitation, ka)

Returns the effective datum ``d_{00}`` of the monopole, which fixes the residual gauge of the scattered potentials,
see [Monopole Gauges](@ref potentialsGauge).

The coefficient ``c_{00}`` of ``\\mathbf{L}_{00} = ∇(h_0(kr) Y_{00}) / k`` in the scattered vector potential is set by
the formulation `monopole` of the VPIE. With ``∇ ⋅ \\mathbf{A}^\\mathrm{sc} = -k c_{00} h_0(kr) Y_{00} + …`` and
``\\hat{\\mathbf{n}} ⋅ \\mathbf{A}^\\mathrm{sc} = c_{00} h_0'(ka) Y_{00} + …`` on the surface, the conditions closing the
formulations yield

| `monopole` | condition on the surface                                                                       | ``c_{00}``                               |
|:---------- |:---------------------------------------------------------------------------------------------- |:---------------------------------------- |
| `:vpie_c`  | ``∇ ⋅ \\mathbf{A}^\\mathrm{tot} = 0``                                                            | ``d_{00} / (k h_0(ka))``                 |
| `:vpie_v`  | ``∇ ⋅ \\mathbf{A}^\\mathrm{tot} = V``, ``∫ \\hat{\\mathbf{n}} ⋅ \\mathbf{A}^\\mathrm{tot} \\mathrm{d}S = 0`` | ``d_{00} j_1(ka) / (k j_0(ka) h_1(ka))`` |

where, the sources lying outside the sphere, ``∫ \\hat{\\mathbf{n}} ⋅ \\mathbf{A}^\\mathrm{in} \\mathrm{d}S`` is the
integral of ``∇ ⋅ \\mathbf{A}^\\mathrm{in}`` over the ball, whose monopole is ``d_{00} j_0(kr) / j_0(ka) Y_{00}``. For
`:vpie_v` the monopole of the scattered vector potential is ``-V \\mathcal{S}[\\hat{\\mathbf{n}}]`` with
``\\mathcal{S}[\\hat{\\mathbf{n}}] = \\mathrm{j} k a^2 j_1(ka) \\sqrt{4π} \\, \\mathbf{L}_{00}``, the term carrying the
extra unknown ``V`` in the representation of the VPIE.

The monopole of the data is the only coefficient which the scattered potentials can amplify at low frequencies, by
``1 / (ka)^2`` for `:vpie_c`, so that its quadrature error would be amplified as well. Since the sources lie outside
the sphere, ``∇ ⋅ \\mathbf{A}^\\mathrm{in}`` solves the homogeneous Helmholtz equation inside, and its mean over the
surface is exactly ``d_{00} / \\sqrt{4π} = j_0(ka) \\, ∇ ⋅ \\mathbf{A}^\\mathrm{in}(\\mathbf{0})``. The scattered
potentials are then written as for `:vpie_c` with the effective datum ``d_{00} = c_{00} k h_0(ka)``, that is, by the
Wronskian ``j_1 h_0 - j_0 h_1 = -\\mathrm{j} / z^2``,

- `:vpie_c`: ``\\sqrt{4π} \\, j_0(ka) \\, ∇ ⋅ \\mathbf{A}^\\mathrm{in}(\\mathbf{0})``,
- `:vpie_v`: ``\\sqrt{4π} \\, \\mathrm{j} ka \\, j_1(ka) / (\\mathrm{j} - ka) \\, ∇ ⋅ \\mathbf{A}^\\mathrm{in}(\\mathbf{0})``,
  at which the zeros of ``j_0(ka)``, where the formulation alone would be singular, have cancelled.
"""
function monopoleDatum(monopole::Symbol, excitation::PotentialExcitation, ka)

    # the divergence in the center of the sphere determines its mean over the surface
    D₀ = excitation.divA(zero(SVector{3,Float64}))

    if monopole === :vpie_c
        j₀ = iszero(ka) ? one(ka) : sin(ka) / ka
        return sqrt(4π) * j₀ * D₀
    end

    # --- :vpie_v, the series of the spherical Bessel function avoiding the cancellation for small arguments
    j₁ = abs(ka) < 0.1 ? ka / 3 - ka^3 / 30 + ka^5 / 840 - ka^7 / 45360 : (sin(ka) - ka * cos(ka)) / ka^2

    return sqrt(4π) * im * ka * j₁ / (im - ka) * D₀
end



"""
    isConverged(α, β, d, tol)

Returns whether the coefficients of the incident data have decayed, see [`incidentProjection`](@ref): the last three
degrees carry less than the relative accuracy `tol` of the norm, for the tangential data and for the divergence
separately.
"""
function isConverged(α, β, d, tol)

    L = size(α, 1) - 1

    # --- the energy of each degree, the vector spherical harmonics being normalized to n(n + 1)
    eA = [sum(n * (n + 1) * (abs2(α[n + 1, col]) + abs2(β[n + 1, col])) for col in axes(α, 2)) for n in 0:L]
    eD = [sum(abs2(d[n + 1, col]) for col in axes(d, 2)) for n in 0:L]

    decayed(e) = iszero(sum(e)) || sqrt(sum(e[(end - 2):end])) <= tol * sqrt(sum(e))

    return decayed(eA) && decayed(eD)
end
