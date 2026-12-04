# The angular and radial functions of the series for the scattered potentials, see `scattered.jl`. Being shared by
# the projection of the incident data and by the evaluation of the series, they are tabulated for all degrees at once.


"""
    normalizedLegendre!(P, dP, mQ, L, ϑ)

Tabulate the fully normalized associated Legendre functions with the Condon-Shortley phase for ``0 ≤ m ≤ n ≤ L``,
such that the spherical harmonics ``Y_{nm}(ϑ, φ) = \\bar{P}_n^m(\\cos ϑ) \\mathrm{e}^{\\mathrm{j}mφ}`` are orthonormal on
the unit sphere.

The matrices hold `P[n + 1, m + 1]` ``= \\bar{P}_n^m(\\cos ϑ)``, `dP[n + 1, m + 1]` ``= \\mathrm{d}\\bar{P}_n^m /
\\mathrm{d}ϑ``, and `mQ[n + 1, m + 1]` ``= m \\bar{P}_n^m(\\cos ϑ) / \\sin ϑ``. The latter is run through the same
recurrence in ``n`` as ``\\bar{P}_n^m``, seeded without the factor ``\\sin ϑ``, so that it is regular at the poles. The
derivative follows from it for ``m ≥ 1`` and from ``\\bar{P}_n^1`` for ``m = 0``.
"""
function normalizedLegendre!(P, dP, mQ, L, ϑ)

    cosϑ, sinϑ = cos(ϑ), sin(ϑ)

    fill!(P, 0)
    fill!(dP, 0)
    fill!(mQ, 0)

    # --- the recurrences in n, started from the sectoral functions
    pmm = 1 / sqrt(4π) # P̄ₘᵐ

    for m in 0:L
        if m > 0
            qmm = -sqrt((2m + 1) / (2m)) * pmm # P̄ₘᵐ / sin ϑ
            pmm = qmm * sinϑ
            mQ[m + 1, m + 1] = m * qmm
        end

        P[m + 1, m + 1] = pmm

        m == L && break

        P[m + 2, m + 1] = sqrt(2m + 3) * cosϑ * pmm
        m > 0 && (mQ[m + 2, m + 1] = sqrt(2m + 3) * cosϑ * mQ[m + 1, m + 1])

        for n in (m + 2):L
            a = sqrt((4n^2 - 1) / (n^2 - m^2))
            b = sqrt(((n - 1)^2 - m^2) / (4(n - 1)^2 - 1))

            P[n + 1, m + 1] = a * (cosϑ * P[n, m + 1] - b * P[n - 1, m + 1])
            m > 0 && (mQ[n + 1, m + 1] = a * (cosϑ * mQ[n, m + 1] - b * mQ[n - 1, m + 1]))
        end
    end

    # --- sin ϑ dP̄ₙᵐ/dϑ = n cos ϑ P̄ₙᵐ - √((2n + 1)(n² - m²) / (2n - 1)) P̄ₙ₋₁ᵐ, divided by sin ϑ by means of mQ
    for m in 1:L, n in m:L
        dP[n + 1, m + 1] = (n * cosϑ * mQ[n + 1, m + 1] - (n > m ? sqrt((2n + 1) * (n^2 - m^2) / (2n - 1)) * mQ[n, m + 1] : 0.0)) / m
    end

    for n in 1:L
        dP[n + 1, 1] = sqrt(n * (n + 1)) * P[n + 1, 2]
    end

    return nothing
end



"""
    normalizedLegendre(P, dP, mQ, n, m)

Returns ``\\bar{P}_n^m``, ``\\mathrm{d}\\bar{P}_n^m / \\mathrm{d}ϑ``, and ``m \\bar{P}_n^m / \\sin ϑ`` for an order ``m`` of
either sign from the tables of [`normalizedLegendre!`](@ref).

Since ``Y_{n,-m} = (-1)^m \\overline{Y_{nm}}``, the functions of negative order follow from
``\\bar{P}_n^{-m} = (-1)^m \\bar{P}_n^m``.
"""
@inline function normalizedLegendre(P, dP, mQ, n, m)

    mAbs = abs(m)
    sgn = (m < 0 && isodd(mAbs)) ? -1.0 : 1.0

    return sgn * P[n + 1, mAbs + 1], sgn * dP[n + 1, mAbs + 1], (m < 0 ? -sgn : sgn) * mQ[n + 1, mAbs + 1]
end



"""
    hankelPolynomials!(q, s, L, z)

Tabulate the polynomial parts of the spherical Hankel functions ``h_n = h_n^{(2)}`` of the second kind and of their
Riccati derivatives for the degrees ``n = 0, …, L``.

These are defined by

```math
h_n(z) = \\cfrac{\\mathrm{j}^{n+1}}{τ_n} \\, \\cfrac{\\mathrm{e}^{-\\mathrm{j}z}}{z^{n+1}} \\, \\hat{q}_n(z) \\,, \\qquad
(z h_n(z))' = \\cfrac{\\mathrm{j}^{n+1}}{τ_n} \\, \\cfrac{\\mathrm{e}^{-\\mathrm{j}z}}{z^{n+1}} \\, \\hat{s}_n(z) \\,,
```

where ``\\hat{q}_n`` is a polynomial of degree ``n`` with ``\\hat{q}_n(0) = 1`` and leading coefficient
``τ_n = (2\\mathrm{j})^n n! / (2n)!``, and ``\\hat{s}_n = z^2 \\hat{q}_{n-1} / (2n-1) - n \\hat{q}_n``, ``\\hat{s}_0 =
-\\mathrm{j}z``. They follow from the recurrence ``\\hat{q}_{n+1} = \\hat{q}_n - z^2 \\hat{q}_{n-1} / ((2n+1)(2n-1))``
with ``\\hat{q}_0 = 1`` and ``\\hat{q}_1 = 1 + \\mathrm{j}z``.

For ``|z| ≤ 1`` these are written to `q[n + 1]` and `s[n + 1]`. For ``|z| > 1``, where they would exceed the range
of the floating-point numbers for high degrees, the scaled polynomials ``\\breve{q}_n = \\hat{q}_n / (z^n τ_n)`` and
``\\breve{s}_n = \\hat{s}_n / (z^{n+1} τ_n)`` are written instead. They tend to ``1`` and ``-\\mathrm{j}`` for
``z → ∞`` and follow from

```math
\\breve{q}_{n+1} = \\breve{q}_{n-1} - \\mathrm{j} (2n+1) \\breve{q}_n / z \\,, \\qquad
\\breve{s}_n = -\\mathrm{j} \\breve{q}_{n-1} - n \\breve{q}_n / z
```

with ``\\breve{q}_0 = 1`` and ``\\breve{q}_1 = 1 - \\mathrm{j}/z``.

Returns whether the scaled polynomials have been written.
"""
function hankelPolynomials!(q, s, L, z)

    if abs(z) <= 1
        q[1] = one(z)
        s[1] = -im * z
        L == 0 && return false

        q[2] = 1 + im * z
        s[2] = z^2 - q[2] # z² q̂₀ / 1 - 1 q̂₁

        for n in 1:(L - 1)
            q[n + 2] = q[n + 1] - z^2 * q[n] / ((2n + 1) * (2n - 1))
            s[n + 2] = z^2 * q[n + 1] / (2n + 1) - (n + 1) * q[n + 2]
        end

        return false
    end

    # --- scaled by the leading coefficients
    q[1] = one(z)
    s[1] = -im * one(z)
    L == 0 && return true

    q[2] = 1 - im / z
    s[2] = -im * q[1] - q[2] / z

    for n in 1:(L - 1)
        q[n + 2] = q[n] - im * (2n + 1) * q[n + 1] / z
        s[n + 2] = -im * q[n + 1] - (n + 1) * q[n + 2] / z
    end

    return true
end



# the degree in each variable up to which the polynomials of `bivariatePolynomials` are tabulated
const bivariateDegree = 30

# the polynomials of `bivariatePolynomials` are computed in rational arithmetic, which is expensive enough to do it
# once per degree; the lock guards the cache against solutions computed concurrently
const bivariateCache = Dict{Int,Tuple{Matrix{ComplexF64},Matrix{ComplexF64}}}()
const bivariateLock  = ReentrantLock()

"""
    bivariatePolynomials(n::Int)

Returns the coefficients of the bivariate polynomials

```math
\\begin{aligned}
X(z, z_a) &= \\hat{q}_n(z) \\hat{s}_n(z_a) - \\hat{q}_n(z_a) \\hat{s}_n(z) \\,, \\\\
Y(z, z_a) &= (\\hat{s}_n(z) - \\hat{q}_n(z)) \\hat{s}_n(z_a) - n(n+1) \\hat{q}_n(z) \\hat{q}_n(z_a) \\,,
\\end{aligned}
```

see [`hankelPolynomials!`](@ref), as matrices `X[i + 1, j + 1]` and `Y[i + 1, j + 1]` of the coefficients of
``z^i z_a^j``, up to the degree `bivariateDegree` in each variable.

The polynomials make up the radial factors of the divergence channel of the scattered potentials, see
[`radialFactors!`](@ref). Their terms of total degree below two vanish identically, which is where the channel
cancels for ``z, z_a → 0``. The coefficients are therefore computed in exact rational arithmetic, so that these terms
are exactly zero. They are cached per degree ``n``.
"""
function bivariatePolynomials(n::Int)

    lock(bivariateLock) do
        get!(bivariateCache, n) do

            R = Complex{Rational{BigInt}}
            jpow(j) = (R(1), R(im), R(-1), R(-im))[mod(j, 4) + 1]

            # --- the coefficients of zʲ of q̂ₙ, j = 0, …, n, and of ŝₙ, j = 0, …, n + 1
            q = zeros(R, n + 2)
            c = big(1) // big(1)

            for j in 0:n
                j > 0 && (c *= big(n - j + 1) // (big(2n - j + 1) * j))
                q[j + 1] = c * big(2)^j * jpow(j)
            end

            s = [R((j - n) * (j <= n ? q[j + 1] : 0) - im * (j > 0 ? q[j] : 0)) for j in 0:(n + 1)]

            qj(j) = j <= n ? q[j + 1] : R(0)

            # --- the products, rounded once the cancelling terms are exactly zero
            K = min(bivariateDegree, n + 1)

            X = zeros(ComplexF64, K + 1, K + 1)
            Y = zeros(ComplexF64, K + 1, K + 1)

            for i in 0:K, j in 0:K
                X[i + 1, j + 1] = ComplexF64(qj(i) * s[j + 1] - s[i + 1] * qj(j))
                Y[i + 1, j + 1] = ComplexF64((s[i + 1] - qj(i)) * s[j + 1] - n * (n + 1) * qj(i) * qj(j))
            end

            (X, Y)
        end
    end
end
