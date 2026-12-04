@testsnippet PotentialSetup begin

    using SphericalScattering
    using StaticArrays
    using LinearAlgebra

    const SS = SphericalScattering

    relerr(x, y) = norm(norm.(x .- y)) / norm(norm.(y))
    tang(v, n) = v - sum(v .* n) * n # the tangential part, without conjugation

    # ----- the sphere and points on it, outside, and inside
    a = 1.0
    sp = PECSphere(; radius=a)

    function spherePoints(r; nϑ=9, nφ=10)
        return [
            r * SVector(sin(ϑ) * cos(φ), sin(ϑ) * sin(φ), cos(ϑ)) for ϑ in range(0.1, π - 0.1; length=nϑ) for
            φ in range(0, 2π; length=nφ + 1)[1:(end - 1)]
        ]
    end

    surf = spherePoints(a)
    outside = vcat(
        [1.7 * SVector(sin(ϑ) * cos(φ), sin(ϑ) * sin(φ), cos(ϑ)) for ϑ in range(0.0, π; length=7) for φ in (0.3, 2.0, 4.5)],
        [SVector(0.3, -1.2, 0.9), SVector(-2.5, 0.4, -0.2)],
    )

    𝜀 = SphericalScattering.ε0
    𝜇 = SphericalScattering.μ0

    ẑ = SVector(0.0, 0.0, 1.0)
    x̂ = SVector(1.0, 0.0, 0.0)
    ŷ = SVector(0.0, 1.0, 0.0)

    # ----- incident fields given by their Lorenz-gauge potentials (A, ∇⋅A, ∇×A, ∇×∇×A), all with their sources
    #       outside the sphere

    # plane wave E = -x̂ exp(-jkz) in a gauge whose potentials stay bounded for f → 0
    function planeWaveLF(f)
        s = sqrt(𝜀 * 𝜇)
        k = 2π * f * s

        A(x) = x[1] * s * cis(-k * x[3]) * ẑ
        divA(x) = -im * k * s * x[1] * cis(-k * x[3])
        curlA(x) = -s * cis(-k * x[3]) * ŷ
        curlcurlA(x) = -im * k * s * cis(-k * x[3]) * x̂

        return PotentialExcitation(; frequency=f, A=A, divA=divA, curlA=curlA, curlcurlA=curlcurlA)
    end

    # the same plane wave in a gauge whose divergence has a monopole over the sphere: the gauge function
    # χ = s a exp(-jk ŝ⋅x) / k, which solves the Helmholtz equation, enters as A + ∇χ and Φ - jωχ, the fields being
    # left unchanged
    function planeWaveGauged(f; ŝ=normalize(SVector(0.3, -0.4, 0.5)))
        s = sqrt(𝜀 * 𝜇)
        k = 2π * f * s

        ex = planeWaveLF(f)

        A(x) = ex.A(x) - im * s * a * cis(-k * dot(ŝ, x)) * ŝ # A + ∇χ
        divA(x) = ex.divA(x) - k * s * a * cis(-k * dot(ŝ, x)) # ∇⋅A + ∇²χ = ∇⋅A - k²χ

        return PotentialExcitation(; frequency=f, A=A, divA=divA, curlA=ex.curlA, curlcurlA=ex.curlcurlA)
    end

    # the same plane wave in the gauge A = E / (-jω), which grows like 1/ω
    function planeWave1ω(f)
        s = sqrt(𝜀 * 𝜇)
        k = 2π * f * s
        ω = 2π * f

        A(x) = cis(-k * x[3]) / (im * ω) * x̂
        curlA(x) = -s * cis(-k * x[3]) * ŷ

        return PotentialExcitation(; frequency=f, A=A, divA=x -> complex(0.0), curlA=curlA, curlcurlA=x -> k^2 * A(x))
    end

    # electric dipole of moment p at r₀
    function electricDipole(p, r₀, f)
        k = 2π * f * sqrt(𝜀 * 𝜇)
        ω = 2π * f

        function A(x)
            R = norm(x - r₀)
            return im * ω * 𝜇 * cis(-k * R) / (4π * R) * p
        end

        function divA(x)
            d = x - r₀
            R = norm(d)
            return -sum(A(x) .* d) / R * (im * k + 1 / R)
        end

        function curlA(x)
            d = x - r₀
            R = norm(d)
            return -(im * k + 1 / R) * (d / R × A(x))
        end

        function curlcurlA(x)
            d = x - r₀
            R = norm(d)
            n = d / R
            return (-k^2 + 3im * k / R + 3 / R^2) * sum(A(x) .* n) * n + (k^2 - im * k / R - 1 / R^2) * A(x)
        end

        return PotentialExcitation(; frequency=f, A=A, divA=divA, curlA=curlA, curlcurlA=curlcurlA)
    end

    # magnetic dipole of moment m at r₀
    function magneticDipole(m, r₀, f)
        k = 2π * f * sqrt(𝜀 * 𝜇)

        function A(x)
            d = x - r₀
            R = norm(d)
            return (im * k + 1 / R) * cis(-k * R) / (4π * R) * (d × m) / R
        end

        function curlA(x)
            d = x - r₀
            R = norm(d)
            n = d / R
            G = cis(-k * R) / (4π * R)
            return G * (k^2 - 3im * k / R - 3 / R^2) * sum(m .* n) * n - G * (k^2 - im * k / R - 1 / R^2) * m
        end

        return PotentialExcitation(; frequency=f, A=A, divA=x -> complex(0.0), curlA=curlA, curlcurlA=x -> k^2 * A(x))
    end

    # electric ring current, as a quadrature of N current elements
    function electricRing(radius, center, normal, N, f)
        k = 2π * f * sqrt(𝜀 * 𝜇)

        n̂ = normalize(normal)
        e₁ = normalize(x̂ - dot(x̂, n̂) * n̂)
        e₂ = n̂ × e₁

        φs = range(0, 2π; length=N + 1)[1:(end - 1)]
        element(φ) = center + radius * (cos(φ) * e₁ + sin(φ) * e₂)
        tangent(φ) = -sin(φ) * e₁ + cos(φ) * e₂

        function A(x)
            return 𝜇 * radius * 2π / N * sum(φs) do φ
                R = norm(x - element(φ))
                return cis(-k * R) / (4π * R) * tangent(φ)
            end
        end

        function curlA(x)
            return 𝜇 * radius * 2π / N * sum(φs) do φ
                d = x - element(φ)
                R = norm(d)
                return -(im * k + 1 / R) * (d / R × (cis(-k * R) / (4π * R) * tangent(φ)))
            end
        end

        return PotentialExcitation(; frequency=f, A=A, divA=x -> complex(0.0), curlA=curlA, curlcurlA=x -> k^2 * A(x))
    end

    source = SVector(0.0, 0.0, 2.0)

    excitations(f) = [
        "plane wave" => planeWaveLF(f),
        "plane wave, 1/ω gauge" => planeWave1ω(f),
        "electric dipole" => electricDipole(SVector(1.0, 0.5, 0.2), SVector(1.2, -0.8, 1.1), f),
        "magnetic dipole" => magneticDipole(SVector(0.3, 0.0, 1.0), SVector(0.0, 0.4, 2.0), f),
        "electric ring" => electricRing(0.3, source, SVector(0.2, 0.0, 1.0), 32, f),
    ]

    # ----- 4th-order central differences of a vector- or scalar-valued function F at x
    function ∂(F, x, i, h)
        e = SVector{3}(j == i ? 1.0 : 0.0 for j in 1:3)
        return (-F(x + 2h * e) + 8F(x + h * e) - 8F(x - h * e) + F(x - 2h * e)) / (12h)
    end

    function ∂²(F, x, i, h)
        e = SVector{3}(j == i ? 1.0 : 0.0 for j in 1:3)
        return (-F(x + 2h * e) + 16F(x + h * e) - 30F(x) + 16F(x - h * e) - F(x - 2h * e)) / (12h^2)
    end
end



@testitem "Potentials: building blocks" setup = [PotentialSetup] begin

    using FastGaussQuadrature: gausslegendre

    # ----- the ratios of the spherical Hankel functions against their finite sums in BigFloat
    function h2(n, z)
        zb = Complex{BigFloat}(z)
        s = sum(factorial(big(n + k)) / (factorial(big(k)) * factorial(big(n - k))) * (2im * zb)^(-k) for k in 0:n)
        return ComplexF64(im^(n + 1) * exp(-im * zb) / zb * s)
    end

    dzh2(n, z) = z * h2(n - 1, z) - n * h2(n, z) # (z hₙ)'

    for (ka, z) in ((0.3, 0.45), (0.3, 2.0), (2.0, 7.0), (0.05, 30.0)) # unscaled, mixed, and scaled polynomials
        sol = potentialsolution(sp, planeWaveLF(ka / (2π * a * sqrt(𝜀 * 𝜇))))
        buffers = SS.PotentialBuffers(sol.L)
        SS.radialFactors!(buffers, sol, z / sol.k)

        for n in 1:(sol.L)
            @test buffers.ρq[n + 1] ≈ h2(n, z) / h2(n, ka) rtol = 1e-13
            @test buffers.ρs[n + 1] ≈ dzh2(n, z) / dzh2(n, ka) rtol = 1e-13
        end
    end

    # ----- the normalized Legendre functions: derivative, m / sin ϑ, Condon-Shortley phase, orthonormality
    L = 12
    P, dP, mQ, P₊, P₋, aux = (zeros(L + 1, L + 1) for _ in 1:6)
    ϑ, h = 0.7, 1e-6

    SS.normalizedLegendre!(P, dP, mQ, L, ϑ)
    SS.normalizedLegendre!(P₊, aux, copy(aux), L, ϑ + h)
    SS.normalizedLegendre!(P₋, aux, copy(aux), L, ϑ - h)

    @test maximum(abs.((P₊ .- P₋) / (2h) .- dP)) < 1e-8
    @test maximum(abs(mQ[n + 1, m + 1] - m * P[n + 1, m + 1] / sin(ϑ)) for n in 0:L for m in 0:n) < 1e-13
    @test P[2, 2] ≈ -sqrt(3 / (8π)) * sin(ϑ)

    x, w = gausslegendre(20)
    for m in (0, 2, 5)
        G = zeros(L + 1, L + 1)

        for (xᵢ, wᵢ) in zip(x, w)
            SS.normalizedLegendre!(P, dP, mQ, L, acos(xᵢ))
            G .+= 2π * wᵢ .* (P[:, m + 1] * P[:, m + 1]')
        end

        @test maximum(abs.(G[(m + 1):end, (m + 1):end] - I)) < 1e-13
    end

    # ----- the cancelling channel: exactly vanishing constant and linear terms, and agreement with the direct
    #       difference where that one is still accurate
    for n in (1, 2, 7, 40)
        X, Y = SS.bivariatePolynomials(n)

        @test X[1, 1] == 0 && X[1, 2] == 0 && X[2, 1] == 0
        @test Y[1, 1] == 0 && Y[1, 2] == 0 && Y[2, 1] == 0

        z, za = 0.4 + 0im, 0.25 + 0im
        q, s, qa, sa = (zeros(ComplexF64, n + 1) for _ in 1:4)
        SS.hankelPolynomials!(q, s, n, z)
        SS.hankelPolynomials!(qa, sa, n, za)

        K = size(X, 1) - 1
        @test sum(X[i + 1, j + 1] * z^i * za^j for i in 0:K, j in 0:K) ≈ q[n + 1] * sa[n + 1] - qa[n + 1] * s[n + 1] rtol = 1e-9
        @test sum(Y[i + 1, j + 1] * z^i * za^j for i in 0:K, j in 0:K) ≈
            (s[n + 1] - q[n + 1]) * sa[n + 1] - n * (n + 1) * q[n + 1] * qa[n + 1] rtol = 1e-9
    end
end



@testitem "Potentials: boundary conditions" setup = [PotentialSetup] begin

    ns = normalize.(surf)

    for f in (1e6, 3e8), (name, ex) in excitations(f)

        Ai = field(ex, VectorPotential(surf))
        Φi = field(ex, ScalarPotential(surf))

        # ∇⋅A^in vanishes for some excitations, hence Φ is measured against cA, which has its units
        scale = norm(Φi) + norm(norm.(Ai)) / sqrt(𝜀 * 𝜇)

        for monopole in (:vpie_v, :vpie_c)
            sol = potentialsolution(PECSphere(; radius=a, monopole=monopole), ex)

            # n̂ × A^tot = 0 and Φ^tot constant on the surface
            As = scatteredfield(sol, VectorPotential(surf))
            Φt = scatteredfield(sol, ScalarPotential(surf)) .+ Φi

            @test all(isfinite, norm.(As))
            @test norm(norm.(tang.(As .+ Ai, ns))) <= 1e-10 * norm(norm.(tang.(Ai, ns)))
            @test maximum(abs.(Φt .- sum(Φt) / length(Φt))) <= 1e-10 * scale / sqrt(length(Φt))

            monopole === :vpie_c && @test norm(Φt) <= 1e-10 * scale
        end
    end
end



@testitem "Potentials: monopole gauges" setup = [PotentialSetup] begin

    using FastGaussQuadrature: gausslegendre

    # the two formulations of the VPIE fixing the constant V = ∇⋅A^tot on the surface, for an excitation whose
    # divergence has a monopole, checked by means of the mean of n̂⋅A over a sphere of radius r:
    #     :vpie_v   V is the extra unknown, ∫ n̂⋅A^tot dS = 0 on the surface; the monopole of A^sc is that of
    #               -V S[n̂], whose mean of n̂⋅A^sc is -V j k a² j₁(ka) h₀'(kr)
    #     :vpie_c   V = 0, the flux of A^tot being an unknown
    f = 1e8
    k = 2π * f * sqrt(𝜀 * 𝜇)
    ω = 2π * f

    ex = electricDipole(SVector(1.0, 0.5, 0.2), SVector(1.2, -0.8, 1.1), f)

    x, w = gausslegendre(40)
    grid(r) = [r * SVector(sqrt(1 - xᵢ^2) * cos(φ), sqrt(1 - xᵢ^2) * sin(φ), xᵢ) for xᵢ in x for φ in 2π * (0:79) / 80]
    weights = [wᵢ * 2π / 80 for wᵢ in w for _ in 1:80]

    meanflux(A, r) = sum(weights .* map((Aᵢ, p) -> sum(Aᵢ .* normalize(p)), A, grid(r))) / (4π)
    meanflux(sol::SS.PotentialMieSolution, r) = meanflux(scatteredfield(sol, VectorPotential(grid(r))), r)

    V(sol) = -im * ω * 𝜀 * 𝜇 * (scatteredfield(sol, ScalarPotential([surf[1]]))[1] + field(ex, ScalarPotential([surf[1]]))[1])

    h₀′(z) = cis(-z) * (1 / z - im / z^2)
    j₁(z) = (sin(z) - z * cos(z)) / z^2

    # the formulations are those of the spheres
    vpie_v = potentialsolution(PECSphere(; radius=a), ex)
    vpie_c = potentialsolution(PECSphere(; radius=a, monopole=:vpie_c), ex)

    # the incident flux through the surface, which the excitation has to provide for the test to be meaningful
    fluxin = meanflux(field(ex, VectorPotential(grid(a))), a)
    @test abs(fluxin) > 1e-3 * norm(norm.(field(ex, VectorPotential(surf)))) / sqrt(length(surf))

    @test abs(meanflux(vpie_v, a) + fluxin) <= 1e-10 * abs(fluxin)
    @test meanflux(vpie_v, 1.5) ≈ -V(vpie_v) * im * k * a^2 * j₁(k * a) * h₀′(k * 1.5) rtol = 1e-10

    @test abs(V(vpie_c)) <= 1e-10 * abs(V(vpie_v))
    @test abs(meanflux(vpie_c, a) + fluxin) > 1e-3 * abs(fluxin)

    # ----- the keyword overrides the formulation of the sphere
    @test potentialsolution(PECSphere(; radius=a), ex; monopole=:vpie_c).d ≈ vpie_c.d
    @test potentialsolution(PECSphere(; radius=a, monopole=:vpie_c), ex; monopole=:vpie_v).d ≈ vpie_v.d

    # ----- the fields do not depend on the formulation
    @test relerr(scatteredfield(vpie_c, ElectricField(outside)), scatteredfield(vpie_v, ElectricField(outside))) < 1e-12
    @test relerr(scatteredfield(vpie_c, MagneticField(outside)), scatteredfield(vpie_v, MagneticField(outside))) < 1e-12

    # ----- at the zeros of j₀(ka) :vpie_v stays finite, the pole being cancelled by the monopole of the data
    fπ = 1 / (2 * a * sqrt(𝜀 * 𝜇)) # ka = π
    sol = potentialsolution(sp, electricDipole(SVector(1.0, 0.5, 0.2), SVector(1.2, -0.8, 1.1), fπ))

    @test all(isfinite, norm.(scatteredfield(sol, VectorPotential(outside))))
end



@testitem "Potentials: electrostatic limit of the formulations" setup = [PotentialSetup] begin

    # only for ω → 0 do the formulations take a physical meaning: the scattered scalar potential of :vpie_c (V = 0)
    # tends to that of the grounded sphere, which carries the image charge -4πεaΦ^in(0); that of :vpie_v to that of the
    # isolated, uncharged sphere, which takes the potential Φ^in(0) of the incident field at its center. The fields
    # are those of the uncharged sphere either way: the image charge is compensated by the monopole of A^sc, as a
    # time-harmonic field cannot charge the sphere
    f = 1e-30
    ex = electricDipole(SVector(0.2, -0.3, 1.0), SVector(0.4, -0.6, 1.8), f) # with a radial component: Φ^in(0) ≠ 0

    Φ₀ = field(ex, ScalarPotential([zero(SVector{3,Float64})]))[1]
    Φi = field(ex, ScalarPotential(surf))

    vpie_c = potentialsolution(PECSphere(; radius=a, monopole=:vpie_c), ex)
    vpie_v = potentialsolution(PECSphere(; radius=a, monopole=:vpie_v), ex)

    @test abs(Φ₀) > 1e-3 * maximum(abs.(Φi))

    @test norm(scatteredfield(vpie_c, ScalarPotential(surf)) .+ Φi) <= 1e-10 * norm(Φi)
    @test scatteredfield(vpie_v, ScalarPotential(surf)) .+ Φi ≈ fill(Φ₀, length(surf)) rtol = 1e-10

    ΔΦ = scatteredfield(vpie_c, ScalarPotential(outside)) .- scatteredfield(vpie_v, ScalarPotential(outside))
    @test ΔΦ ≈ [-Φ₀ * a / norm(x) for x in outside] rtol = 1e-10

    @test relerr(scatteredfield(vpie_c, ElectricField(outside)), scatteredfield(vpie_v, ElectricField(outside))) < 1e-10
end



@testitem "Potentials: differential identities" setup = [PotentialSetup] begin

    f = 1e8
    k = 2π * f * sqrt(𝜀 * 𝜇)
    ω = 2π * f

    for (name, ex) in excitations(f)[[1, 3, 4]], monopole in (:vpie_v, :vpie_c)

        sol = potentialsolution(PECSphere(; radius=a, monopole=monopole), ex)

        A(x) = scatteredfield(sol, VectorPotential([x]))[1]
        Φ(x) = scatteredfield(sol, ScalarPotential([x]))[1]

        for x in (SVector(0.3, -1.2, 0.9), SVector(-1.1, 0.8, 1.3))
            h = 1e-3
            Ax = A(x)

            scale = norm(Ax) + abs(Φ(x)) * 𝜀 * 𝜇 * ω / k # A and kΦ / ω have the same units

            # vector Helmholtz equation
            @test norm(sum(∂²(A, x, i, h) for i in 1:3) + k^2 * Ax) <= 1e-6 * k^2 * scale

            # Lorenz gauge: ∇⋅A = -jωεμΦ
            @test abs(sum(∂(A, x, i, h)[i] for i in 1:3) + im * ω * 𝜀 * 𝜇 * Φ(x)) <= 1e-7 * k * scale

            # E = -jωA - ∇Φ and μH = ∇×A
            E = scatteredfield(sol, ElectricField([x]))[1]
            @test norm(E - (-im * ω * Ax - SVector{3}(∂(Φ, x, i, h) for i in 1:3))) <= 1e-7 * norm(E)

            J = [∂(A, x, i, h) for i in 1:3] # J[i] = ∂A/∂xᵢ
            H = scatteredfield(sol, MagneticField([x]))[1]
            @test norm(𝜇 * H - SVector(J[2][3] - J[3][2], J[3][1] - J[1][3], J[1][2] - J[2][1])) <= 1e-7 * norm(𝜇 * H)
        end
    end
end



@testitem "Potentials: fields from the potentials" setup = [PotentialSetup] begin

    # the fields obtained by numerical differentiation of the scattered potentials, E = -jωA - ∇Φ and μH = ∇×A, for
    # each formulation of the VPIE, against the series of the plane wave, which does not involve the potentials. In the
    # gauge of the incident potentials ∇⋅A^in has a monopole, so that the scattered potentials differ between the
    # formulations, whereas the fields must not
    points = (SVector(0.3, -1.2, 0.9), SVector(-1.1, 0.8, 1.3), SVector(0.9, 0.2, -0.6))
    h = 1e-3

    for f in (1e6, 1e8, 3e8)
        ω = 2π * f
        pw = planeWave(; frequency=f, amplitude=-1.0)

        monopoles = Dict{Symbol,Any}()

        for monopole in (:vpie_v, :vpie_c)
            sphere = PECSphere(; radius=a, monopole=monopole)
            sol = potentialsolution(sphere, planeWaveGauged(f))

            A(x) = scatteredfield(sol, VectorPotential([x]))[1]
            Φ(x) = scatteredfield(sol, ScalarPotential([x]))[1]

            for x in points
                J = [∂(A, x, i, h) for i in 1:3] # J[i] = ∂A/∂xᵢ

                E = -im * ω * A(x) - SVector{3}(∂(Φ, x, i, h) for i in 1:3)
                H = SVector(J[2][3] - J[3][2], J[3][1] - J[1][3], J[1][2] - J[2][1]) / 𝜇

                Eref = scatteredfield(sphere, pw, ElectricField([x]))[1]
                Href = scatteredfield(sphere, pw, MagneticField([x]))[1]

                @test norm(E - Eref) <= 1e-7 * norm(Eref)
                @test norm(H - Href) <= 1e-7 * norm(Href)
            end

            monopoles[monopole] = sol.d[1, sol.L + 1]
        end

        # the formulations do lead to different potentials
        @test abs(monopoles[:vpie_v] - monopoles[:vpie_c]) > 1e-3 * abs(monopoles[:vpie_c])
    end
end



@testitem "Potentials: fields against other excitations" setup = [PotentialSetup] begin

    pts = [1.7 * SVector(sin(ϑ) * cos(φ), sin(ϑ) * sin(φ), cos(ϑ)) for ϑ in range(0.3, π - 0.3; length=7) for φ in (0.3, 2.0, 4.5)]

    for f in (1e6, 1e8, 3e8)

        # ----- the plane wave E = -x̂ exp(-jkz)
        sol = potentialsolution(sp, planeWaveLF(f))
        pw = planeWave(; frequency=f, amplitude=-1.0)

        for Q in (ElectricField, MagneticField, FarField)
            @test relerr(scatteredfield(sol, Q(outside)), scatteredfield(sp, pw, Q(outside))) < 1e-12
        end

        # ----- the dipoles on the z-axis, whose normalization follows from their incident electric fields. The
        #       series of the dipoles converge to a few digits only for the electric field of the Hertzian dipole and
        #       for the magnetic field of the Fitzgerald dipole, which are compared loosely
        tight, loose = 1e-10, 3e-4

        dipoles = [
            (electricDipole(ẑ, source, f), HertzianDipole(; frequency=f, position=source), (E=loose, H=tight, F=tight)),
            (magneticDipole(ẑ, source, f), FitzgeraldDipole(; frequency=f, position=source), (E=tight, H=loose, F=tight)),
        ]

        for (ex, dipole, tol) in dipoles
            Ei = field(ex, ElectricField(pts))
            Eref = field(dipole, ElectricField(pts))
            c = sum(conj.(reduce(vcat, Eref)) .* reduce(vcat, Ei)) / sum(abs2, reduce(vcat, Eref))

            @test relerr(Ei, c .* Eref) < 1e-12

            sol = potentialsolution(sp, ex)

            for (Q, key) in ((ElectricField, :E), (MagneticField, :H), (FarField, :F))
                @test relerr(scatteredfield(sol, Q(pts)), c .* scatteredfield(sp, dipole, Q(pts))) < getproperty(tol, key)
            end
        end
    end
end



@testitem "Potentials: far fields" setup = [PotentialSetup] begin

    f = 1e8
    k = 2π * f * sqrt(𝜀 * 𝜇)

    directions = [normalize(SVector(0.3, -0.5, 0.8)), normalize(SVector(-1.0, 0.2, -0.1))]
    R = 1e5

    for (name, ex) in excitations(f)

        sol = potentialsolution(sp, ex)

        for (Q, Q∞) in
            ((VectorPotential, VectorPotentialFarField), (ScalarPotential, ScalarPotentialFarField), (ElectricField, FarField))
            near = scatteredfield(sol, Q(R .* directions))
            far = scatteredfield(sol, Q∞(directions))

            if all(iszero, far) # Φ vanishes for the excitations with ∇⋅A^in = 0
                @test all(iszero, near)
            else
                @test relerr(near, cis(-k * R) / R .* far) < 1e-4 # the corrections are of order 1 / (kR)
            end
        end
    end
end



@testitem "Potentials: total field" setup = [PotentialSetup] begin

    f = 1e8
    ex = planeWaveLF(f)
    pts = vcat(outside, [SVector(0.1, 0.2, 0.3)])

    At = field(sp, ex, VectorPotential(pts))

    @test At[1:(end - 1)] ≈ field(ex, VectorPotential(outside)) .+ scatteredfield(sp, ex, VectorPotential(outside))
    @test At[end] == zero(At[end]) # inside the PEC both parts vanish

    Et = field(sp, ex, ElectricField(outside))
    @test relerr(Et, field(sp, planeWave(; frequency=f, amplitude=-1.0), ElectricField(outside))) < 1e-10

    # the formulation is passed on to the scattered potentials
    Φt = field(sp, ex, ScalarPotential(surf); monopole=:vpie_c)
    @test norm(Φt) <= 1e-10 * norm(field(ex, ScalarPotential(surf)))
end



@testitem "Potentials: low frequencies" setup = [PotentialSetup] begin

    # ----- the static limit of the plane wave, Φ^in → x: the conducting sphere in the uniform field E = -x̂ scatters
    #       Φ^sc = -x a³ / r³ and E^sc = -∇Φ^sc
    for f in (1e-30, 1e-20, 1e-10) # the corrections of order kr stay below 1e-10
        sol = potentialsolution(sp, planeWaveLF(f))

        Φs = scatteredfield(sol, ScalarPotential(outside))
        Es = scatteredfield(sol, ElectricField(outside))

        @test Φs ≈ [-x[1] * a^3 / norm(x)^3 for x in outside] rtol = 1e-10
        @test relerr(Es, [a^3 * (x̂ / norm(x)^3 - 3 * x[1] * x / norm(x)^5) for x in outside]) < 1e-10
    end

    # ----- all excitations: finite potentials and fields, which converge for f → 0. The potentials themselves may
    #       scale with a power of f, which is removed. The magnetic field is not checked for the gauge growing like
    #       1/ω: its curl part, from which H is computed, is a remainder of the order (ka)² of the gradient part
    for (name, _) in excitations(1.0)
        results = Dict{Float64,Any}()

        for f in (1e-30, 1e-20)
            ex = Dict(excitations(f))[name]
            sol = potentialsolution(sp, ex)

            results[f] = (
                A=scatteredfield(sol, VectorPotential(outside)),
                Φ=scatteredfield(sol, ScalarPotential(outside)),
                E=scatteredfield(sol, ElectricField(outside)),
                H=scatteredfield(sol, MagneticField(outside)),
            )

            @test all(isfinite, norm.(results[f].A)) && all(isfinite, results[f].Φ) && all(isfinite, norm.(results[f].E))
        end

        for q in (:A, :Φ, :E, :H)
            q == :H && name == "plane wave, 1/ω gauge" && continue

            x30, x20 = getproperty(results[1e-30], q), getproperty(results[1e-20], q)
            n30, n20 = norm(norm.(x30)), norm(norm.(x20))

            (iszero(n30) && iszero(n20)) && continue

            p = round(log10(n20 / n30) / 10) # the integer power of f the quantity scales with
            @test relerr(x20, x30 .* 10.0^(10p)) < 1e-8
        end
    end

    # ----- gauge invariance: both plane-wave gauges yield the same electric field at all frequencies, although
    #       their potentials differ by up to 30 orders of magnitude, and the same magnetic field where the 1/ω gauge
    #       does not cancel
    for f in (1e-30, 1e-10, 1e2, 1e8)
        s₁ = potentialsolution(sp, planeWaveLF(f))
        s₂ = potentialsolution(sp, planeWave1ω(f))

        @test relerr(scatteredfield(s₂, ElectricField(outside)), scatteredfield(s₁, ElectricField(outside))) < 1e-10
        f >= 1e8 && @test relerr(scatteredfield(s₂, MagneticField(outside)), scatteredfield(s₁, MagneticField(outside))) < 1e-10
    end
end



@testitem "Potentials: errors" setup = [PotentialSetup] begin

    f = 1e8
    ex = planeWaveLF(f)

    # ----- the excitation
    @test_throws ErrorException PotentialExcitation(; frequency=0.0, A=x -> x, divA=x -> 0.0)
    @test_throws ErrorException field(ex, FarField(outside))
    @test_throws ErrorException field(PotentialExcitation(; frequency=f, A=ex.A, divA=ex.divA), ElectricField(outside))
    @test_throws ErrorException field(PotentialExcitation(; frequency=f, A=ex.A, divA=ex.divA), MagneticField(outside))
    @test_throws ErrorException field(ex, DisplacementField(outside))

    # ----- the scatterers, the formulations, and the quantities
    @test_throws ErrorException potentialsolution(DielectricSphere(; radius=a, filling=Medium(2𝜀, 𝜇)), ex)
    @test_throws ErrorException scatteredfield(DielectricSphere(; radius=a, filling=Medium(2𝜀, 𝜇)), ex, VectorPotential(outside))
    @test_throws ErrorException scatteredfield(HardSphere(; radius=a), ex, VectorPotential(outside))
    @test_throws ErrorException PECSphere(; radius=a, monopole=:coulomb)
    @test_throws ErrorException potentialsolution(sp, ex; monopole=:coulomb)
    @test_throws ErrorException potentialsolution(sp, ex; monopole=:noflux)
    @test_throws ErrorException scatteredfield(sp, ex, DisplacementField(outside))

    # ----- the incident far field does not exist, hence neither does the total one
    @test_throws ErrorException field(sp, ex, FarField(outside))

    # ----- a given truncation is used as it is
    @test potentialsolution(sp, ex; parameter=Parameter(7, 1e-12)).L == 7
end
