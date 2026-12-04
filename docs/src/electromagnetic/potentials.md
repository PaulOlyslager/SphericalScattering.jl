# [Potentials](@id potentialsEx)

---
## Definition

An incident field can be given by its potentials instead of its fields: by the vector potential ``\bm A^\mathrm{in}`` in the Lorenz gauge, from which the scalar potential and the fields follow as
```math
\Phi^\mathrm{in} = \cfrac{\mathrm{j}}{\omega \varepsilon \mu} \nabla \cdot \bm A^\mathrm{in} \,, \qquad
\bm e^\mathrm{in} = -\mathrm{j} \omega \bm A^\mathrm{in} - \nabla \Phi^\mathrm{in} \,, \qquad
\bm h^\mathrm{in} = \cfrac{1}{\mu} \nabla \times \bm A^\mathrm{in} \,.
```
The incident data on the surface of the sphere are expanded numerically, so that any incident field whose sources lie outside the sphere can be prescribed, at any position and orientation.

For this excitation the scattered potentials are computed, besides the scattered fields. These are not the single-layer potentials ``\mu \mathcal{S}[\bm j]`` and ``\mathcal{S}[\rho] / \varepsilon`` of the current and the charge induced on a PEC sphere, which are fixed only up to a gauge. Instead, as in the vector potential integral equations (VPIE), the scattered vector potential ``\bm A^\mathrm{sc}`` is defined as the outgoing solution of the vector Helmholtz equation which satisfies
```math
\hat{\bm n} \times (\bm A^\mathrm{sc} + \bm A^\mathrm{in}) = \bm 0 \,, \qquad
\nabla \cdot (\bm A^\mathrm{sc} + \bm A^\mathrm{in}) = V
```
on the surface ``\Gamma`` of the sphere for a constant ``V``. The scattered scalar potential follows from the Lorenz gauge, ``\Phi^\mathrm{sc} = \mathrm{j} \nabla \cdot \bm A^\mathrm{sc} / (\omega \varepsilon \mu)``, so that the total scalar potential is constant on the conductor.

The constant ``V`` is a residual gauge freedom, the outgoing monopole ``\nabla h_0^{(2)}(kr)``, which is fixed as in one of the two formulations of the VPIE, see [Monopole Gauges](@ref potentialsGauge). For each of them the problem is uniquely solvable for every real ``k > 0``: up to the monopole, ``\nabla \cdot \bm A^\mathrm{sc}`` solves an exterior Dirichlet problem, after which the remainder of ``\bm A^\mathrm{sc}`` is divergence free with a vanishing tangential trace.

The scattered potentials depend on the gauge of the incident potentials, which is why the excitation is given by its potentials rather than by its fields. The scattered fields ``\bm e^\mathrm{sc} = -\mathrm{j} \omega \bm A^\mathrm{sc} - \nabla \Phi^\mathrm{sc}`` and ``\bm h^\mathrm{sc} = \nabla \times \bm A^\mathrm{sc} / \mu`` depend on neither choice and coincide with those of the other excitations, e.g., of the [plane wave](@ref pwAPI).


---
## [API](@id potentialsAPI)

The API provides the following constructor with default values:
```@docs
PotentialExcitation
```

For example, the plane wave ``\bm e^\mathrm{in} = -\hat{\bm x} \, \mathrm{e}^{-\mathrm{j} k z}`` is given in a gauge whose potentials stay bounded for ``\omega \rightarrow 0`` by
```julia
using SphericalScattering, StaticArrays

f = 1e8
s = sqrt(ε0 * μ0)
k = 2π * f * s

ex = PotentialExcitation(;
    frequency = f,
    A         = x -> x[1] * s * cis(-k * x[3]) * SVector(0.0, 0.0, 1.0),
    divA      = x -> -im * k * s * x[1] * cis(-k * x[3]),
    curlA     = x -> -s * cis(-k * x[3]) * SVector(0.0, 1.0, 0.0),
    curlcurlA = x -> -im * k * s * cis(-k * x[3]) * SVector(1.0, 0.0, 0.0),
)
```
for which ``\Phi^\mathrm{in} = x \, \mathrm{e}^{-\mathrm{j} k z}``.

!!! note
    The sources of the incident field have to lie outside the sphere. The potentials then solve the homogeneous Helmholtz equation inside it, which is employed to evaluate the monopole of ``\nabla \cdot \bm A^\mathrm{in}`` exactly, see [Monopole Gauges](@ref potentialsGauge).

!!! tip
    The functions of the excitation are evaluated in parallel, so they have to be thread-safe.


---
## Incident Field

The incident potentials and fields are as given above.

#### API

The general API is employed:
```julia
A = field(ex, VectorPotential(point_cart))

Φ = field(ex, ScalarPotential(point_cart))

E = field(ex, ElectricField(point_cart))

H = field(ex, MagneticField(point_cart))
```

!!! note
    The electric field requires `curlcurlA`, the magnetic field `curlA`. The far field of the incident field is not defined, since its sources are not known.


---
## Scattered Field

The scattered potentials and fields are computed for a [PEC sphere](@ref pecAPI). Their series is detailed [below](@ref potentialsSeries).

#### API

The general API is employed:
```julia
A = scatteredfield(sp, ex, VectorPotential(point_cart))

Φ = scatteredfield(sp, ex, ScalarPotential(point_cart))

E = scatteredfield(sp, ex, ElectricField(point_cart))

H = scatteredfield(sp, ex, MagneticField(point_cart))
```
Inside the sphere zero is returned; points on its surface, up to a relative ``10^{-12}``, are evaluated as the limit from outside.

The far fields of the electric field, of the vector potential, and of the scalar potential are available as well:
```julia
FF  = scatteredfield(sp, ex, FarField(point_cart))

AFF = scatteredfield(sp, ex, VectorPotentialFarField(point_cart))

ΦFF = scatteredfield(sp, ex, ScalarPotentialFarField(point_cart))
```
They share the envelope of the [far fields](@ref quantitiesConcept), e.g., ``\bm A(\bm r) \approx \mathrm{e}^{-\mathrm{j} k r} / r \, \bm A_\infty(\hat{\bm r})``. In contrast to the far field of the electric field, ``\bm A_\infty`` has a radial component, which is carried by the gradient part of the vector potential.

#### Reusing the Coefficients

Each call computes the coefficients of the series anew. In order to evaluate several quantities, the coefficients can be computed once:
```@docs
potentialsolution
```
```julia
sol = potentialsolution(sp, ex)

A = scatteredfield(sol, VectorPotential(point_cart))

E = scatteredfield(sol, ElectricField(point_cart))
```

The truncation is increased until the coefficients of the incident data have decayed below the `relativeAccuracy` of the [`Parameter`](@ref), or it is fixed by its `nmax`.


---
## Total Field

#### API

The general API is employed:
```julia
A = field(sp, ex, VectorPotential(point_cart))

Φ = field(sp, ex, ScalarPotential(point_cart))

E = field(sp, ex, ElectricField(point_cart))

H = field(sp, ex, MagneticField(point_cart))
```

!!! note
    The total far fields are not defined (since the incident far fields are not defined).


---
## [Monopole Gauges](@id potentialsGauge)

The constant ``V`` of the boundary conditions is fixed as in one of two formulations of the VPIE. Both represent the scattered vector potential by the traces ``\bm j = \hat{\bm n} \times \nabla \times \bm A`` and ``\rho_A = \hat{\bm n} \cdot \bm A`` of the total vector potential ``\bm A = \bm A^\mathrm{sc} + \bm A^\mathrm{in}``,
```math
\bm A^\mathrm{sc} = \mathcal{S}[\bm j] - \nabla \mathcal{S}[\rho_A] - V \mathcal{S}[\hat{\bm n}] \,,
```
where ``\mathcal{S}`` denotes the single-layer potential. On the sphere, the gradient of the constant part of ``\rho_A`` and ``\mathcal{S}[\hat{\bm n}]`` are both the outgoing monopole ``\nabla h_0^{(2)}(kr)``, so that only one of them is an unknown of the problem: the extra degree of freedom after which the formulation is named. The formulation is a property of the sphere, see [`PEC`](@ref):
```julia
sp = PECSphere(; radius=1.0)                    # :vpie_v
sp = PECSphere(; radius=1.0, monopole=:vpie_c)
```

- `:vpie_v` (default): ``V`` is the extra unknown, and ``\rho_A`` has a vanishing mean,
  ```math
  \int_\Gamma \hat{\bm n} \cdot (\bm A^\mathrm{sc} + \bm A^\mathrm{in}) \, \mathrm{d}S = 0 \,,
  ```
  so that the monopole of ``\bm A^\mathrm{sc}`` is ``-V \mathcal{S}[\hat{\bm n}]``. The potentials stay bounded for ``k \rightarrow 0``.
- `:vpie_c`: ``V = 0``, that is, ``\Phi^\mathrm{sc} + \Phi^\mathrm{in} = 0`` on ``\Gamma``, and the constant part ``c`` of ``\rho_A`` is the extra unknown, its mean not being prescribed. The monopole of ``\bm A^\mathrm{sc}`` grows like ``1 / (ka)^2`` for ``k \rightarrow 0``, unless ``\nabla \cdot \bm A^\mathrm{in}`` has a vanishing mean over the sphere.

Only the monopole of the potentials depends on the choice; the fields do not. The keyword `monopole` of [`potentialsolution`](@ref), `scatteredfield`, and `field` overrides the formulation of the sphere, e.g., in order to compare the two.

Neither condition is a physical property of the conductor: at a nonzero frequency the potential ``V`` depends on the gauge, and the total charge on the sphere vanishes anyway, by the conservation of charge. Only in the limit ``\omega \rightarrow 0`` does the scalar potential tend to that of electrostatics, of a grounded sphere for `:vpie_c` and of an isolated, uncharged one for `:vpie_v`. The fields are those of the uncharged sphere in either case, for `:vpie_c` the image charge being compensated by the monopole of ``\bm A^\mathrm{sc}``.

Since the monopole of ``\nabla \cdot \bm A^\mathrm{in}`` is amplified by ``1 / (ka)^2`` for `:vpie_c`, so would be the error of its quadrature. As the sources lie outside the sphere, its mean over the surface is instead evaluated exactly as ``j_0(ka) \, \nabla \cdot \bm A^\mathrm{in}(\bm 0)``. For `:vpie_v` the zeros of ``j_0(ka)``, at which this formulation alone would be singular, cancel exactly.


---
## [Series](@id potentialsSeries)

The incident data on the surface are expanded in the spherical harmonics ``Y_{nm}``, which are orthonormal on the unit sphere, and in the vector spherical harmonics ``\bm \Psi_{nm} = r \nabla Y_{nm}`` and ``\bm \Phi_{nm} = \hat{\bm r} \times \bm \Psi_{nm}``:
```math
\hat{\bm r} \times \bm A^\mathrm{in} \times \hat{\bm r} = \sum_{n,m} \alpha_{nm} \bm \Psi_{nm} + \beta_{nm} \bm \Phi_{nm} \,, \qquad
\nabla \cdot \bm A^\mathrm{in} = \sum_{n,m} d_{nm} Y_{nm} \,.
```
The coefficients are computed by a Gauss-Legendre quadrature in ``\cos \vartheta`` and the trapezoidal rule in ``\varphi``.

The scattered vector potential is expanded in the outgoing solutions of the vector Helmholtz equation
```math
\bm M_{nm} = h_n(kr) \bm \Phi_{nm} \,, \qquad
\bm N_{nm} = \cfrac{1}{k} \nabla \times \nabla \times (\bm r \, h_n(kr) Y_{nm}) \,, \qquad
\bm L_{nm} = \cfrac{1}{k} \nabla (h_n(kr) Y_{nm}) \,,
```
where ``h_n = h_n^{(2)}`` denotes the spherical Hankel function of the second kind. ``\bm M_{nm}`` and ``\bm N_{nm}`` carry the tangential data, ``\bm L_{nm}`` the divergence, as ``\nabla \cdot \bm L_{nm} = -k h_n(kr) Y_{nm}``. The boundary conditions are fulfilled term by term, which yields the coefficients
```math
a_{nm} = -\cfrac{\beta_{nm}}{h_n(ka)} \,, \qquad
b_{nm} = -\cfrac{ka \, \alpha_{nm} + d_{nm} / k}{(z h_n)'(ka)} \,, \qquad
c_{nm} = \cfrac{d_{nm}}{k \, h_n(ka)}
```
of ``\bm M_{nm}``, ``\bm N_{nm}``, and ``\bm L_{nm}``, where ``c_{00}`` is set by the formulation of the VPIE, see [Monopole Gauges](@ref potentialsGauge).

With the ratios ``\rho_q = h_n(kr) / h_n(ka)`` and ``\rho_s = (z h_n)'(kr) / (z h_n)'(ka)``, which are bounded outside the sphere, and with ``\sigma_n = (z h_n)'(ka) / h_n(ka)``, the scattered potentials read
```math
\begin{aligned}
\bm A^\mathrm{sc} &= \sum_{n,m} \left( -n(n+1) \cfrac{a}{r} \cfrac{\rho_q}{\sigma_n} \alpha_{nm} + R_D \, d_{nm} \right) Y_{nm} \hat{\bm r}
    + \left( -\cfrac{a}{r} \rho_s \, \alpha_{nm} + T_D \, d_{nm} \right) \bm \Psi_{nm} - \rho_q \beta_{nm} \bm \Phi_{nm} \,, \\
\Phi^\mathrm{sc} &= -\cfrac{\mathrm{j} \omega}{k^2} \sum_{n,m} \rho_q \, d_{nm} Y_{nm}
\end{aligned}
```
with
```math
T_D = \cfrac{\rho_q - \rho_s}{k^2 r} \,, \qquad
R_D = \cfrac{\sigma_n \rho_s - \rho_q - n(n+1) \rho_q / \sigma_n}{k^2 r} \,.
```
The fields follow without forming ``-\mathrm{j} \omega \bm A^\mathrm{sc} - \nabla \Phi^\mathrm{sc}``: as ``\nabla \times \bm M_{nm} = -k \bm N_{nm}`` and ``\nabla \times \bm N_{nm} = -k \bm M_{nm}``, the gradients ``\bm L_{nm}`` drop out,
```math
\begin{aligned}
\bm e^\mathrm{sc} &= -\mathrm{j} \omega \sum_{n,m} a_{nm} \bm M_{nm} + b_{nm} \bm N_{nm} \,, \\
\bm h^\mathrm{sc} &= -\cfrac{k}{\mu} \sum_{n,m} a_{nm} \bm N_{nm} + b_{nm} \bm M_{nm} \,.
\end{aligned}
```

For ``r \rightarrow \infty``, ``\rho_q \rightarrow \mathrm{e}^{-\mathrm{j} k r} / (kr) \, F_q`` and ``\rho_s \rightarrow -\mathrm{j} \, \mathrm{e}^{-\mathrm{j} k r} F_s`` with ``F_q = \mathrm{j}^{n+1} / h_n(ka)`` and ``F_s = \mathrm{j}^{n+1} / (z h_n)'(ka)``, which yields the far fields
```math
\begin{aligned}
\bm A^\mathrm{sc}_\infty &= \sum_{n,m} -\cfrac{\mathrm{j} F_q}{k^2} d_{nm} Y_{nm} \hat{\bm r}
    + \mathrm{j} F_s \left( a \, \alpha_{nm} + \cfrac{d_{nm}}{k^2} \right) \bm \Psi_{nm} - \cfrac{F_q}{k} \beta_{nm} \bm \Phi_{nm} \,, \\
\bm e^\mathrm{sc}_\infty &= -\mathrm{j} \omega \sum_{n \geq 1, m} \mathrm{j} F_s \left( a \, \alpha_{nm} + \cfrac{d_{nm}}{k^2} \right) \bm \Psi_{nm} - \cfrac{F_q}{k} \beta_{nm} \bm \Phi_{nm} \,, \\
\Phi^\mathrm{sc}_\infty &= -\cfrac{\mathrm{j} \omega}{k^2} \sum_{n,m} \cfrac{F_q}{k} d_{nm} Y_{nm} \,.
\end{aligned}
```


---
## Low Frequencies

For ``ka \rightarrow 0``, ``\bm N_{nm}`` and ``\bm L_{nm}`` tend to the same gradient field, while their coefficients grow like ``1 / k``. Their combination, that is, ``T_D`` and ``R_D``, is of order one, so that it cancels catastrophically if formed term by term. This cancellation is carried out exactly: the spherical Hankel functions are written as ``h_n(z) = \mathrm{e}^{-\mathrm{j} z} z^{-(n+1)} q_n(z)`` with a polynomial ``q_n``, the products of ``q_n`` and ``(z h_n)'`` making up ``T_D`` and ``R_D`` are expanded as polynomials in ``(kr, ka)``, whose coefficients are computed in exact rational arithmetic, and their leading orders, which vanish identically, are therefore exactly zero. The series is accurate from ``ka \rightarrow 0`` (tested down to ``10^{-30}`` Hz) up to many wavelengths.

!!! warning
    The accuracy of the scattered fields is relative to that of the incident potentials. In a gauge whose potentials grow like ``1 / \omega`` for ``\omega \rightarrow 0``, e.g., ``\bm A^\mathrm{in} = \bm e^\mathrm{in} / (-\mathrm{j} \omega)`` for a plane wave, the curl part of ``\bm A^\mathrm{in}`` is a small remainder of its gradient part. The quantities computed from it, the scattered magnetic field and the far fields, lose the same digits; the electric field and the potentials do not. Prefer a gauge whose potentials stay bounded, as in the example [above](@ref potentialsAPI).


---
## Other Scatterers

Only the PEC sphere is implemented. At a penetrable interface the conditions which the potentials satisfy are not implied by Maxwell's equations alone and have to be fixed first; for the other scatterers [`potentialsolution`](@ref) throws an error.
