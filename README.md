# `CoHA.jl` — Cohomological Hall algebras of type-A quivers

A single-file Julia add-on to
[`SchubertPolynomials.jl`](https://github.com/pseudoeffective/SchubertPolynomials.jl)
that computes, for an **arbitrary orientation** of a type-A quiver:

1. the **Cohomological Hall Algebra product** of Kontsevich–Soibelman, in the
   equivariant-localization form of Rimányi
   ([arXiv:1303.3399](https://arxiv.org/abs/1303.3399), eq. (12) / Lemma 8.1);
2. **equivariant classes of quiver orbit closures** (quiver polynomials), by two
   independent routes —
   - the Buch–Rimányi **component formula**
     ([arXiv:math/0412073](https://arxiv.org/abs/math/0412073), Thm. 1), a sum
     over minimal lace diagrams of products of double Schubert polynomials, and
   - Rimányi **Thm. 10.1**, `[η̄] = 1 ∗ 1 ∗ … ∗ 1`, a COHA product of units.

The lace diagram formula is much faster; agreement of the two methods can be used as a check that the COHA product is working correctly.



---


## Requirements and loading

Julia 1.9+ with `SchubertPolynomials.jl`, `AbstractAlgebra`/`Nemo`, and
`Combinatorics` installed.

Go to the [`SchubertPolynomials.jl`](https://github.com/pseudoeffective/SchubertPolynomials.jl) package page for installation instructions (including a link to a Julia setup guide) if you need them.

Once you have those installed, there is no further package to add — just include the file:

```julia
include("coha.jl")
```


---

## Quick start

A basic example: a non-equioriented `A₃` quiver.

```julia
include("coha.jl")

Q = TypeAQuiver([1, -1])                       # 1 -> 2 <- 3  (sink in the middle)

o = QuiverOrbit(Q, X[1,3] + X[2,2])            # the orbit X^{13} + X^{22}
# => X[1,3] + X[2,2]   [e = [1, 2, 1], codim = 1]

dim_vector(o)                                  # => [1, 2, 1]
codim(o)                                       # => 1

p = orbit_class(Q, o)                              # => -x1_1 + x2_1 + x2_2 - x3_1
orbit_class(Q, o; method = :coha)               # => -x1_1 + x2_1 + x2_2 - x3_1   (agrees)

orbits(Q, [1,2,1])  # all orbits of this dim vector
 #=     X[1,3] + X[2,2]   [e = [1, 2, 1], codim = 1]
        X[1,2] + X[2,3]   [e = [1, 2, 1], codim = 0]
        X[1,2] + X[2,2] + X[3,3]   [e = [1, 2, 1], codim = 2]
        X[1,1] + X[2,2] + X[2,3]   [e = [1, 2, 1], codim = 2]
        X[1,1] + 2*X[2,2] + X[3,3]   [e = [1, 2, 1], codim = 4]
 =#

o1 = o
o2 = QuiverOrbit(Q, X[1,1])                     # => X[1,1]   [e = [1, 0, 0], codim = 0]

p1 = p
p2 = orbit_class(Q, o2)                         # => 1

coha_product(Q,[p1,p2])                         # => 1
coha_product(Q,[p2,p1])                         # => x1_1*x1_2 - x1_1*x2_1 - x1_1*x2_2 + x1_1*x3_1 - x1_2*x2_1 - x1_2*x2_2 + x1_2*x3_1 + x2_1^2 + x2_1*x2_2 - x2_1*x3_1 + x2_2^2 - x2_2*x3_1

```

---

## Conventions

Everything follows Buch–Rimányi indexing, shifted up to be **1-indexed**:

| Object | Convention |
|---|---|
| Vertices | `Q₀ = {1, 2, …, n+1}` |
| Arrows | `Q₁ = {1, …, n}`, with `{t(a), h(a)} = {a, a+1}` |
| Orientation | `δ(a) = h(a) − t(a) ∈ {+1, −1}`, stored as `delta::Vector{Int}` of length `n` |
| Dimension vector | `e = (e₁, …, e_{n+1})`, a plain `Vector{Int}`; `e[k]` is `e_k` |
| Representation space | `V = ⊕_a Hom(E_{t(a)}, E_{h(a)})`, group `G = ∏ᵢ GL(Eᵢ)` |
| Chern roots at vertex `i` | `x^i_1, …, x^i_{eᵢ}`, named `xi_1, …, xi_{e_i}` |
| Indecomposables | `X^{ij}` for `1 ≤ i ≤ j ≤ n+1`: dimension 1 on `[i,j]`, identity on the arrows inside |
| Orbits | multisets `s[(i,j)] ≥ 0` of indecomposables, with `e_k = Σ_{i ≤ k ≤ j} s[(i,j)]` |

Note that `delta` and `e` are **positional arrays**, not vertex labels: `delta[a]`
is the orientation of arrow `a`, and `e[k]` is the dimension at vertex `k`.


---

## Constructing a quiver

A quiver is determined by its orientation vector `delta`, one entry per arrow.
`TypeAQuiver` prints itself as the vertex/arrow chain:

```julia
Q = TypeAQuiver([-1, -1])       # => 1 <- 2 <- 3    (equioriented)
Q = TypeAQuiver([1, -1])        # => 1 -> 2 <- 3    (sink in the middle)
Q = TypeAQuiver([-1, 1])        # => 1 <- 2 -> 3    (source in the middle)
```

There is a convenience constructor for the equioriented quiver on `n` vertices,
all arrows pointing `i → i+1`:

```julia
TypeAQuiver(4)                  # => 1 -> 2 -> 3 -> 4
```


---

## Indecomposables, Hom/Ext, root order, and Euler characteristic

```julia
Q = TypeAQuiver([-1, -1])       # 1 <- 2 <- 3

indecomposables(Q)
# => [(1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
```

`hom_dim` and `ext_dim` implement Buch–Rimányi Lemma 3:

```julia
hom_dim(Q, (1,2), (2,3))        # => 1
hom_dim(Q, (2,2), (1,1))        # => 0
ext_dim(Q, (2,2), (1,1))        # => 1     # X^{22} and X^{11} extend, one way only
ext_dim(Q, (1,1), (2,2))        # => 0
```

`root_order(Q)` returns an ordering `β₁, …, β_N` of the positive roots with
`Hom(A_{β_u}, A_{β_v}) = 0` and `Ext(A_{β_v}, A_{β_u}) = 0` for `u < v`
(Rimányi §4). This is the order in which Thm. 10.1 multiplies its units, and it
is computed by topological sort, with both defining conditions asserted on the
result:

```julia
root_order(TypeAQuiver([-1]))       # A₂, 1 <- 2
# => [(2, 2), (1, 2), (1, 1)]        # i.e. β₁ = α₂, β₂ = α₁+α₂, β₃ = α₁

root_order(TypeAQuiver([-1, -1]))   # A₃, 1 <- 2 <- 3
# => [(3, 3), (2, 3), (1, 3), (2, 2), (1, 2), (1, 1)]

root_order(TypeAQuiver([1, -1]))    # A₃, 1 -> 2 <- 3
# => [(1, 1), (3, 3), (1, 3), (1, 2), (2, 3), (2, 2)]
```

`euler_characteristic(Q, e1, e2)` is the Euler (Ringel) form
`χ(e1,e2) = Σᵢ e1(i)e2(i) − Σ_a e1(t(a))e2(h(a))`; `euler_characteristic(Q, e)`
is the diagonal `χ(e,e)`. For representations `M1, M2` with those dimension
vectors, biadditivity gives `χ(e1,e2) = dim Hom(M1,M2) − dim Ext(M1,M2)`.  Examples:

```julia
Q = TypeAQuiver([-1, -1])       # 1 <- 2 <- 3

euler_characteristic(Q, [1,1,1])          # =>  1
euler_characteristic(Q, [1,0,0], [0,0,1]) # =>  0
euler_characteristic(Q, [0,0,1], [1,0,0]) # =>  0
```

---

## Orbits

An orbit is indexed by a multiset of indecomposables. Write it as a nonnegative integer
combination of the `X[i,j]`, using `+` and integer scalars:

```julia
Q = TypeAQuiver([-1, -1])              # 1 <- 2 <- 3

o = QuiverOrbit(Q, X[1,1] + X[2,3])    # X^{11} + X^{23}
# => X[1,1] + X[2,3]   [e = [1, 1, 1], codim = 1]

dim_vector(o)                   # => [1, 1, 1]
codim(o)                        # => 1
```

Multiplicities greater than 1 are written as scalar multiples:

```julia
o4 = QuiverOrbit(TypeAQuiver([-1]), 2*X[1,1] + 2*X[2,2])
# => 2*X[1,1] + 2*X[2,2]   [e = [2, 2], codim = 4]

dim_vector(o4)                  # => [2, 2]
codim(o4)                       # => 4
```

The combinations are ordinary values, so you can build them up before handing
them to a quiver, and repeated terms collect:

```julia
c = 2*X[1,1] + 3*X[2,3]         # => 2*X[1,1] + 3*X[2,3]
X[1,1] + X[1,1]                 # => 2*X[1,1]
```

Bounds are checked: `X[i,j]` requires `i ≤ j`, and `QuiverOrbit` additionally
requires `j ≤ nverts(Q)`.

```julia
X[2,1]
# => ERROR: ArgumentError: X[2,1] is not an indecomposable: need 1 <= i <= j …

QuiverOrbit(TypeAQuiver([-1]), X[1,3])
# => ERROR: ArgumentError: QuiverOrbit: X[1,3] is not an indecomposable of the
#   quiver 1 <- 2 (need 1 <= i <= j <= 2)
```

The underlying `Dict` form is what the combination form builds:

```julia
QuiverOrbit(Q, Dict((1,1) => 1, (2,3) => 1))    # equivalent to X[1,1] + X[2,3]
```

`codim` is Buch–Rimányi Lemma 1 + Cor. 2, and equals the length of any minimal
lace diagram. The underlying rank numbers `r_{ij} = Σ_{k ≤ i, l ≥ j} s[(k,l)]`
are available too:

```julia
r_numbers(o)                    # Dict((i,j) => r_ij) for all 1 ≤ i ≤ j ≤ n+1
```

### Enumerating all orbits of a dimension vector

```julia
Q = TypeAQuiver([-1, -1])

for o in orbits(Q, [1, 1, 1])
    println(o)
end
# X[1,3]                       [e = [1, 1, 1], codim = 0]
# X[1,2] + X[3,3]              [e = [1, 1, 1], codim = 1]
# X[1,1] + X[2,3]              [e = [1, 1, 1], codim = 1]
# X[1,1] + X[2,2] + X[3,3]     [e = [1, 1, 1], codim = 2]
```

---

## Chern-root rings

Classes live in polynomial rings generated by the Chern roots. `quiver_ring(e)`
builds one block of variables per vertex; `quiver_vars` recovers them, indexed by
vertex:

```julia
e = [1, 2, 1]
R = quiver_ring(e)              # => Multivariate polynomial ring in 4 variables over ZZ
x = quiver_vars(R, e)

x[1]                            # => [x1_1]
x[2]                            # => [x2_1, x2_2]
x[3]                            # => [x3_1]
```

Variables are named `x{vertex}_{index}`. `quiver_vars` looks them up by **exact
name**, not by prefix.

You can change the coefficient ring or the variable stem:

```julia
quiver_ring([1,1]; coeff = QQ)
quiver_ring([1,1]; varname = :c)
```

Going the other way, `quiver_dimvec` recovers the dimension vector *from* a ring.
This is what makes polynomial factors self-describing in Step 6:

```julia
S = quiver_ring([0, 1, 0])
gens(S)                         # => [x2_1]

quiver_dimvec(S, 3)             # => [0, 1, 0]
quiver_dimvec(S, 5)             # => [0, 1, 0, 0, 0]
```

The second argument (the number of vertices) is required because **trailing zeros
of the dimension vector leave no trace in the variable names**.

---

## Orbit class (Buch–Rimányi polynomial)

`orbit_class(Q, o)` returns the equivariant class of the orbit closure, as a
polynomial in `quiver_ring(dim_vector(o))`.

```julia
Q = TypeAQuiver([1, -1])                             # 1 -> 2 <- 3
o = QuiverOrbit(Q, X[1,3] + X[2,2])                  # X^{13} + X^{22}

orbit_class(Q, o)               # => -x1_1 + x2_1 + x2_2 - x3_1
```

Two methods are available and must agree:

```julia
R = quiver_ring(dim_vector(o))

orbit_class(Q, o; ring = R, method = :lace)   # default: Buch–Rimányi component formula
orbit_class(Q, o; ring = R, method = :coha)   # Rimányi Thm. 10.1: a COHA product of units
```

`component_formula(Q, o; ring)` is the `:lace` route called directly.

### Looking inside: the lace diagrams

The component formula is a sum over minimal lace diagrams, each contributing a
product of double Schubert polynomials, one per arrow:

```julia
minimal_lace_diagrams(Q, o)
# => [[[1], [2, 1]], [[2, 1], [1]]]
```

Each entry is `(w₁, …, wₙ)`, one permutation per arrow. For arrow `a` the term uses `𝔖_{w_a}(x^{h(a)};x^{t(a)})` — the standard Lascoux-Schützenberger double Schubert polynomial with
`𝔖_{w₀}(x;y) = ∏_{i+j ≤ n} (xᵢ − yⱼ)`. (NB: the function `schub_poly` from the `SchubertPolynomials` package usees the "positive y" convention, so it has `𝔖_{w₀}(x;y) = ∏(xᵢ + yⱼ)`. Beware when calling `schub_poly`
directly in connection with this COHA add-on.)

Expanding the two terms of the example above:

```julia
# [[1], [2, 1]]  ->  x2_2 - x3_1
# [[2, 1], [1]]  ->  -x1_1 + x2_1
```

Summing gives `-x1_1 + x2_1 + x2_2 - x3_1`. Note that **neither term alone is
symmetric in the `x2` block** — only the sum is. Note also that the two arrows
use *different* variable orders in the same diagram: `x²` top-down for the
rightward arrow, reversed for the leftward one.

`lace_diagrams(Q, o)` enumerates all diagrams (not just minimal ones, and without de-duplication).

---

## The COHA product

The COHA product takes classes `f_u ∈ H_{γ_u}` for dimension vectors
`γ₁, …, γ_r` and produces a class in `H_γ`, `γ = Σ γ_u`.

The natural input is a **vector of polynomials**. Each factor lives in its own
`quiver_ring(γ_u)`, and that parent ring is what pins down `γ_u` — so the factors
carry their own (generally different) variable sets, and no dimension vectors
need be passed separately:

```julia
Q = TypeAQuiver([-1])                   # 1 <- 2

A = quiver_ring([1, 0])                 # H_(1,0): one root, x1_1
B = quiver_ring([0, 1])                 # H_(0,1): one root, x2_1
a = quiver_vars(A, [1, 0])
b = quiver_vars(B, [0, 1])

coha_product(Q, [A(1), B(1)])           # => 1
coha_product(Q, [B(1), A(1)])           # => x1_1 - x2_1
```

With no `ring =` keyword the target ring is built automatically for the total
dimension vector `γ = Σ γ_u`; pass `ring =` if you need the result in a specific
ring (e.g. to compare against something else).

These two examples of `coha_product` are the smallest instance of non-commutativity:
`1_{(1,0)} ∗ 1_{(0,1)} = 1`, but `1_{(0,1)} ∗ 1_{(1,0)} = x¹₁ − x²₁`
(Rimányi §7.2).

### Nontrivial polynomial factors

Factors need not be units:

```julia
coha_product(Q, [B(1), a[1][1]])            # => x1_1^2 - x1_1*x2_1
coha_product(Q, [b[2][1], A(1)])            # => x1_1*x2_1 - x2_1^2
coha_product(Q, [b[2][1]^2, a[1][1]])       # => x1_1^2*x2_1^2 - x1_1*x2_1^3
```

A factor with several roots at a vertex must be **symmetric** in that block:

```julia
C = quiver_ring([0, 2]); c = quiver_vars(C, [0, 2])
e1 = c[2][1] + c[2][2]                      # the elementary symmetric e₁(x²)

coha_product(Q, [e1, A(1)])
# => x1_1^2*x2_1 + x1_1^2*x2_2 - x1_1*x2_1^2 - 2*x1_1*x2_1*x2_2
#   - x1_1*x2_2^2 + x2_1^2*x2_2 + x2_1*x2_2^2
```

### Quiver polynomials as factors

Because `orbit_class` returns a polynomial in exactly the ring `coha_product`
expects, orbit classes compose directly:

```julia
Q = TypeAQuiver([-1, -1])                                        # 1 <- 2 <- 3

p1 = orbit_class(Q, QuiverOrbit(Q, X[1,1] + X[2,2]))    # in H_(1,1,0)
p2 = orbit_class(Q, QuiverOrbit(Q, X[2,2] + X[3,3]))    # in H_(0,1,1)

p1                                      # => x1_1 - x2_1
p2                                      # => x2_1 - x3_1

pr = coha_product(Q, [p1, p2])          # => x1_1 - x3_1
quiver_dimvec(parent(pr), 3)            # => [1, 2, 1]
```

Here the answer is itself an orbit class — that of `X^{12} + X^{23}` in
`e = (1,2,1)`:

```julia
orbit_class(Q, QuiverOrbit(Q, X[1,2] + X[2,3]); ring = parent(pr)) == pr
# => true
```

### More than two factors

Any number of factors is allowed, and the result is the same as bracketing them
pairwise in any order (associativity). Rimányi's Thm. 10.1 is exactly such a
product: one unit per positive root, taken in `root_order(Q)`. For `A₂` with
`1 ← 2`, the order is `X^{22}, X^{12}, X^{11}`, so the orbit
`X^{11} + X^{12} + X^{22}` in `e = (2,2)` is a three-factor product of units:

```julia
Q = TypeAQuiver([-1])
R = quiver_ring([2, 2])

p = coha_product(Q, [quiver_ring([0,1])(1),      # 1 ∈ H_(0,1)   for β₁ = X^{22}
                     quiver_ring([1,1])(1),      # 1 ∈ H_(1,1)   for β₂ = X^{12}
                     quiver_ring([1,0])(1)];     # 1 ∈ H_(1,0)   for β₃ = X^{11}
                 ring = R)
# => x1_1 + x1_2 - x2_1 - x2_2

o = QuiverOrbit(Q, X[1,1] + X[1,2] + X[2,2])
p == orbit_class(Q, o; ring = R, method = :coha)    # => true
p == orbit_class(Q, o; ring = R, method = :lace)    # => true
```


---

## The grading rule

The product shifts cohomological degree by the Euler form:

```
H^{k₁} ∗ H^{k₂} ⊂ H^{k₁ + k₂ − 2χ(γ₁, γ₂)},
χ(γ₁, γ₂) = Σᵢ γ₁(i)γ₂(i) − Σ_a γ₁(t(a))γ₂(h(a))
```

Cohomological degree is **twice** polynomial degree. This is the fastest way to
predict — or sanity-check — an answer:

```julia
Q = TypeAQuiver([-1])
euler_characteristic(Q, [1,0], [0,1])   # =>  0   ⇒ 0 + 0 − 0 = 0  ⇒ a constant
euler_characteristic(Q, [0,1], [1,0])   # => -1   ⇒ 0 + 0 + 2 = 2  ⇒ a degree-1 polynomial
```

In particular the product **must vanish** when the predicted degree is negative:

```julia
A2 = quiver_ring([1,1]); B2 = quiver_ring([0,1])
coha_product(Q, [A2(1), B2(1)])   # => 0     χ = 1, so degree 0 + 0 − 2 = −2 < 0
coha_product(Q, [B2(1), A2(1)])   # => 1     χ = 0, so degree 0
```

A predicted degree that is non-negative does not force the answer to be nonzero —
classes may vanish for other reasons.


---

## Remarks

**Factors must be symmetric.** `H_γ` consists of polynomials symmetric in each
block of Chern roots. Feeding a non-symmetric factor produces a well-defined
polynomial that is *not* the COHA product, with no warning:

```julia
C = quiver_ring([0,2]); c = quiver_vars(C, [0,2])
coha_product(Q, [c[2][1], A(1)])   # x2_1 alone is NOT symmetric — result is meaningless
```


**Prefer `:lace` for orbit classes.** The localization sum has
`∏ᵢ multinomial(γ(i); γ₁(i), …, γ_r(i))` terms, which grows very fast. On
`e = (3,4,3)` in `A₃`:

| route | time |
|---|---|
| `method = :lace` | 0.07 s |
| `method = :coha` | 51 s |

Both give the same answer. `:lace` is the default for good reason; `:coha` is
best kept for cross-checking and for products that are not orbit classes.

**Sign conventions are handled internally.** The `y`-negation converting the host
package's Schubert normalization to Buch–Rimányi's, and the reversed variable
order for `δ(a) = −1` arrows, are both applied inside `component_formula`. Both
are easy to get wrong by hand — go through the provided functions.

**Assertions are load-bearing.** `coha_product` asserts that the rational
summands cancel to a polynomial; `root_order` asserts both of its defining
Hom/Ext conditions; `component_formula` asserts that no padding variable
survives into the answer.

---

## Summary

### Quivers
| Function | Purpose |
|---|---|
| `TypeAQuiver(delta)` | quiver from an orientation vector `δ(a) ∈ {±1}` |
| `TypeAQuiver(n)` | equioriented quiver on `n` vertices |
| `nverts(Q)`, `arrows(Q)` | vertex count `n+1`, arrow range `1:n` |
| `tail(Q, a)`, `head(Q, a)` | endpoints of arrow `a` |

### Representation theory
| Function | Purpose |
|---|---|
| `indecomposables(Q)` | all `X^{ij}` |
| `hom_dim(Q, ij, pq)`, `ext_dim(Q, ij, pq)` | Buch–Rimányi Lemma 3 |
| `root_order(Q)` | ordering `β₁, …, β_N` of positive roots (Rimányi §4) |
| `euler_characteristic(Q, e1, e2)`, `euler_characteristic(Q, e)` | Euler (Ringel) form `χ(e1,e2)`, diagonal `χ(e,e)` |

### Orbits
| Function | Purpose |
|---|---|
| `X[i,j]` | the indecomposable `X^{ij}`; combine with `+` and integer scalars |
| `QuiverOrbit(Q, c)` | orbit from a combination, e.g. `2*X[1,1] + 3*X[2,3]` |
| `QuiverOrbit(Q, s)` | orbit from a `Dict` of multiplicities `s[(i,j)]` |
| `dim_vector(o)`, `codim(o)`, `r_numbers(o)` | `e`, `d(μ)`, rank numbers `r_{ij}` |
| `orbits(Q, e)` | all orbits of dimension vector `e` |

### Rings
| Function | Purpose |
|---|---|
| `quiver_ring(e; coeff, varname)` | Chern-root ring for `e` |
| `quiver_vars(R, e; varname)` | roots by vertex, exact-name lookup |
| `quiver_dimvec(R, nv; varname)` | recover `γ` from a quiver ring |

### Classes and products
| Function | Purpose |
|---|---|
| `coha_product(Q, ps; ring, varname)` | COHA product of **polynomials** |
| `coha_product(Q, factors; ring)` | COHA product of `γ => f` pairs |
| `orbit_class(Q, o; ring, method)` | orbit closure class, `:lace` or `:coha` |
| `component_formula(Q, o; ring)` | Buch–Rimányi Thm. 1 directly |
| `lace_diagrams(Q, o)`, `minimal_lace_diagrams(Q, o)` | diagram enumeration |
| `read_perm(pairs, eh, et)` | the permutation `w_a` of one arrow of a diagram |

---

## References

- R. Rimányi, *On the cohomological Hall algebra of Dynkin quivers*,
  [arXiv:1303.3399](https://arxiv.org/abs/1303.3399) — §7 (localization formula
  (12)), §8, §9 (iterated residue), §10 (Thm. 10.1), §11 (structure).
- A. Buch, R. Rimányi, *A formula for non-equioriented quiver orbits of type A*,
  [arXiv:math/0412073](https://arxiv.org/abs/math/0412073).
- A. Knutson, E. Miller, M. Shimozono, *Four positive formulae for type A quiver
  polynomials*, Invent. Math. **166** (2006) — the equioriented case.
- L. Fehér, R. Rimányi, *Classes of degeneracy loci for quivers*, Duke Math. J.
  **114** (2002).
- M. Kontsevich, Y. Soibelman,
  [arXiv:1006.2706](https://arxiv.org/abs/1006.2706) — original COHA.
- Host package: [`SchubertPolynomials.jl`](https://github.com/pseudoeffective/SchubertPolynomials.jl).
