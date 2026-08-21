################################################################################
# coha.jl
#
# COHA of an arbitrary-orientation type-A quiver: the Kontsevich-Soibelman
# product in the equivariant-localization form of Rimanyi (arXiv:1303.3399,
# eq. (12) / Lemma 8.1), and equivariant classes of quiver orbit closures via
#   (a) Rimanyi Thm 10.1 (product of units in root order), and
#   (b) the Buch-Rimanyi component formula (arXiv:math/0412073, Thm 1), via
#       minimal lace diagrams and double Schubert polynomials.
#
# Depends on SchubertPolynomials.jl.  Conventions: see CLAUDE.md or README.md at 
# the repo root.
#
# Developed by David E Anderson with Claude, 2026.
################################################################################

# TO DO: possible alternative naming conventions for "Chern root" variables.

using SchubertPolynomials
import AbstractAlgebra: fraction_field, numerator, denominator, exponent_vectors,
                         MPolyRing, MPolyRingElem, elem_type, base_ring, nvars,
                         constant_coefficient
using Combinatorics: combinations, permutations

################################################################################
# 1. Quiver
################################################################################

export TypeAQuiver, nverts, arrows, tail, head

"""
    TypeAQuiver(delta)

Type-A quiver on vertices `1,2,...,n+1`, arrows `1,...,n`, with `delta[a] in
{+1,-1}` recording the orientation `delta(a) = h(a) - t(a)` of arrow `a`
(`a` from `1` to `n`).
"""
struct TypeAQuiver
    delta::Vector{Int}
end

"""
    TypeAQuiver(n)

    Equioriented type A quiver on vertices `1,...,n`, arrows `1,...,n-1`, with all arrows from `i` to `i+1`.
"""
function TypeAQuiver(n::Int)
    @assert n >= 1 "TypeAQuiver: n must be >= 1"
    return TypeAQuiver(ones(Int, n-1))
end


nverts(Q::TypeAQuiver) = length(Q.delta) + 1
arrows(Q::TypeAQuiver) = 1:length(Q.delta)
tail(Q::TypeAQuiver, a::Int) = Q.delta[a] == 1 ? a : a + 1
head(Q::TypeAQuiver, a::Int) = Q.delta[a] == 1 ? a + 1 : a

# Display as the vertex/arrow sequence  1 <-> 2 <-> ... <-> (n+1), each arrow
# oriented per delta[a] (e.g. "1 -> 2 <- 3" for delta = [+1,-1]).
function Base.show(io::IO, Q::TypeAQuiver)
    print(io, 1)
    for a in arrows(Q)
        print(io, Q.delta[a] == 1 ? " -> " : " <- ", a + 1)
    end
end

################################################################################
# 2. Indecomposables, Hom/Ext, root order (Rimanyi Sec. 4; BR Sec. 3.3 Lemma 3)
################################################################################

export indecomposables, hom_dim, ext_dim, root_order, euler_characteristic

"""
    indecomposables(Q) -> Vector{Tuple{Int,Int}}

All indecomposables `X^{ij}`, `1 <= i <= j <= n+1`.
"""
indecomposables(Q::TypeAQuiver) =
    [(i, j) for i in 1:nverts(Q) for j in i:nverts(Q)]

# dimension vector of a single indecomposable X^{ij}, as a length-(n+1) vector
# (index k <-> vertex k).
function _dimvec(Q::TypeAQuiver, ij::Tuple{Int,Int})
    i, j = ij
    return [(i <= k <= j) ? 1 : 0 for k in 1:nverts(Q)]
end

# BR Sec 3.3: # arrows a with t(a) in [i,j], h(a) in [p,q], and
# (h(a) not in [i,j] or t(a) not in [p,q]).
function _N_count(Q::TypeAQuiver, ij::Tuple{Int,Int}, pq::Tuple{Int,Int})
    i, j = ij
    p, q = pq
    c = 0
    for a in arrows(Q)
        t, h = tail(Q, a), head(Q, a)
        if i <= t <= j && p <= h <= q && !((i <= h <= j) && (p <= t <= q))
            c += 1
        end
    end
    return c
end

"""
    hom_dim(Q, ij, pq)

`dim Hom(X^{ij}, X^{pq})` (BR Lemma 3): `1` if `[i,j] \\cap [p,q] \\ne \\emptyset`
and `N(X^{ij},X^{pq}) = 0`, else `0`.
"""
function hom_dim(Q::TypeAQuiver, ij::Tuple{Int,Int}, pq::Tuple{Int,Int})
    i, j = ij
    p, q = pq
    max(i, p) > min(j, q) && return 0
    return _N_count(Q, ij, pq) == 0 ? 1 : 0
end

"""
    ext_dim(Q, ij, pq)

`dim Ext(X^{ij}, X^{pq})` (BR Lemma 3).
"""
function ext_dim(Q::TypeAQuiver, ij::Tuple{Int,Int}, pq::Tuple{Int,Int})
    i, j = ij
    p, q = pq
    disjoint = max(i, p) > min(j, q)
    N = _N_count(Q, ij, pq)
    if !disjoint && N == 2
        return 1
    end
    if disjoint && N == 1
        return 1
    end
    return 0
end

"""
    root_order(Q) -> Vector{Tuple{Int,Int}}

`beta_1,...,beta_N` with, for `u < v`: `Hom(A_{beta_u}, A_{beta_v}) = 0` and
`Ext(A_{beta_v}, A_{beta_u}) = 0` (Rimanyi Sec. 4).  Computed by topological
sort of the forced-precedence digraph; both defining conditions are asserted
on the output.
"""
function root_order(Q::TypeAQuiver)
    R = indecomposables(Q)
    succ = Dict(r => Set{Tuple{Int,Int}}() for r in R)
    indeg = Dict(r => 0 for r in R)
    for u in R, v in R
        u == v && continue
        force = false
        hom_dim(Q, v, u) != 0 && (force = true)
        ext_dim(Q, u, v) != 0 && (force = true)
        if force && !(v in succ[u])
            push!(succ[u], v)
        end
    end
    for u in R, v in succ[u]
        indeg[v] += 1
    end
    out = Tuple{Int,Int}[]
    avail = sort([r for r in R if indeg[r] == 0])
    while !isempty(avail)
        u = popfirst!(avail)
        push!(out, u)
        for v in sort(collect(succ[u]))
            indeg[v] -= 1
            indeg[v] == 0 && push!(avail, v)
        end
        sort!(avail)
    end
    @assert length(out) == length(R) "root_order: no valid ordering of positive roots (cycle!)"
    for a in 1:length(out), b in (a + 1):length(out)
        @assert hom_dim(Q, out[a], out[b]) == 0 (out[a], out[b], "Hom")
        @assert ext_dim(Q, out[b], out[a]) == 0 (out[a], out[b], "Ext")
    end
    return out
end

"""
    euler_characteristic(Q, e1, e2) -> Int
    euler_characteristic(Q, e) -> Int

The Euler (Ringel) form `χ(e1,e2) = Σᵢ e1(i)e2(i) − Σ_a e1(t(a))e2(h(a))`
(CLAUDE.md §2; this is the `χ(γ1,γ2)` appearing in the COHA grading shift).
The one-argument form is the diagonal `χ(e,e)`.

For representations `M1, M2` with `dim M1 = e1`, `dim M2 = e2`, biadditivity
of `χ` on the Grothendieck group gives `χ(e1,e2) = dim Hom(M1,M2) − dim
Ext(M1,M2)`, so this *is* a Hom-minus-Ext difference — but not literally
`hom_dim(Q,·,·) - ext_dim(Q,·,·)`, since those two act on a single pair of
indecomposables `X^{ij}, X^{pq}`, not on general `M1, M2` (which can be any
representations, with multiplicities, of dimension vectors `e1, e2`).
"""
function euler_characteristic(Q::TypeAQuiver, e1::AbstractVector{<:Integer},
                               e2::AbstractVector{<:Integer})
    @assert length(e1) == nverts(Q) && length(e2) == nverts(Q) "euler_characteristic: e1, e2 must have length nverts(Q)"
    c = sum(e1[i] * e2[i] for i in 1:nverts(Q))
    for a in arrows(Q)
        c -= e1[tail(Q, a)] * e2[head(Q, a)]
    end
    return c
end

euler_characteristic(Q::TypeAQuiver, e::AbstractVector{<:Integer}) =
    euler_characteristic(Q, e, e)

################################################################################
# 3. Orbits
################################################################################

export QuiverOrbit, dim_vector, codim, r_numbers, orbits, X, IndecCombination

"""
    IndecCombination

A formal nonnegative-integer combination of indecomposables `X^{ij}`, i.e. the
multiset underlying an orbit, written `2*X[1,1] + 3*X[2,3]`.  Build these with
the indexer [`X`](@ref) and feed them to [`QuiverOrbit`](@ref).
"""
struct IndecCombination
    s::Dict{Tuple{Int,Int},Int}
end

struct IndecIndexer end

"""
    X[i,j] -> IndecCombination

The indecomposable `X^{ij}` (dimension 1 on the interval `[i,j]`, identity on
the arrows inside), as a one-term [`IndecCombination`](@ref).  Combine with `+`
and nonnegative integer scalars to describe an orbit:

```julia-repl
julia> 2*X[1,1] + 3*X[2,3]
2*X[1,1] + 3*X[2,3]
```
"""
const X = IndecIndexer()

function Base.getindex(::IndecIndexer, i::Integer, j::Integer)
    (1 <= i <= j) || throw(ArgumentError(
        "X[$i,$j] is not an indecomposable: need 1 <= i <= j " *
        "(X^{ij} is supported on the vertex interval [i,j])"))
    return IndecCombination(Dict{Tuple{Int,Int},Int}((Int(i), Int(j)) => 1))
end

function Base.:*(m::Integer, c::IndecCombination)
    m >= 0 || throw(ArgumentError("multiplicity must be nonnegative, got $m"))
    return IndecCombination(Dict{Tuple{Int,Int},Int}(
        k => m * v for (k, v) in c.s if m * v != 0))
end
Base.:*(c::IndecCombination, m::Integer) = m * c
Base.:+(a::IndecCombination, b::IndecCombination) =
    IndecCombination(mergewith(+, a.s, b.s))

# "2*X[1,1] + 3*X[2,3]", terms in lexicographic order of (i,j); zeros omitted.
function _combination_string(s::AbstractDict)
    parts = String[]
    for (i, j) in sort(collect(keys(s)))
        m = s[(i, j)]
        m == 0 && continue
        push!(parts, m == 1 ? "X[$i,$j]" : "$m*X[$i,$j]")
    end
    return isempty(parts) ? "0" : join(parts, " + ")
end

Base.show(io::IO, c::IndecCombination) = print(io, _combination_string(c.s))

"""
    QuiverOrbit(Q, s)

The orbit with multiplicities `s[(i,j)] = s[X^{ij}]` of the indecomposables
(Gabriel / Abeasis-Del Fra), `s` a `Dict`.  Zero multiplicities are dropped.

    QuiverOrbit(Q, c)

The same, with the multiset given as an [`IndecCombination`](@ref):

```julia-repl
julia> Q = TypeAQuiver([-1]);            # 1 <- 2

julia> QuiverOrbit(Q, 2*X[1,1] + 2*X[2,2])
2*X[1,1] + 2*X[2,2]   [e = [2, 2], codim = 4]
```
"""
struct QuiverOrbit
    Q::TypeAQuiver
    s::Dict{Tuple{Int,Int},Int}
end

function QuiverOrbit(Q::TypeAQuiver, s::AbstractDict)
    sf = Dict{Tuple{Int,Int},Int}(k => v for (k, v) in s if v != 0)
    return QuiverOrbit(Q, sf)
end

function QuiverOrbit(Q::TypeAQuiver, c::IndecCombination)
    nv = nverts(Q)
    for ((i, j), m) in c.s
        (1 <= i <= j <= nv) || throw(ArgumentError(
            "QuiverOrbit: X[$i,$j] is not an indecomposable of the quiver $Q " *
            "(need 1 <= i <= j <= $nv)"))
        m >= 0 || throw(ArgumentError("QuiverOrbit: negative multiplicity $m on X[$i,$j]"))
    end
    return QuiverOrbit(Q, Dict{Tuple{Int,Int},Int}(k => v for (k, v) in c.s if v != 0))
end

function Base.show(io::IO, o::QuiverOrbit)
    print(io, _combination_string(o.s),
          "   [e = ", dim_vector(o), ", codim = ", codim(o), "]")
end

"""
    dim_vector(o) -> Vector{Int}

`e = (e_1,...,e_{n+1})`, `e_k = sum_{i<=k<=j} s[(i,j)]`, as a vector (index
`k` holds `e_k`).
"""
function dim_vector(o::QuiverOrbit)
    nv = nverts(o.Q)
    return [sum((m for ((i, j), m) in o.s if i <= k <= j); init=0) for k in 1:nv]
end

# total connections from column i to column j, i<=j (BR Lemma 1/Cor 2).
function _rnum(o::QuiverOrbit, i::Int, j::Int)
    s = 0
    for ((k, l), m) in o.s
        (k <= i && l >= j) && (s += m)
    end
    return s
end

"""
    r_numbers(o) -> Dict{Tuple{Int,Int},Int}

`r_{ij} = sum_{k<=i, l>=j} s[(k,l)]`, for all `1 <= i <= j <= n+1`.
"""
function r_numbers(o::QuiverOrbit)
    nv = nverts(o.Q)
    return Dict{Tuple{Int,Int},Int}((i, j) => _rnum(o, i, j)
                                     for i in 1:nv for j in i:nv)
end

"""
    codim(o) -> Int

`d(mu) = codim_C(mu)` (BR Lemma 1 + Cor. 2) = the length of any minimal lace
diagram for `o`.
"""
function codim(o::QuiverOrbit)
    Q = o.Q
    nv = nverts(Q)
    d = 0
    for i in 1:nv, j in (i + 1):nv
        di1 = Q.delta[i]       # delta(i)
        dj = Q.delta[j - 1]    # delta(j-1)
        if di1 == dj
            d += (_rnum(o, i + 1, j) - _rnum(o, i, j)) * (_rnum(o, i, j - 1) - _rnum(o, i, j))
        else
            d += _rnum(o, i, j) * get(o.s, (i + 1, j - 1), 0)
        end
    end
    return d
end

"""
    orbits(Q, e) -> Vector{QuiverOrbit}

All orbits of dimension vector `e` (a length-`nverts(Q)` vector, `e[k] = e_k`).
"""
function orbits(Q::TypeAQuiver, e::Vector{Int})
    R = indecomposables(Q)
    n = length(R)
    out = QuiverOrbit[]
    function rec(k::Int, cur::Dict{Tuple{Int,Int},Int}, rem::Vector{Int})
        if k > n
            all(iszero, rem) && push!(out, QuiverOrbit(Q, copy(cur)))
            return
        end
        i, j = R[k]
        cap = minimum(rem[v] for v in i:j)
        for m in 0:cap
            cur[(i, j)] = m
            rem2 = copy(rem)
            for v in i:j
                rem2[v] -= m
            end
            rec(k + 1, cur, rem2)
        end
        delete!(cur, (i, j))
        return nothing
    end
    rec(1, Dict{Tuple{Int,Int},Int}(), copy(e))
    return out
end

################################################################################
# 4. Chern-root rings
################################################################################

export quiver_ring, quiver_vars

"""
    quiver_ring(e; coeff=ZZ, varname=:x) -> MPolyRing

Polynomial ring with Chern-root variables `x1_1,...,x1_{e_1}, x2_1,...,
x2_{e_2}, ...` (one block per vertex, `e[k] = e_k` variables at vertex `k`).
"""
function quiver_ring(e::Vector{Int}; coeff=ZZ, varname::Symbol=:x)
    names = String[]
    for i in 1:length(e)
        for j in 1:e[i]
            push!(names, "$(varname)$(i)_$(j)")
        end
    end
    R, _ = polynomial_ring(coeff, names)
    return R
end

"""
    quiver_vars(R, e; varname=:x) -> Vector{Vector{elem_type(R)}}

The Chern roots `x^k_1,...,x^k_{e_k}` at each vertex `k` (entry `k` of the
result), recovered from `R` by exact name lookup (`"x\$(k)_\$(j)"`)
rather than by prefix -- `extract_vars` would over-match once there are >= 10
vertices (`x1` catching `x10_1`, etc.).
"""
function quiver_vars(R::MPolyRing, e::Vector{Int}; varname::Symbol=:x)
    namemap = Dict{String,elem_type(R)}()
    for v in gens(R)
        namemap[string(v)] = v
    end
    return [[namemap["$(varname)$(i)_$(j)"] for j in 1:e[i]] for i in 1:length(e)]
end

################################################################################
# 5. COHA product (Rimanyi eq. (12) / Lemma 8.1)
################################################################################

export coha_product, quiver_dimvec

# all tuples (S_1,...,S_r) of disjoint subsets of 1:total with |S_u|=sizes[u].
function _ordered_set_partitions(total::Int, sizes::Vector{Int})
    r = length(sizes)
    if r == 1
        @assert sizes[1] == total "size mismatch in _ordered_set_partitions"
        return [[collect(1:total)]]
    end
    res = Vector{Vector{Int}}[]
    function rec(remaining::Vector{Int}, k::Int, acc::Vector{Vector{Int}})
        if k == r
            push!(res, vcat(acc, [remaining]))
            return
        end
        for S in combinations(remaining, sizes[k])
            rest = setdiff(remaining, S)
            rec(rest, k + 1, vcat(acc, [collect(S)]))
        end
        return nothing
    end
    rec(collect(1:total), 1, Vector{Int}[])
    return res
end

"""
    coha_product(Q, factors; ring) -> elem

`f_1 * ... * f_r` (Rimanyi eq. (12), multi-factor form).  `factors` is a
vector of `gamma_u => f_u` pairs: `gamma_u::Vector{Int}` a dimension vector
(`gamma_u[k] = gamma_u(k)`), and `f_u::Function` mapping
`vars::Vector{Vector{elem}}` (`vars[k]` the Chern roots at vertex `k` fed to
this factor) to an element of `ring`.  `ring` must already contain the Chern
roots `x\$(k)_\$(j)` for the total dimension vector `gamma = sum gamma_u`
(e.g. `ring = quiver_ring(gamma)`).
"""
function coha_product(Q::TypeAQuiver, factors::AbstractVector; ring::MPolyRing)
    r = length(factors)
    gammas = [Vector{Int}(first(f)) for f in factors]
    fns = [last(f) for f in factors]
    nv = nverts(Q)
    gamma = [sum(g[i] for g in gammas) for i in 1:nv]
    x = quiver_vars(ring, gamma)
    per_vertex = [_ordered_set_partitions(gamma[i], [g[i] for g in gammas]) for i in 1:nv]

    F = fraction_field(ring)
    total = zero(F)
    for choice in Iterators.product(per_vertex...)
        # choice[i][u] = S_{i,u}, positions into x[i]
        num = ring(1)
        for u in 1:r
            vars_u = [[x[i][s] for s in choice[i][u]] for i in 1:nv]
            num *= fns[u](vars_u)
        end
        for a in arrows(Q)
            t, h = tail(Q, a), head(Q, a)
            for u in 1:r, v in (u + 1):r
                for s in choice[t][u], sp in choice[h][v]
                    num *= (x[h][sp] - x[t][s])
                end
            end
        end
        den = ring(1)
        for i in 1:nv, u in 1:r, v in (u + 1):r
            for s in choice[i][u], sp in choice[i][v]
                den *= (x[i][sp] - x[i][s])
            end
        end
        total += F(num) // F(den)
    end
    @assert isone(denominator(total)) "coha_product: nonzero denominator remains"
    return numerator(total)
end

"""
    quiver_dimvec(R, nv; varname=:x) -> Vector{Int}

Recover the dimension vector of a ring built by `quiver_ring`, padded to `nv`
vertices: `gamma[i]` is the number of variables `x\$(i)_*` in `R`.  Trailing
zeros of `gamma` leave no trace in the variable names, which is why `nv` must
be supplied.  Throws unless `R`'s generators are exactly those of
`quiver_ring(gamma)`, in that order.
"""
function quiver_dimvec(R::MPolyRing, nv::Int; varname::Symbol=:x)
    gamma = zeros(Int, nv)
    pat = Regex("^" * string(varname) * raw"(\d+)_(\d+)$")
    names = [string(v) for v in gens(R)]
    for nm in names
        m = match(pat, nm)
        m === nothing && error("quiver_dimvec: $R is not a quiver ring " *
                               "(variable \"$nm\" is not of the form $(varname)i_j)")
        i = parse(Int, m[1])
        (1 <= i <= nv) || error("quiver_dimvec: variable \"$nm\" refers to vertex $i, " *
                                "outside 1:$nv")
        gamma[i] += 1
    end
    expected = [string(v) for v in gens(quiver_ring(gamma; varname=varname))]
    names == expected ||
        error("quiver_dimvec: $R is not a quiver ring; expected generators " *
              "$expected, got $names")
    return gamma
end

# A class given as a polynomial `p` in its own quiver ring becomes the closure
# the localization sum wants: substitute the roots chosen at this fixed point,
# vertex-major, for p's own variables (p's j-th root at vertex i <- the j-th
# smallest chosen ambient root there).
function _poly_closure(p::MPolyRingElem, R::MPolyRing)
    Rp = parent(p)
    nvars(Rp) == 0 && return (v -> R(constant_coefficient(p)))
    return (v -> evaluate(p, R.(vcat(v...))))
end

"""
    coha_product(Q, ps::AbstractVector{<:MPolyRingElem}; ring=nothing, varname=:x) -> elem

`p_1 * ... * p_r`, the factors given as **polynomials** rather than closures.
Each `p_u` must live in its own `quiver_ring(gamma_u)`, which is what pins down
that factor's dimension vector -- so the factors may (and generally do) involve
different variable sets, and no dimension vectors need be passed separately.
`p_u` should be symmetric in the Chern roots at each vertex, as befits a class
in `H_{gamma_u}`; this is not checked.

`ring` defaults to `quiver_ring(gamma)` for the total `gamma = sum_u gamma_u`,
over the coefficient ring of `p_1`'s parent.

```julia-repl
julia> Q = TypeAQuiver([-1]);            # 1 <- 2

julia> R1 = quiver_ring([1,0]); R2 = quiver_ring([0,1]);

julia> coha_product(Q, [R2(1), R1(1)])   # 1_(0,1) * 1_(1,0)
x1_1 - x2_1
```
"""
function coha_product(Q::TypeAQuiver, ps::AbstractVector{<:MPolyRingElem};
                      ring::Union{MPolyRing,Nothing}=nothing, varname::Symbol=:x)
    isempty(ps) && error("coha_product: need at least one factor")
    nv = nverts(Q)
    gammas = [quiver_dimvec(parent(p), nv; varname=varname) for p in ps]
    gamma = [sum(g[i] for g in gammas) for i in 1:nv]
    R = ring === nothing ?
        quiver_ring(gamma; coeff=base_ring(parent(first(ps))), varname=varname) : ring
    factors = Pair{Vector{Int},Function}[gammas[u] => _poly_closure(ps[u], R)
                                          for u in eachindex(ps)]
    return coha_product(Q, factors; ring=R)
end

################################################################################
# 6. Double Schubert polynomials, Buch-Rimanyi convention
################################################################################

################################################################################
# 7. Lace diagrams and the Buch-Rimanyi component formula
################################################################################

export lace_diagrams, minimal_lace_diagrams, component_formula, orbit_class

function _strands(o::QuiverOrbit)
    out = Tuple{Int,Int}[]
    for ij in sort(collect(keys(o.s)))
        for _ in 1:o.s[ij]
            push!(out, ij)
        end
    end
    return out
end

function _perm_length(w::Vector{Int})
    n = length(w)
    return sum(1 for i in 1:n for j in (i + 1):n if w[i] > w[j]; init=0)
end

"""
    read_perm(pairs, eh, et) -> Vector{Int}

The permutation `w_a` of an (extended) lace diagram along one arrow (BR
Sec. 2.1).  `pairs`: `(k,j)` with `k` a head-column dot position (`1..eh`)
connected to tail-column dot position `j` (`1..et`).  `w` is the unique
partial permutation from `eh` to `et` elements matching `pairs` -- "minimal
length" is automatic once that condition is imposed.
"""
function read_perm(pairs::Vector{Tuple{Int,Int}}, eh::Int, et::Int)
    C = Dict{Int,Int}(pairs)
    U = sort(collect(setdiff(Set(1:eh), keys(C))))
    T = sort(collect(setdiff(Set(1:et), Set(values(C)))))
    w = Dict{Int,Int}(C)
    for (idx, u) in enumerate(U)
        w[u] = et + idx
    end
    nxt = et + length(U) + 1
    p = eh + 1
    for tv in T
        w[p] = tv
        p += 1
    end
    M = eh + et + 2
    while p <= M
        w[p] = nxt
        nxt += 1
        p += 1
    end
    out = [w[i] for i in 1:M]
    while length(out) > 1 && out[end] == length(out)
        pop!(out)
    end
    return out
end

"""
    lace_diagrams(Q, o) -> Vector{Vector{Vector{Int}}}

Enumerate lace diagrams for the orbit: a diagram is a choice, for each column
`i`, of a bijection from the strands through column `i` to the dot positions
`1..e_i` (top to bottom).  Each returned entry is `(w_1,...,w_n)`, one
permutation per arrow -- duplicates across placements are *not* removed here
(see `minimal_lace_diagrams`).
"""
function lace_diagrams(Q::TypeAQuiver, o::QuiverOrbit)
    strandsv = _strands(o)
    e = dim_vector(o)
    nv = nverts(Q)
    through = [[k for (k, ij) in enumerate(strandsv) if ij[1] <= v <= ij[2]]
               for v in 1:nv]
    perm_choices = [collect(permutations(through[v])) for v in 1:nv]

    results = Vector{Vector{Int}}[]
    for placement in Iterators.product(perm_choices...)
        pos = Vector{Dict{Int,Int}}(undef, nv)
        for v in 1:nv
            d = Dict{Int,Int}()
            for (slot, k) in enumerate(placement[v])
                d[k] = slot
            end
            pos[v] = d
        end
        ws = Vector{Int}[]
        for a in arrows(Q)
            t, h = tail(Q, a), head(Q, a)
            pairs = Tuple{Int,Int}[]
            for (k, ij) in enumerate(strandsv)
                i, j = ij
                if i <= min(t, h) && j >= max(t, h)
                    if Q.delta[a] == 1
                        push!(pairs, (pos[h][k], pos[t][k]))
                    else
                        push!(pairs, (e[h] + 1 - pos[h][k], e[t] + 1 - pos[t][k]))
                    end
                end
            end
            push!(ws, read_perm(pairs, e[h], e[t]))
        end
        push!(results, ws)
    end
    return results
end

"""
    minimal_lace_diagrams(Q, o) -> Vector{Vector{Vector{Int}}}

Minimal (`length(w) == codim(o)`) lace diagrams, de-duplicated by their
permutation sequence `(w_1,...,w_n)`.
"""
function minimal_lace_diagrams(Q::TypeAQuiver, o::QuiverOrbit)
    d = codim(o)
    out = Vector{Vector{Int}}[]
    seen = Set{Vector{Vector{Int}}}()
    for ws in lace_diagrams(Q, o)
        L = sum(_perm_length(w) for w in ws; init=0)
        if L == d && !(ws in seen)
            push!(seen, ws)
            push!(out, ws)
        end
    end
    return out
end

"""
    component_formula(Q, o; ring=quiver_ring(dim_vector(o))) -> elem

Buch-Rimanyi Theorem 1: `Q_mu = sum` over minimal lace diagrams of
`prod_{delta(a)=+1} S^{BR}_{w_a}(x^{h(a)};x^{t(a)}) *
 prod_{delta(a)=-1} S^{BR}_{w_a}(x~^{h(a)};x~^{t(a)})`, `x~^i` the reversed
Chern-root list at vertex `i`.

Each `S^{BR}_w(X;Y)` (Buch-Rimanyi's convention `S^{BR}_{w0}(x;y) =
prod_{i+j<=m} (x_i - y_j)`) is computed in a small auxiliary ring via the
host package's `schub_poly(...; double=true)` (package convention
`S^{pkg}_{w0}(x;y) = prod(x_i+y_j)`, so `S^{BR}_w(x;y) = S^{pkg}_w(x;-y)`)
and substituted into `ring` with `evaluate`, negating the `y` values as
they go in.  Since `w` is required to be a partial permutation from `eh`
to `et` elements, the result provably does not depend on the auxiliary
ring's variables beyond `x_1..x_{eh}, y_1..y_{et}`; this is asserted before
substituting (rather than relied upon).
"""
function component_formula(Q::TypeAQuiver, o::QuiverOrbit;
                            ring::MPolyRing=quiver_ring(dim_vector(o)))
    e = dim_vector(o)
    xv = quiver_vars(ring, e)
    total = ring(0)
    for ws in minimal_lace_diagrams(Q, o)
        term = ring(1)
        for (idx, a) in enumerate(arrows(Q))
            t, h = tail(Q, a), head(Q, a)
            w = ws[idx]
            X, Y = Q.delta[a] == 1 ? (xv[h], xv[t]) : (reverse(xv[h]), reverse(xv[t]))

            m = max(length(w) - 1, 1)
            Raux = schub_ring(m, m)
            p = schub_poly(w; double=true, ring=Raux)
            xa = extract_vars(Raux; varname=:x)
            ya = extract_vars(Raux; varname=:y)
            nx, ny = length(xa), length(ya)
            eh, et = length(X), length(Y)

            for ev in exponent_vectors(p)
                for i in (eh + 1):nx
                    @assert ev[i] == 0 "component_formula: padding variable x$(i) survived for w=$w (eh=$eh)"
                end
                for j in (et + 1):ny
                    @assert ev[nx + j] == 0 "component_formula: padding variable y$(j) survived for w=$w (et=$et)"
                end
            end

            z = zero(ring)
            xvals = [i <= eh ? ring(X[i]) : z for i in 1:nx]
            yvals = [j <= et ? ring(-Y[j]) : z for j in 1:ny]
            term *= evaluate(p, vcat(xvals, yvals))
        end
        total += term
    end
    return total
end

"""
    orbit_class(Q, o; ring=quiver_ring(dim_vector(o)), method=:lace) -> elem

The equivariant class of the orbit closure, via `method=:lace` (default,
`component_formula`) or `method=:coha` (Rimanyi Thm 10.1: `1_{m_1 beta_1} *
... * 1_{m_N beta_N}` in root order).  The two must agree.
"""
function orbit_class(Q::TypeAQuiver, o::QuiverOrbit;
                      ring::MPolyRing=quiver_ring(dim_vector(o)), method::Symbol=:lace)
    if method == :lace
        return component_formula(Q, o; ring=ring)
    elseif method == :coha
        order = root_order(Q)
        factors = Pair{Vector{Int},Function}[]
        for beta in order
            m = get(o.s, beta, 0)
            m == 0 && continue
            g = m .* _dimvec(Q, beta)
            push!(factors, g => (v -> ring(1)))
        end
        isempty(factors) && return ring(1)
        return coha_product(Q, factors; ring=ring)
    else
        error("orbit_class: unknown method $method (expected :lace or :coha)")
    end
end
