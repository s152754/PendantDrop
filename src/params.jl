# Parameters by name, in physical units.
# Per parameter you choose whether the sampler works in log space; the conversion
# (and the prior correction that goes with it) is handled here, out of sight.
#
# Requires: Distributions, LinearAlgebra, and mostdln from BI_functions.jl (for default_params)

"""
One model parameter. Everything the user enters is in PHYSICAL units.

- `name`     : e.g. :γ, :Rapex, :tx
- `prior`    : prior distribution of the PHYSICAL value (e.g. LogNormal for γ)
- `init`     : physical starting value, also the value used when the parameter is fixed
- `logscale` : true  -> the sampler works with log(value)
               false -> the sampler works with the value itself
- `unit`     : physical unit of `init` and `prior`, e.g. "mN/m", "mm", "deg", "rad".
               The prior, the init value and the forward model must all use this unit.
"""
struct Param
    name::Symbol
    prior::Distribution
    init::Float64
    logscale::Bool
    unit::String

    function Param(name::Symbol, prior::Distribution, init::Real, logscale::Bool, unit::AbstractString = "")
        if logscale
            minimum(prior) >= 0 || error("Parameter $name: log scale needs a prior on positive values (e.g. LogNormal), got $(typeof(prior))")
            init > 0 || error("Parameter $name: log scale needs init > 0, got $init")
        end
        return new(name, prior, Float64(init), logscale, String(unit))
    end
end

# ---------------------------------------------------------------------------
# Conversion between physical value x and sampler value y
# ---------------------------------------------------------------------------
to_physical(par::Param, y) = par.logscale ? exp(y) : y
to_sampling(par::Param, x) = par.logscale ? log(x) : x

# ---------------------------------------------------------------------------
# Parameter table
# ---------------------------------------------------------------------------
"""
The default parameter table, equal to `prior6` + the values of `test` in main_BI.jl.
All values in physical units.

Note: Normal(μ, σ) on log γ (as in prior6) is the same distribution as
LogNormal(μ, σ) on γ, so the prior is unchanged.
"""
function default_params(; γ = 72.0, Rapex = 1.62,
                          θx = 0.0, θy = 0.0, θz = 0.0,
                          tx = -8.3, ty = 0.6, tz = 0.0,
                          Rcap = 1.6, σpr = 0.25,
                          Σ_marker = nothing, rot_first = true,
                          needle = nothing)
    μγ, σγ = mostdln(72.0, σpr * 72.0)[1:2]
    μR, σR = mostdln(Rcap, σpr * Rcap)[1:2]
    σm = marker_sigmas(Σ_marker; rot_first = rot_first)
    nd = needle_values(needle)
    return [
        #     name    prior                 init   logscale unit
        Param(:γ,     LogNormal(μγ, σγ),    γ,     true,   "mN/m"),
        Param(:Rapex, LogNormal(μR, σR),    Rapex, true,   "mm"),
        # relative pose drop -> marker: Euler angles as in Camera.getRrel_fn (Rz*Ry*Rx),
        # translation in marker coordinates
        Param(:θx,    Normal(0.0, 5.0),     θx,    false,  "deg"),
        Param(:θy,    Normal(0.0, 5.0),     θy,    false,  "deg"),
        Param(:θz,    Normal(0.0, 5.0),     θz,    false,  "deg"),
        Param(:tx,    Normal(-8.25, 0.5),   tx,    false,  "mm"),
        Param(:ty,    Normal(0.6, 0.5),     ty,    false,  "mm"),
        Param(:tz,    Normal(0.0, 0.5),     tz,    false,  "mm"),
        # ArUco pose correction, convention of camera_uncertainties.jl:
        #   rotation:    R_new = R * Exp(δr), δr = rotation vector in marker axes [rad]
        #   translation: t_new = t + Δt, in camera axes [mm]
        # init 0 = exactly the ArUco estimate.
        Param(:mrx,   Normal(0.0, σm[1]),   0.0,   false,  "rad"),
        Param(:mry,   Normal(0.0, σm[2]),   0.0,   false,  "rad"),
        Param(:mrz,   Normal(0.0, σm[3]),   0.0,   false,  "rad"),
        Param(:mtx,   Normal(0.0, σm[4]),   0.0,   false,  "mm"),
        Param(:mty,   Normal(0.0, σm[5]),   0.0,   false,  "mm"),
        Param(:mtz,   Normal(0.0, σm[6]),   0.0,   false,  "mm"),
        # Conventional method: scale from the needle diameter, plus the image origin
        #   r = scale * (u - u0),  z = scale * (v - v0)   (sign of z to be checked)
        # scale = needle diameter [mm] / needle diameter [px]
        # (u0, v0) = point on the symmetry axis where the drop meets the needle (z = 0 in PD_fn)
        Param(:scale, nd.scale_prior,       nd.scale, true, "mm/px"),
        Param(:u0,    nd.u0_prior,          nd.u0, false,  "px"),
        Param(:v0,    nd.v0_prior,          nd.v0, false,  "px"),
    ]
end

"""
Values for the conventional-method parameters, from a NamedTuple `needle` with fields

    scale, σ_scale : scale [mm/px] = needle diameter [mm] / needle diameter [px], and its std
    u0, σ_u0       : image column of the symmetry axis (needle centre) [px], and its std
    v0, σ_v0       : image row where the drop meets the needle (needle tip) [px], and its std
                     This is z = 0 in PD_fn.

e.g. needle = (scale = 0.0065, σ_scale = 3e-5, u0 = 2010.0, σ_u0 = 1.0, v0 = 1530.0, σ_v0 = 1.0)
(made-up numbers, only to show the format)

The prior on scale is LogNormal with median `scale` and relative spread σ_scale/scale.
If `needle === nothing`, placeholders are returned. That is harmless as long as these
parameters are FIXED and unused; `case_params` refuses the conventional cases without
real values.
"""
function needle_values(needle)
    if needle === nothing
        return (scale = 1.0, scale_prior = LogNormal(0.0, 1.0),
                u0 = 0.0, u0_prior = Normal(0.0, 1.0),
                v0 = 0.0, v0_prior = Normal(0.0, 1.0))
    end
    for f in (:scale, :σ_scale, :u0, :σ_u0, :v0, :σ_v0)
        hasproperty(needle, f) || error("needle is missing field :$f")
    end
    needle.scale > 0 || error("needle.scale must be > 0")
    return (scale = needle.scale, scale_prior = LogNormal(log(needle.scale), needle.σ_scale / needle.scale),
            u0 = needle.u0, u0_prior = Normal(needle.u0, needle.σ_u0),
            v0 = needle.v0, v0_prior = Normal(needle.v0, needle.σ_v0))
end

"""
Standard deviations of the six ArUco correction parameters, from the 6×6 pose covariance.
Returned in the order [mrx, mry, mrz, mtx, mty, mtz].

- `Σ_marker`  : 6×6 covariance from the ArUco pose uncertainty (rad and mm)
- `rot_first` : true if Σ_marker is ordered [δr; Δt], false if [Δt; δr]

For now only the diagonal is used (independent priors); correlations are ignored.

If `Σ_marker === nothing`, a placeholder σ = 1 is returned. That is harmless as long
as the ArUco parameters are FIXED (their prior is then not used); `case_params`
refuses to free them without a real Σ_marker.
"""
function marker_sigmas(Σ_marker; rot_first::Bool = true)
    Σ_marker === nothing && return fill(1.0, 6)
    size(Σ_marker) == (6, 6) || error("Σ_marker must be 6×6, got $(size(Σ_marker))")
    σ = sqrt.(diag(Σ_marker))
    return rot_first ? σ : vcat(σ[4:6], σ[1:3])
end

"""
Print the parameter table: name, unit, init, prior, sampler space.
"""
function print_params(params::Vector{Param})
    println(rpad("name", 8), rpad("unit", 7), rpad("init", 10), rpad("space", 8), "prior")
    for p in params
        println(rpad(string(p.name), 8), rpad(p.unit, 7), rpad(string(round(p.init, sigdigits=5)), 10),
                rpad(p.logscale ? "log" : "linear", 8), p.prior)
    end
end

"""
Change log/linear per parameter, e.g.
    params2 = set_logscale(params, :γ => false, :tx => false)
Returns a new table; the original stays unchanged.
"""
function set_logscale(params::Vector{Param}, changes::Pair{Symbol,Bool}...)
    d = Dict(changes)
    for name in keys(d)
        any(p -> p.name == name, params) || error("Unknown parameter: $name")
    end
    return [haskey(d, p.name) ? Param(p.name, p.prior, p.init, d[p.name], p.unit) : p for p in params]
end

"""
Change the prior of one or more parameters, e.g.
    params2 = set_prior(params, :γ => LogNormal(log(72), 0.1), :tx => Normal(-8.3, 0.2))
The prior is always on the PHYSICAL value. Returns a new table; the original stays unchanged.
"""
function set_prior(params::Vector{Param}, changes::Pair{Symbol,<:Distribution}...)
    d = Dict(changes)
    for name in keys(d)
        any(p -> p.name == name, params) || error("Unknown parameter: $name")
    end
    return [haskey(d, p.name) ? Param(p.name, d[p.name], p.init, p.logscale, p.unit) : p for p in params]
end

"""Find a parameter by name."""
function getparam(params::Vector{Param}, name::Symbol)
    i = findfirst(p -> p.name == name, params)
    i === nothing && error("Unknown parameter: $name")
    return params[i]
end

"""All parameter names, in table order."""
paramnames(params::Vector{Param}) = [p.name for p in params]

# ---------------------------------------------------------------------------
# Between the sampler and the model
# ---------------------------------------------------------------------------
"""
Starting vector for the sampler (in sampler space), made from the physical `init` values.
You never have to compute log() yourself.
"""
start_vector(free::AbstractVector{Symbol}, params::Vector{Param}) =
    [to_sampling(getparam(params, n), getparam(params, n).init) for n in free]

"""
Sampler vector -> all parameters by name, in PHYSICAL units.

- `θfree`  : the values the sampler works with (sampler space)
- `free`   : the names of those values, in the same order
- `params` : the full parameter table

Parameters not in `free` get their `init` value (= fixed).
Returns a NamedTuple, e.g. p.γ == 72.0, p.tx == -8.3.
"""
function assemble(θfree::AbstractVector, free::AbstractVector{Symbol}, params::Vector{Param})
    @assert length(θfree) == length(free) "θfree and free must have the same length"
    vals = Dict(p.name => p.init for p in params)
    for (name, y) in zip(free, θfree)
        vals[name] = to_physical(getparam(params, name), y)
    end
    names = Tuple(paramnames(params))
    return NamedTuple{names}(Tuple(vals[n] for n in names))
end

"""
Log prior of the free parameters, in sampler space.

For a log-scale parameter the prior of the physical value is converted to the
prior of y = log(x):  log p_y(y) = log p_x(exp(y)) + y   (Jacobian dx/dy = exp(y)).
Without this term, switching a parameter between log and linear would change
the posterior. With it, the choice only affects how efficiently the sampler moves.
"""
function logprior(θfree::AbstractVector, free::AbstractVector{Symbol}, params::Vector{Param})
    lp = 0.0
    for (name, y) in zip(free, θfree)
        par = getparam(params, name)
        lp += logpdf(par.prior, to_physical(par, y))
        par.logscale && (lp += y)
    end
    return lp
end

"""
Convert a chain (parameters along dimension 1) from sampler space to physical units,
for plotting and post-processing.
"""
function chain_to_physical(chain::AbstractArray, free::AbstractVector{Symbol}, params::Vector{Param})
    out = similar(chain, Float64)
    for (i, n) in enumerate(free)
        par = getparam(params, n)
        selectdim(out, 1, i) .= to_physical.(Ref(par), selectdim(chain, 1, i))
    end
    return out
end