# src/cases.jl
# Which parameters are inferred in which case. No numbers here: values and priors
# come from default_params (params.jl) or from measurement files (Σ_marker, needle).
#
# Requires: params.jl

const PHYS   = [:γ, :Rapex]                              # physical parameters
const REL    = [:θx, :θy, :θz, :tx, :ty, :tz]            # relative pose drop -> marker
const MARKER = [:mrx, :mry, :mrz, :mtx, :mty, :mtz]      # correction on the ArUco pose
const NEEDLE = [:scale, :u0, :v0]                        # conventional: scale + image origin

const CAMERA_CASES       = (:physics_only, :relative, :marker, :both)
const CONVENTIONAL_CASES = (:needle, :needle_scale)
const CASES              = (CAMERA_CASES..., CONVENTIONAL_CASES...)

"""
    params, free = case_params(name; Σ_marker = nothing, needle = nothing, kwargs...)

Parameter table and free parameters for a case.

Camera method (data mapped with the camera model):
- `:physics_only` : γ, Rapex inferred; camera completely fixed
- `:relative`     : + relative pose drop -> marker inferred; ArUco pose fixed (= current setup)
- `:marker`       : + ArUco pose correction inferred; relative pose fixed
- `:both`         : relative pose and ArUco correction both inferred

Conventional method (px -> mm with the scale from the needle):
- `:needle`       : γ, Rapex inferred; scale and origin fixed
                    (scale uncertainty to be handled in the noise model, not as a parameter)
- `:needle_scale` : + scale and origin u0, v0 inferred, with priors from the needle measurement

Inputs:
- `Σ_marker` : 6×6 ArUco pose covariance, required for `:marker` and `:both`
- `needle`   : NamedTuple (scale, σ_scale, u0, σ_u0, v0, σ_v0), required for `:needle` and `:needle_scale`
Other keywords (γ, tx, Rcap, rot_first, ...) are passed on to `default_params`.

In the conventional cases the camera parameters (REL, MARKER) stay fixed and are not
used by the forward model.
"""
function case_params(name::Symbol; Σ_marker = nothing, needle = nothing, kwargs...)
    name in CASES || error("Unknown case :$name. Choose from $(CASES)")

    if name in (:marker, :both) && Σ_marker === nothing
        error("Case :$name infers the ArUco pose correction: give Σ_marker (6×6 ArUco pose covariance).")
    end
    if name in CONVENTIONAL_CASES && needle === nothing
        error("Case :$name uses the needle scale: give needle = (scale, σ_scale, u0, σ_u0, v0, σ_v0).")
    end

    params = default_params(; Σ_marker = Σ_marker, needle = needle, kwargs...)

    free = name == :physics_only ? PHYS :
           name == :relative     ? vcat(PHYS, REL) :
           name == :marker       ? vcat(PHYS, MARKER) :
           name == :both         ? vcat(PHYS, REL, MARKER) :
           name == :needle       ? PHYS :
                                   vcat(PHYS, NEEDLE)        # :needle_scale

    # TODO (later): for :relative, widen the relative-pose prior to the "effective" prior
    # (setup knowledge + ArUco uncertainty), since the ArUco pose is fixed in this case.

    return params, free
end