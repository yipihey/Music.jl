# Cosmological (zoom-in) IC "problem setup": a typed MusicSpec → MUSIC config file
# → in-process music_generate → each target code's native IC files. This is the
# Julia-side surface the MultiCode framework calls to make cosmological ICs for
# Enzo / RAMSES / Arepo from one problem definition.

"""
    MusicSpec

A cosmological initial-conditions problem for MUSIC, captured as a typed Julia
value (the analogue of EnzoNG's `Problem` for cosmology). `levelmax > levelmin`
makes it a **zoom-in** (a refined Lagrangian region around `ref_center` of
half-extent `ref_extent`, in box fractions); `levelmax == levelmin` is unigrid.

`format` selects the target code's native IC writer:
`:enzo` (Enzo CosmologySimulation files), `:ramses`/`:grafic2` (GRAFIC2 + namelist),
`:arepo` (Arepo/Gadget HDF5), `:gadget2`.

Fields (all keyword, with cosmology defaulting to a Planck-ish ΛCDM):

- `boxlength` — comoving box size [Mpc/h]
- `zstart` — initial redshift
- `levelmin`, `levelmax` — root and finest refinement levels (2^level cells/dim)
- `levelmin_TF` — level at which the density field is computed (default `levelmin`)
- `Omega_m, Omega_L, Omega_b, H0, sigma_8, nspec` — cosmology
- `transfer` — transfer-function plugin (`"eisenstein"` built-in; `"camb"`/`"class"` need files/CLASS)
- `seed` — white-noise seed (applied per noise level)
- `noise_files` — optional map `level => path`; when present, MUSIC reads the
  white-noise field for that level from the file instead of drawing from `seed`
- `poisson_solver` — Poisson backend selector (`:auto`, `:multigrid`, `:fft`, or
  `:ka_poisson` for the KernelAbstractions seam)
- `baryons`, `use_2LPT` — physics switches
- `ref_center`, `ref_extent` — zoom region centre and half-extent (box fractions; ignored if unigrid)
- `padding`, `overlap`, `align_top` — zoom grid construction knobs
- `format`, `filename` — output plugin + output name
"""
Base.@kwdef struct MusicSpec
    boxlength::Float64
    zstart::Float64               = 50.0
    levelmin::Int
    levelmax::Int                 = levelmin
    levelmin_TF::Int              = levelmin
    Omega_m::Float64              = 0.3099
    Omega_L::Float64              = 0.6901
    Omega_b::Float64              = 0.0488
    H0::Float64                   = 67.74
    sigma_8::Float64              = 0.8159
    nspec::Float64                = 0.9667
    transfer::String              = "eisenstein"
    seed::Int                     = 12345
    noise_files::Dict{Int,String} = Dict{Int,String}()
    poisson_solver::Symbol        = :auto
    baryons::Bool                 = false
    use_2LPT::Bool                = false
    ref_center::NTuple{3,Float64} = (0.5, 0.5, 0.5)
    ref_extent::NTuple{3,Float64} = (0.2, 0.2, 0.2)
    padding::Int                  = 8
    overlap::Int                  = 4
    align_top::Bool               = false
    format::Symbol                = :enzo
    filename::String              = "ics"
end

"Map a MusicSpec.format symbol to the MUSIC output-plugin name."
function _output_format(fmt::Symbol)
    fmt === :enzo                       && return "enzo"
    (fmt === :ramses || fmt === :grafic2) && return "grafic2"
    fmt === :arepo                      && return "arepo"
    fmt === :gadget2                    && return "gadget2"
    error("MusicSpec: unsupported output format $(fmt) (use :enzo, :ramses/:grafic2, :arepo, :gadget2)")
end

"Map a MusicSpec.poisson_solver symbol to the native MUSIC plugin name."
function _poisson_solver(solver::Symbol)
    solver === :auto       && return ""
    solver === :multigrid  && return "mg_poisson"
    solver === :fft        && return "fft_poisson"
    solver === :ka_poisson && return "ka_poisson"
    error("MusicSpec: unsupported poisson_solver $(solver) (use :auto, :multigrid, :fft, or :ka_poisson)")
end

"""
    write_config(spec::MusicSpec, path::AbstractString; filename=spec.filename)

Write a MUSIC `.conf` for `spec` to `path`. `filename` overrides the output name
(useful to point it at an absolute location). Returns `path`.
"""
function write_config(spec::MusicSpec, path::AbstractString; filename::AbstractString = spec.filename)
    iszoom = spec.levelmax > spec.levelmin
    fmt = _output_format(spec.format)
    open(path, "w") do io
        println(io, "[setup]")
        println(io, "boxlength    = ", spec.boxlength)
        println(io, "zstart       = ", spec.zstart)
        println(io, "levelmin     = ", spec.levelmin)
        println(io, "levelmin_TF  = ", spec.levelmin_TF)
        println(io, "levelmax     = ", spec.levelmax)
        # padding/overlap are read unconditionally by some plugins (e.g. grafic2),
        # so always emit them; the zoom region is only meaningful when refining.
        println(io, "padding      = ", spec.padding)
        println(io, "overlap      = ", spec.overlap)
        if iszoom
            println(io, "ref_center   = ", join(spec.ref_center, ", "))
            println(io, "ref_extent   = ", join(spec.ref_extent, ", "))
        end
        println(io, "align_top    = ", spec.align_top ? "yes" : "no")
        println(io, "baryons      = ", spec.baryons ? "yes" : "no")
        println(io, "use_2LPT     = ", spec.use_2LPT ? "yes" : "no")
        println(io, "use_LLA      = no")
        println(io)
        println(io, "[cosmology]")
        println(io, "Omega_m      = ", spec.Omega_m)
        println(io, "Omega_L      = ", spec.Omega_L)
        println(io, "Omega_b      = ", spec.Omega_b)
        println(io, "H0           = ", spec.H0)
        println(io, "sigma_8      = ", spec.sigma_8)
        println(io, "nspec        = ", spec.nspec)
        println(io, "transfer     = ", spec.transfer)
        println(io)
        println(io, "[random]")
        # one seed per noise level over the full range MUSIC may draw on
        for L in spec.levelmin:max(spec.levelmax, spec.levelmin_TF)
            if haskey(spec.noise_files, L)
                println(io, "seed[", L, "]      = ", spec.noise_files[L])
            else
                println(io, "seed[", L, "]      = ", spec.seed)
            end
        end
        println(io)
        println(io, "[output]")
        println(io, "format       = ", fmt)
        println(io, "filename     = ", filename)
        fmt == "grafic2" && println(io, "ramses_nml   = yes")
        println(io)
        println(io, "[poisson]")
        psolver = _poisson_solver(spec.poisson_solver)
        !isempty(psolver) && println(io, "solver       = ", psolver)
        spec.poisson_solver === :fft && println(io, "kspace       = yes")
        spec.poisson_solver in (:multigrid, :ka_poisson) && println(io, "kspace       = no")
        println(io, "accuracy     = 1e-5")
        println(io, "pre_smooth   = 3")
        println(io, "post_smooth  = 3")
        println(io, "smoother     = gs")
        println(io, "laplace_order = 6")
        println(io, "grad_order   = 6")
    end
    return path
end

"""
    generate(spec::MusicSpec; workdir=mktempdir(), check=true) -> NamedTuple

Generate the initial conditions for `spec`: write a MUSIC config into `workdir`,
run [`music_generate`](@ref) in-process (CWD = `workdir`, so all MUSIC products
land there), and return `(; rc, dir, output, format, config)` where `output` is
the absolute path of the IC the target code reads (a directory for `:enzo`, a file
or directory for the others). With `check=true`, a non-zero MUSIC return raises
with [`last_error`](@ref).
"""
function generate(spec::MusicSpec; workdir::AbstractString = mktempdir(), check::Bool = true)
    mkpath(workdir)
    conf = joinpath(workdir, "music.conf")
    out  = joinpath(workdir, spec.filename)
    write_config(spec, conf; filename = out)        # absolute output path under workdir
    rc = cd(workdir) do
        music_generate(conf)
    end
    if check && rc != 0
        error("MUSIC failed (rc=$rc) for format $(spec.format): ", last_error())
    end
    return (; rc, dir = workdir, output = out, format = spec.format, config = conf)
end
