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
- `transfer` — transfer-function plugin. `"eisenstein"` (built-in, no network) or
  `"CLASS"` (computes T(k) internally via the linked CLASS engine — **recommended for
  sub-percent agreement with CAMB/CLASS**; needs the CLASS-enabled library build). A
  hand-fed `camb_file` is deliberately NOT a first-class option here: its column
  convention is easy to mismatch (a wrong `v_cdm`-vs-`d_cdm` scaling silently
  mis-normalizes the field ~2×), the exact "parameter-file mismatch" this front-end exists to avoid.
- `Tcmb` — CMB temperature [K]; sets Ω_r = Ω_γ+Ω_ν,massless internally
- `zero_radiation` — if `false` (default), radiation is kept in H(a) and the growth /
  back-scaling is radiation-aware (correct at high z; negligible at low z). Set `true`
  to reproduce the monofonIC default (radiation dropped) for codes that need it.
- `ztarget` — back-scaling target redshift (default 0): the field is generated so a
  matter-growth N-body run reproduces the linear field at `ztarget`.
- `seed` — white-noise seed (applied per noise level)
- `noise_files` — optional map `level => path`; when present, MUSIC reads the
  white-noise field for that level from the file instead of drawing from `seed`
- `poisson_solver` — Poisson backend selector (`:auto`, `:multigrid`, `:fft`, or
  `:ka_poisson` for the KernelAbstractions seam)
- `baryons`, `use_2LPT` — physics switches
- `region` — zoom-region shape: `:box` (default; `ref_center`/`ref_extent`),
  `:convex_hull`/`:ellipsoid`/`:multibox` (fit a Lagrangian point cloud, see
  `region_point_file`). Non-box regions IGNORE `ref_center`/`ref_extent`.
- `ref_center`, `ref_extent` — box-zoom region centre and half-extent (box fractions; `:box` only)
- `region_point_file` — path to the Lagrangian points (one `x y z` box-fraction per
  line) that the `:convex_hull`/`:ellipsoid`/`:multibox` region must enclose. Trace
  these from a base run (a halo's particles at their initial positions).
- `region_point_shift`, `region_point_levelmin` — optional integer domain shift for the
  point cloud (MUSIC's `region_point_shift`, expressed at `region_point_levelmin`).
- `padding`, `overlap`, `align_top` — zoom grid construction knobs. `padding` is the
  per-level buffer (cells) and is THE stagger knob: each parent level gets
  `⌈child/2⌉ + 2·padding` cells/dim, so the parent/child linear-size ratio is
  `1 + 4·padding/N_child` — always ≤ 2 (a parent never has more cells than its child),
  approaching 2 at the coarsest zoom levels.
- `growth_factor` — if `> 1`, IGNORE the explicit `padding` and instead auto-solve it
  (via [`staggered_padding`](@ref)) from the finest region's size so EVERY parent/child
  ratio lands in `[growth_factor, 2]`: each intermediate grid is "significantly larger"
  than its child (≥ `growth_factor`) yet never exceeds 2× (bounded memory). Needs
  `region_point_file` (or `ref_extent`) to size the finest region. Default `0.0` = off.
- `format`, `filename` — output plugin + output name

Use [`zoom_plan`](@ref) to preview the per-level grid dims / ratios / memory before generating.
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
    Tcmb::Float64                 = 2.7255
    zero_radiation::Bool          = false
    ztarget::Float64              = 0.0
    seed::Int                     = 12345
    noise_files::Dict{Int,String} = Dict{Int,String}()
    poisson_solver::Symbol        = :auto
    baryons::Bool                 = false
    use_2LPT::Bool                = false
    region::Symbol                = :box
    ref_center::NTuple{3,Float64} = (0.5, 0.5, 0.5)
    ref_extent::NTuple{3,Float64} = (0.2, 0.2, 0.2)
    region_point_file::String     = ""
    region_point_shift::Union{Nothing,NTuple{3,Int}} = nothing
    region_point_levelmin::Int    = 0
    padding::Int                  = 8
    growth_factor::Float64        = 0.0
    overlap::Int                  = 4
    align_top::Bool               = false
    format::Symbol                = :enzo
    filename::String              = "ics"
end

"Map a MusicSpec.region symbol to the MUSIC region-generator plugin name."
function _region_name(r::Symbol)
    r === :box                        && return "box"
    r === :convex_hull                && return "convex_hull"
    r === :ellipsoid                  && return "ellipsoid"
    r === :multibox                   && return "multibox"
    error("MusicSpec: unsupported region $(r) (use :box, :convex_hull, :ellipsoid, :multibox)")
end

"True when `region` fits a Lagrangian point cloud (needs `region_point_file`)."
_is_point_region(r::Symbol) = r in (:convex_hull, :ellipsoid, :multibox)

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

# ── staggered zoom-level planning (bounded-memory nesting) ───────────────────

"""
    region_bbox_dims(spec) -> NTuple{3,Int}

Finest-level cell dimensions of `spec`'s zoom region, per axis. For a point-file
region (`:convex_hull`/…) this is the Lagrangian cloud's bounding box (box fractions)
× 2^levelmax; for `:box` it is `2·ref_extent · 2^levelmax`. Sizes the staggered
padding and [`zoom_plan`](@ref). (Bounding box ignores periodic wrap — split a
wrapped region before tracing.)
"""
function region_bbox_dims(spec::MusicSpec)
    nmax = 1 << spec.levelmax
    if _is_point_region(spec.region)
        isempty(spec.region_point_file) && error("region $(spec.region) needs region_point_file")
        lo = fill(Inf, 3); hi = fill(-Inf, 3)
        for ln in eachline(spec.region_point_file)
            s = strip(ln); (isempty(s) || startswith(s, '#')) && continue
            v = parse.(Float64, split(s))
            for a in 1:3
                lo[a] = min(lo[a], v[a]); hi[a] = max(hi[a], v[a])
            end
        end
        ext = hi .- lo
        return ntuple(a -> max(1, ceil(Int, ext[a] * nmax)), 3)
    else
        return ntuple(a -> max(1, ceil(Int, 2 * spec.ref_extent[a] * nmax)), 3)
    end
end

"""
    staggered_padding(dims_finest; growth=1.5) -> Int

The single MUSIC `padding` (cells) making every parent/child linear-size ratio land
in `[growth, 2]` for a finest region of `dims_finest` cells/axis. The per-axis ratio
is `1 + 4·padding/N`, so the largest-N (tightest) axis sets the floor:
`padding = ⌈(growth-1)/4 · max(dims)⌉`. Ratios only rise (toward 2) at coarser levels,
so this bounds the whole ladder — every parent is ≥ `growth×` yet ≤ `2×` its child, so
no level holds more cells than its finer child. Warns if the region is so elongated
that ≤2× can't also hold on the smallest axis.
"""
function staggered_padding(dims_finest; growth::Real = 1.5)
    1 < growth <= 2 || error("growth must be in (1, 2] (got $growth)")
    nmax = maximum(dims_finest); nmin = minimum(dims_finest)
    pad = max(1, ceil(Int, (growth - 1) / 4 * nmax))
    if pad > nmin ÷ 4
        @warn "staggered_padding: elongated region (dims=$dims_finest): padding=$pad > N_min/4=$(nmin ÷ 4); the smallest axis' finest parent may exceed 2× (more cells than its child)."
    end
    return pad
end

"Effective per-level padding for `spec`: auto from `growth_factor` when >1, else `padding`."
effective_padding(spec::MusicSpec) =
    spec.growth_factor > 1 ? staggered_padding(region_bbox_dims(spec); growth = spec.growth_factor) :
                             spec.padding

"""
    zoom_plan(spec; io=stdout) -> Vector{NamedTuple}

Preview the staggered zoom ladder WITHOUT running MUSIC. For each level from
`levelmax` down to `levelmin`: region cell-dims (`⌈child/2⌉ + 2·padding` per axis),
Mcells, and the parent/child linear ratio (`≤ 2` ⇒ the parent holds no more cells than
its child). A ratio `> 2` is flagged. Returns the per-level data.
"""
function zoom_plan(spec::MusicSpec; io::IO = stdout)
    pad = effective_padding(spec)
    # MUSIC pads the FINEST level too (region = hull_bbox + ~2·padding), then each
    # coarser zoom level ≈ ⌈child/2⌉ + 2·padding, until levelmin = the full base box.
    # (Approximate: MUSIC additionally aligns/blocks + adds `overlap`, so on-disk dims
    #  run a bit larger — this is a planning preview, not a bit-exact predictor.)
    nbase = 1 << spec.levelmin
    perlevel = Dict{Int,Vector{Int}}(spec.levelmax => [x + 2*pad for x in region_bbox_dims(spec)])
    for l in (spec.levelmax-1):-1:(spec.levelmin+1)
        perlevel[l] = [cld(x, 2) + 2*pad for x in perlevel[l+1]]
    end
    perlevel[spec.levelmin] = fill(nbase, 3)     # base level spans the whole box
    hdr = spec.growth_factor > 1 ? " (auto padding, growth≥$(spec.growth_factor))" : ""
    println(io, "zoom_plan (approx): box=$(spec.boxlength) Mpc/h  levels $(spec.levelmin)–$(spec.levelmax)  padding=$pad$hdr")
    println(io, "  ", rpad("level", 6), rpad("dims (cells)", 20), lpad("Mcells", 10), lpad("ratio→child", 13))
    rows = NamedTuple[]
    for l in spec.levelmax:-1:spec.levelmin
        dl = perlevel[l]; nc = prod(float.(dl))
        ratio = l == spec.levelmax ? NaN : maximum((2 .* dl) ./ perlevel[l+1])
        # the base level (levelmin) is the full box by design — only the nested zoom
        # levels are held to the ≤2× / bounded-memory rule.
        flag = (l > spec.levelmin && !isnan(ratio) && ratio > 2 + 1e-6) ? "  <-- >2x (more cells than child!)" : ""
        note = l == spec.levelmin ? "  (full base box)" : ""
        println(io, "  ", rpad(string(l), 6), rpad(join(dl, "x"), 20),
                lpad(string(round(nc/1e6, digits=3)), 10),
                lpad(isnan(ratio) ? "-" : string(round(ratio, digits=3)), 13), flag, note)
        push!(rows, (; level = l, dims = Tuple(dl), ncells = nc, ratio))
    end
    return rows
end

"""
    write_config(spec::MusicSpec, path::AbstractString; filename=spec.filename, numthreads=nothing)

Write a MUSIC `.conf` for `spec` to `path`. `filename` overrides the output name
(useful to point it at an absolute location). `numthreads`, if given, is emitted as
`[execution] NumThreads` — MUSIC's actual OpenMP thread control (it ignores
`OMP_NUM_THREADS`, defaulting to all hardware threads). Returns `path`.
"""
function write_config(spec::MusicSpec, path::AbstractString; filename::AbstractString = spec.filename,
                      numthreads::Union{Nothing,Integer} = nothing)
    iszoom = spec.levelmax > spec.levelmin
    fmt = _output_format(spec.format)
    open(path, "w") do io
        if numthreads !== nothing
            println(io, "[execution]")
            println(io, "NumThreads   = ", numthreads)
            println(io)
        end
        println(io, "[setup]")
        println(io, "boxlength    = ", spec.boxlength)
        println(io, "zstart       = ", spec.zstart)
        println(io, "levelmin     = ", spec.levelmin)
        println(io, "levelmin_TF  = ", spec.levelmin_TF)
        println(io, "levelmax     = ", spec.levelmax)
        # padding/overlap are read unconditionally by some plugins (e.g. grafic2),
        # so always emit them; the zoom region is only meaningful when refining.
        # `growth_factor` (if set) auto-solves padding for a bounded-memory stagger.
        println(io, "padding      = ", effective_padding(spec))
        println(io, "overlap      = ", spec.overlap)
        if iszoom
            if _is_point_region(spec.region)
                isempty(spec.region_point_file) &&
                    error("region $(spec.region) needs region_point_file")
                println(io, "region       = ", _region_name(spec.region))
                println(io, "region_point_file = ", abspath(spec.region_point_file))
                if spec.region_point_shift !== nothing
                    println(io, "region_point_shift = ", join(spec.region_point_shift, ", "))
                    println(io, "region_point_levelmin = ", spec.region_point_levelmin)
                end
                # multibox sizes its finest box at this level
                spec.region === :multibox && println(io, "region_point_level = ", spec.levelmax)
            else
                spec.region !== :box && println(io, "region       = ", _region_name(spec.region))
                println(io, "ref_center   = ", join(spec.ref_center, ", "))
                println(io, "ref_extent   = ", join(spec.ref_extent, ", "))
            end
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
        println(io, "Tcmb         = ", spec.Tcmb)
        # radiation-aware growth/back-scaling: music20 drops Ω_r unless told otherwise
        println(io, "ZeroRadiation = ", spec.zero_radiation ? "yes" : "no")
        spec.ztarget != 0.0 && println(io, "ztarget      = ", spec.ztarget)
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

# ── OpenMP threading (MUSIC's FFT/convolution + CLASS parallelise via OpenMP) ─

"""
    default_threads() -> Int

Default OpenMP thread count for MUSIC: **half the machine's logical cores** (min 1).
MUSIC's convolutions/FFTs are memory-bandwidth bound and stop scaling well past a
moderate thread count, so half-cores is a good throughput/oversubscription tradeoff
(and leaves headroom when MUSIC shares a session with other codes).
"""
default_threads() = max(1, Sys.CPU_THREADS ÷ 2)

"""
    set_threads!(n) -> Int

Set the OpenMP thread count MUSIC uses, both via `ENV["OMP_NUM_THREADS"]` (read by
libgomp/FFTW at first use) and — best effort — the live `omp_set_num_threads` runtime
call (so it also takes on a *second* in-process run, after libgomp cached the env).
Returns the applied count.
"""
function set_threads!(n::Integer)
    n = max(1, Int(n))
    ENV["OMP_NUM_THREADS"] = string(n)
    for lib in ("libgomp.so.1", "libomp.dylib", "libomp.so")
        h = Libdl.dlopen(lib; throw_error = false)
        h === nothing && continue
        fp = Libdl.dlsym(h, :omp_set_num_threads; throw_error = false)
        fp === nothing && continue
        ccall(fp, Cvoid, (Cint,), n)
        break
    end
    return n
end

"""
    generate(spec::MusicSpec; workdir=mktempdir(), check=true, threads=default_threads()) -> NamedTuple

Generate the initial conditions for `spec`: set the OpenMP thread count
(`threads`, default [`default_threads`](@ref) = half the cores), write a MUSIC config
into `workdir`, run [`music_generate`](@ref) in-process (CWD = `workdir`, so all MUSIC
products land there), and return `(; rc, dir, output, format, config, threads)` where
`output` is the absolute path of the IC the target code reads (a directory for
`:enzo`, a file or directory for the others). With `check=true`, a non-zero MUSIC
return raises with [`last_error`](@ref).
"""
function generate(spec::MusicSpec; workdir::AbstractString = mktempdir(), check::Bool = true,
                  threads::Integer = default_threads())
    mkpath(workdir)
    nt = set_threads!(threads)                       # OMP_NUM_THREADS (CLASS/FFTW) + runtime
    conf = joinpath(workdir, "music.conf")
    out  = joinpath(workdir, spec.filename)
    # [execution] NumThreads is MUSIC's own thread control (it ignores OMP_NUM_THREADS)
    write_config(spec, conf; filename = out, numthreads = nt)
    rc = cd(workdir) do
        music_generate(conf)
    end
    if check && rc != 0
        error("MUSIC failed (rc=$rc) for format $(spec.format): ", last_error())
    end
    return (; rc, dir = workdir, output = out, format = spec.format, config = conf, threads = nt)
end
