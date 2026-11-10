"""
    MusicLib

Low-level Julia bindings to MUSIC (Oliver Hahn's cosmological initial-conditions
generator — MUSIC2, github.com/cosmo-sims/MUSIC2, via the `music2` branch of the
yipihey/music fork that adds the C-ABI shim) through its C-ABI shared library
`libmusic_capi.{so,dylib}` (built from `music/src/music_capi.{hh,cc}` +
`music/deps/build_music_{linux,darwin}.sh`).

Structurally mirrors `ArepoLib` / `RamsesLib`: a `CodeBridge.Bridge` over one
`LazyLib` (path via `ENV["MUSIC_LIB"]` or a sibling `music/build` default), the
`@xcall` macro for the (single, file-driven) entry point, and a `serve()` worker
loop for the subprocess transport — so MUSIC slots into the EnzoNG.jl unified
multi-code framework exactly the way Enzo/RAMSES/Arepo do.

Unlike the solver codes, MUSIC is a **one-shot IC generator**, not a stepped
simulation: the bridge surface is essentially [`music_generate`](@ref), which runs
the full MUSIC pipeline on a config file in-process and lets the selected output
plugin write each target code's native IC files (`enzo`, `grafic2` for RAMSES,
`arepo`). The higher-level [`MusicSpec`](@ref) + [`generate`](@ref) capture a
cosmological (zoom-in) IC as a typed Julia value and write the MUSIC config for
you — this is the "problem setup" entry for cosmological ICs.

MUSIC links FFTW/GSL/HDF5/libomp but, unlike the MPI Enzo, hosts cleanly inside
the Julia process, so the default `:local` (in-process `ccall`) backend works;
the `:remote` worker is available for running several codes in one session.

Build the library with (from a sibling `music` checkout):

    bash music/deps/build_music_linux.sh         # → music/build/libmusic_capi.so (PANPHASIA+CLASS)
    bash music/deps/build_music_darwin.sh        # → music/build/libmusic_capi.dylib

or run `Pkg.build("MusicLib")`, which does this best-effort.
"""
module MusicLib

using Libdl
using CodeBridge
using CodeBridge: @xcall

export MusicSpec, generate, write_config, available, libpath,
       real_bytes, check_precision, last_error, version,
       write_music_noise, read_music_noise, mirror_noise,
       zoom_plan, region_bbox_dims, staggered_padding, effective_padding,
       default_threads, set_threads!,
       features, has_feature, build_info,
       music_cosmology, panphasia_descriptor, parse_panphasia_descriptor

# ── Runtime library location + lazy dlopen (CodeBridge.LazyLib) ───────────────

"Shared-library file name for this platform."
libname() = Sys.isapple() ? "libmusic_capi.dylib" : "libmusic_capi.so"

# ── the bridge declaration: one lib, one contract ────────────────────────────
const BRIDGE = CodeBridge.Bridge(:music, @__MODULE__;
    libs = Dict(:capi => CodeBridge.LazyLib(
        env = "MUSIC_LIB",
        # @__DIR__ = Music.jl/lib/MusicLib/src → up 4 → Projects/, then music/build/<lib>
        default = normpath(joinpath(@__DIR__, "..", "..", "..", "..", "music", "build", libname())),
        hint = "Build it with `bash music/deps/build_music_linux.sh` (or _darwin.sh), or set ENV[\"MUSIC_LIB\"].")),
    manifest_files = [joinpath(@__DIR__, "MusicLib.jl")],
    contract_seed = "music-bridge-contract-v1")

"Absolute path to the MUSIC C-ABI shared library (`ENV[\"MUSIC_LIB\"]` or sibling default)."
libpath() = CodeBridge.libpath(BRIDGE)

"True when the MUSIC shared library exists on disk."
available() = CodeBridge.available(BRIDGE)

# ── C-ABI surface (see music/src/music_capi.hh) ──────────────────────────────

"""
    music_generate(conffile::AbstractString) -> Int

Run the full MUSIC IC pipeline on the config file at `conffile`. The output
format/filename come from the config's `[output]` section. Returns 0 on success,
non-zero on failure (then [`last_error`](@ref) carries the message). This is the
one worker-marshallable entry (Cstring in, Cint out).
"""
music_generate(conffile::AbstractString) =
    @xcall(:music_generate, Cint, (Cstring,), conffile)

"""
    music_generate_in(conffile, workdir) -> Int

[`music_generate`](@ref) with the MUSIC process's working directory set to `workdir`
for the call (so MUSIC's scratch files land there, also under the `:remote` worker).
"""
music_generate_in(conffile::AbstractString, workdir::AbstractString) =
    @xcall(:music_generate_in, Cint, (Cstring, Cstring), conffile, abspath(workdir))

"True when the on-disk MUSIC library exports `sym` (feature-probe older builds)."
function _has_symbol(sym::Symbol)
    available() || return false
    h = Libdl.dlopen(libpath(); throw_error = false)
    h === nothing && return false
    return Libdl.dlsym(h, sym; throw_error = false) !== nothing
end

"Human-readable message for the most recent failed [`music_generate`](@ref) (local diagnostics)."
last_error() = unsafe_string(@xcall(:music_last_error, Cstring, ()))

"MUSIC code version string."
version() = unsafe_string(@xcall(:music_version, Cstring, ()))

"""
    real_bytes() -> Int

Bytes per MUSIC `real_t` (8 = double, the build default). The contract check
[`check_precision`](@ref) asserts this matches what the bindings assume.
"""
real_bytes() = Int(@xcall(:music_real_bytes, Cint, ()))

"""
    check_precision(; expect=8)

Assert the loaded MUSIC library's `real_t` size matches `expect` (default 8 =
double). Raises with a build hint on mismatch. Returns the measured byte count.
"""
function check_precision(; expect::Integer = 8)
    nb = real_bytes()
    nb == expect || error("MUSIC built with $(nb)-byte real_t; MusicLib assumes $expect. " *
                          "Rebuild with -DCODE_PRECISION=DOUBLE or set `expect`.")
    return nb
end

"""
    features() -> Vector{String}

Optional features compiled into the loaded MUSIC library, e.g. `["PANPHASIA","CLASS","HDF5"]`
(the C-ABI `music_features`, MUSIC2 shim ≥ 2.0b). A pre-2.0b library lacks the entry;
then this returns `String[]` (treat as "unknown / none"). Reads the on-disk library
directly, so it also works while the `:remote` worker transport is connected.
"""
function features()
    available() || return String[]
    _has_symbol(:music_features) || return String[]
    fp = Libdl.dlsym(Libdl.dlopen(libpath()), :music_features)
    s = unsafe_string(ccall(fp, Cstring, ()))
    return isempty(s) ? String[] : String.(split(s, ','))
end

"True when the loaded MUSIC library was compiled with `name` (e.g. `\"PANPHASIA\"`)."
has_feature(name) = uppercase(String(name)) in features()

"""
    build_info() -> Dict{String,String}

The `libmusic_capi.buildinfo` record written next to the library by
`deps/build_music_linux.sh` (source commit, PANPHASIA/CLASS switches, build time);
empty if absent. Put this in run provenance alongside the `MusicSpec`.
"""
function build_info()
    f = splitext(libpath())[1] * ".buildinfo"
    d = Dict{String,String}()
    isfile(f) || return d
    for ln in eachline(f)
        k, v = split(ln, '='; limit = 2) .|> strip
        d[String(k)] = String(v)
    end
    return d
end

include("ic.jl")
include("noise.jl")

# ── worker loop (subprocess transport, for multi-code sessions) ──────────────
"""
    serve(; cin=stdin, cout=stdout, shm=ARGS[1])

CodeBridge reference worker loop for the MUSIC bridge: spawn
`julia -e 'using MusicLib; MusicLib.serve()' <shm>` and drive it from a client via
`CodeBridge.connect_worker!`. MUSIC also runs fine in-process (`:local`); the
worker mainly matters when MUSIC shares a session with the solver codes.
"""
serve(; cin::IO = stdin, cout::IO = stdout, shm::AbstractString = ARGS[1]) =
    CodeBridge.serve(BRIDGE; cin = cin, cout = cout, shm = shm)

end # module
