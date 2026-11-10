# Best-effort native build for MusicLib: runs the MUSIC C-ABI build script on a
# sibling `music` checkout. Mirrors ArepoLib/deps/build.jl — never hard-fails the
# whole Pkg.build (so the package installs even without the checkout / a Mac
# toolchain); MusicLib.available() gates every live call at runtime.

const MUSICLIB_SRC = @__DIR__
# Music.jl/lib/MusicLib/deps → up 4 → Projects/, then music/
const MUSIC = normpath(joinpath(MUSICLIB_SRC, "..", "..", "..", "..", "music"))
const SCRIPT = joinpath(MUSIC, "deps", Sys.isapple() ? "build_music_darwin.sh" : "build_music_linux.sh")
const LIB = joinpath(MUSIC, "build", Sys.isapple() ? "libmusic_capi.dylib" : "libmusic_capi.so")

if haskey(ENV, "MUSIC_LIB")
    @info "MusicLib: MUSIC_LIB is set, skipping native build" lib = ENV["MUSIC_LIB"]
elseif !isfile(SCRIPT)
    @warn "MusicLib: no MUSIC checkout / build script found; skipping native build. " *
          "Clone https://github.com/yipihey/music (branch music2 = MUSIC2 + C-ABI shim) to $MUSIC, or set ENV[\"MUSIC_LIB\"]." script = SCRIPT
elseif !(Sys.isapple() || Sys.islinux())
    @warn "MusicLib: no MUSIC build script for this platform; build libmusic_capi manually." script = SCRIPT
else
    try
        run(`bash $SCRIPT $MUSIC`)
        isfile(LIB) || error("build script ran but $LIB is missing")
        @info "MusicLib: built MUSIC C-ABI library" lib = LIB
    catch err
        @warn "MusicLib: native MUSIC build failed; set ENV[\"MUSIC_LIB\"] to a prebuilt library." exception = err
    end
end
