# Music.jl

Julia bindings to **MUSIC** (Oliver Hahn's cosmological initial-conditions
generator, the [`music20`](https://bitbucket.org/ohahn/music/src/music20/) branch),
in the same library style as the other codes in the EnzoNG.jl unified multi-code
framework (Enzo / RAMSES / Arepo over `CodeBridge`).

MUSIC is wrapped as a **C-ABI shared library** (`libmusic_capi.dylib`, built from a
thin `extern "C"` shim added to the MUSIC tree) and driven in-process from Julia via
`CodeBridge`'s `@xcall`. This lets a single typed `MusicSpec` "problem setup"
generate cosmological (zoom-in) initial conditions for **all three** target codes —
Enzo (`CosmologySimulation` files), RAMSES (GRAFIC2 + namelist), and Arepo
(Gadget/Arepo HDF5) — from one Julia call.

```
lib/MusicLib/            the Julia wrapper package (mirrors ArepoLib / RamsesLib)
  src/MusicLib.jl        CodeBridge Bridge(:music) + @xcall surface + serve()
  src/ic.jl              MusicSpec + write_config + generate (the IC problem setup)
  deps/build.jl          best-effort native build (runs music/deps/build_music_darwin.sh)
  test/runtests.jl       config-writer + in-process generation (Enzo/RAMSES/Arepo)
```

## Build

From a sibling [`music`](https://bitbucket.org/ohahn/music) checkout
(`/Users/tabel/Projects/music`, `music20` branch, with the C-ABI shim):

```sh
bash music/deps/build_music_darwin.sh        # → music/build/libmusic_capi.dylib
```

The build disables CLASS (network FetchContent) and PANPHASIA (Fortran); the
built-in Eisenstein&Hu transfer function and MUSIC RNG cover cosmological zoom ICs.
Set `ENV["MUSIC_LIB"]` to point at a prebuilt library.

## Use

```julia
using MusicLib

# unigrid 32^3 Enzo IC at z=50
spec = MusicSpec(boxlength = 20.0, zstart = 50.0, levelmin = 5, levelmax = 5,
                 format = :enzo, filename = "ic_enzo")
r = generate(spec)                 # runs MUSIC in-process; r.output is the IC dir

# a RAMSES zoom-in (levelmax > levelmin) — GRAFIC2 + ramses.nml
zspec = MusicSpec(boxlength = 100.0, levelmin = 7, levelmax = 9,
                  ref_center = (0.5,0.5,0.5), ref_extent = (0.1,0.1,0.1),
                  format = :ramses)
generate(zspec)

# Arepo / Gadget HDF5
generate(MusicSpec(boxlength = 20.0, levelmin = 6, format = :arepo,
                   filename = "ics.hdf5"))
```
