# Music.jl

Julia bindings to **MUSIC** (Oliver Hahn's cosmological initial-conditions
generator — **MUSIC2**, [cosmo-sims/MUSIC2](https://github.com/cosmo-sims/MUSIC2), via the
`music2` branch of [yipihey/music](https://github.com/yipihey/music) which adds the C-ABI shim),
in the same library style as the other codes in the EnzoNG.jl unified multi-code
framework (Enzo / RAMSES / Arepo over `CodeBridge`).

MUSIC is wrapped as a **C-ABI shared library** (`libmusic_capi.{so,dylib}`, built from a
thin `extern "C"` shim added to the MUSIC tree) and driven in-process from Julia via
`CodeBridge`'s `@xcall`. This lets a single typed `MusicSpec` "problem setup"
generate cosmological (zoom-in) initial conditions for **all three** target codes —
Enzo (`CosmologySimulation` files), RAMSES (GRAFIC2 + namelist), and Arepo
(Gadget/Arepo HDF5) — from one Julia call.

```
lib/MusicLib/            the Julia wrapper package (mirrors ArepoLib / RamsesLib)
  src/MusicLib.jl        CodeBridge Bridge(:music) + @xcall surface + serve()
  src/ic.jl              MusicSpec + write_config + generate (the IC problem setup)
  src/noise.jl           MUSIC white-noise file writer/reader + phase mirror
  deps/build.jl          best-effort native build (runs music/deps/build_music_darwin.sh)
  test/runtests.jl       config/noise round-trips + in-process generation gates
```

## Build

From a sibling `music` checkout (`~/Projects/music`, branch `music2` = MUSIC2 HEAD +
the C-ABI shim; upstream tracked as remote `upstream`):

```sh
bash music/deps/build_music_linux.sh         # → music/build/libmusic_capi.so  (CLASS + PANPHASIA)
bash music/deps/build_music_darwin.sh        # → music/build/libmusic_capi.dylib (no CLASS/PANPHASIA by default)
```

The Linux build enables CLASS (fetched once via CMake FetchContent) and PANPHASIA
(gfortran; `MUSIC_PANPHASIA=OFF` disables it) and writes `libmusic_capi.buildinfo`.
`MusicLib.features()` reports what the loaded library has (`["PANPHASIA","CLASS","HDF5"]`),
`MusicLib.build_info()` the build record. Set `ENV["MUSIC_LIB"]` to use a prebuilt library.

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

## PANPHASIA phases and MUSIC2 cosmology

```julia
using MusicLib

# EAGLE's published PANPHASIA phases — the same field any PANPHASIA-capable code makes
eagle = "[Panph1,L16,(31250,23438,39063),S12,CH1050187043,EAGLE_L0100_VOL1]"
spec = MusicSpec(; music_cosmology("Planck2018EE+BAO+SN")...,   # A_s-normalised, CLASS T(k)
                 boxlength = 100.0, zstart = 127.0, levelmin = 7,
                 rng = :panphasia, panphasia_descriptor = eagle, format = :ramses)
generate(spec)

# a fresh realization (checksum disabled)
panphasia_descriptor(level = 10, origin = (0, 0, 0), side = 1, name = "MY_BOX")
```

PANPHASIA phases are fixed by the descriptor, independent of resolution, zoom layout and
code — use them to reproduce published volumes or to share one realization across ICs
generators. Within MUSIC alone, the native `rng = :music` with a fixed seed is about as
resolution-consistent on large scales (both ≈0.99 on |k| ≤ 8 k_f between 64³ and 128³);
what PANPHASIA adds is that its phases are published and portable.

`music_cosmology(name; normalization = :A_s | σ₈)` returns MUSIC2's Planck-2018 sets as
explicit `MusicSpec` keywords (MUSIC2's own `ParameterSet` key is NOT used: main.cc and
the output plugins still read `Omega_m`/`H0`/… from the config directly). New
`MusicSpec` fields: `A_s`/`k_p` (A_s requires `transfer = "CLASS"`), `w_0`/`w_a`, `m_nu`,
`N_ur`, `YHe`, `rng`, `panphasia_descriptor`, `coarse_ngenic`, `grafic_sign`, and formats
`:swift`, `:gamer2` (+ `parfilename`), `:tipsy`, `:generic`, `:gadget2_2c`.

## Shared white-noise phases

MUSIC can be forced to consume a specific real-space white-noise realization by
using a file path in `seed[level]`. MusicLib exposes that path through
`MusicSpec.noise_files`, with helpers for fixed and paired IC campaigns:

```julia
using MusicLib

field = randn(32, 32, 32)
field .-= sum(field) / length(field)
field ./= sqrt(sum(abs2, field) / length(field))

write_music_noise("noise_005.bin", field; seed = 5)
write_music_noise("noise_005_mirror.bin", mirror_noise(field); seed = 5)

spec = MusicSpec(boxlength = 20.0, zstart = 50.0,
                 levelmin = 5, levelmax = 5,
                 format = :enzo, filename = "ic_fixed",
                 noise_files = Dict(5 => abspath("noise_005.bin")))
generate(spec)
```

`read_music_noise` is provided for round-trip inspection; the live test suite
also feeds a generated `32^3` noise file through MUSIC and verifies Enzo output.
