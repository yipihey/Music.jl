# MusicLib tests. The config-writer tests are pure Julia (always run); the
# generation tests need the built libmusic_capi (gated on MusicLib.available()).
# Run:  <julia> --project=test test/runtests.jl

using MusicLib, Test
const ML = MusicLib

@testset "MusicLib" begin

    # ── config writer (no library needed) ───────────────────────────────────
    @testset "write_config" begin
        spec = MusicSpec(boxlength = 20.0, zstart = 50.0, levelmin = 5, levelmax = 5,
                         format = :enzo, filename = "ic_enzo")
        p = tempname() * ".conf"
        ML.write_config(spec, p)
        s = read(p, String)
        @test occursin("[setup]", s)
        @test occursin("boxlength    = 20.0", s)
        @test occursin("levelmin     = 5", s)
        @test occursin("format       = enzo", s)
        @test occursin("seed[5]", s)
        @test !occursin("ref_center", s)              # unigrid: no zoom region
        rm(p; force = true)

        # zoom-in + RAMSES grafic2 → namelist + ref region present
        zspec = MusicSpec(boxlength = 100.0, levelmin = 7, levelmax = 9,
                          ref_center = (0.5, 0.5, 0.5), ref_extent = (0.1, 0.1, 0.1),
                          format = :ramses, filename = "ics_ramses")
        ML.write_config(zspec, p)
        s = read(p, String)
        @test occursin("format       = grafic2", s)
        @test occursin("ramses_nml   = yes", s)
        @test occursin("ref_center   = 0.5, 0.5, 0.5", s)
        @test occursin("ref_extent   = 0.1, 0.1, 0.1", s)
        @test occursin("seed[9]", s)                   # seeds span to levelmax
        rm(p; force = true)
    end

    @testset "format mapping" begin
        @test ML._output_format(:enzo) == "enzo"
        @test ML._output_format(:ramses) == "grafic2"
        @test ML._output_format(:grafic2) == "grafic2"
        @test ML._output_format(:arepo) == "arepo"
        @test ML._output_format(:gadget2) == "gadget2"
        @test_throws ErrorException ML._output_format(:bogus)
    end

    # ── live library: in-process generation (gated) ─────────────────────────
    if !ML.available()
        @info "libmusic_capi not found — skipping generation tests" lib = ML.libpath()
    else
        @testset "library handshake" begin
            @test ML.real_bytes() == 8            # DOUBLE build
            @test ML.check_precision() == 8
            @test !isempty(ML.version())
        end

        @testset "generate Enzo unigrid IC (in-process)" begin
            spec = MusicSpec(boxlength = 20.0, zstart = 50.0, levelmin = 5, levelmax = 5,
                             format = :enzo, filename = "ic_enzo")
            r = ML.generate(spec; workdir = mktempdir())
            @test r.rc == 0
            @test isdir(r.output)
            for f in ("ParticleDisplacements_x", "ParticleDisplacements_y", "ParticleDisplacements_z",
                      "ParticleVelocities_x", "ParticleVelocities_y", "ParticleVelocities_z",
                      "RefinementMask", "parameter_file.txt")
                @test isfile(joinpath(r.output, f))
            end
            # displacement files are the expected size: 32^3 doubles + Fortran record markers
            @test filesize(joinpath(r.output, "ParticleDisplacements_x")) > 32^3 * 8
        end

        @testset "generate RAMSES grafic2 IC (in-process)" begin
            spec = MusicSpec(boxlength = 20.0, zstart = 50.0, levelmin = 5, levelmax = 5,
                             format = :ramses, filename = "ics_ramses")
            r = ML.generate(spec; workdir = mktempdir())
            @test r.rc == 0
            @test isdir(r.output)
            @test isfile(joinpath(r.output, "ramses.nml"))          # RAMSES startup namelist
            # GRAFIC2 writes ic_deltab / ic_velc[xyz] / ic_poscx... planes under level_NNN/
            leveldir = joinpath(r.output, "level_$(lpad(spec.levelmin, 3, '0'))")
            @test isdir(leveldir)
            grafics = filter(f -> startswith(f, "ic_"), readdir(leveldir))
            @test "ic_deltab" in grafics
            @test "ic_velcx" in grafics
        end

        @testset "generate Arepo HDF5 IC (in-process)" begin
            spec = MusicSpec(boxlength = 20.0, zstart = 50.0, levelmin = 5, levelmax = 5,
                             format = :arepo, filename = "ics_arepo.hdf5")
            r = ML.generate(spec; workdir = mktempdir())
            @test r.rc == 0
            @test isfile(r.output)                     # Gadget/Arepo HDF5 snapshot
            @test filesize(r.output) > 0
        end
    end
end
