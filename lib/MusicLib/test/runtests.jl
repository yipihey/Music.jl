# MusicLib tests. The config-writer tests are pure Julia (always run); the
# generation tests need the built libmusic_capi (gated on MusicLib.available()).
# Run:  <julia> --project=test test/runtests.jl

using MusicLib, Test
const ML = MusicLib

# Fourier modes with every |k_i| ≤ kmax (in units of k_f), via a direct DFT on the
# low modes only — keeps the test free of an FFTW dependency (grids here are ≤ 64³).
function fft_lowk(a::AbstractArray{<:Real,3}, kmax::Integer)
    n = size(a, 1)
    ks = -kmax:kmax
    E = [cis(-2π * k * (i - 1) / n) for k in ks, i in 1:n]   # (2kmax+1) × n
    # separable DFT: contract each axis in turn
    t1 = reshape(E * reshape(a, n, n * n), length(ks), n, n)
    t2 = permutedims(t1, (2, 1, 3))
    t2 = reshape(E * reshape(t2, n, :), length(ks), length(ks), n)
    t3 = permutedims(t2, (3, 2, 1))
    t3 = reshape(E * reshape(t3, n, :), length(ks), length(ks), length(ks))
    F = permutedims(t3, (2, 3, 1)) ./ n^3              # (kz,kx,ky) → (kx,ky,kz)
    F[kmax+1, kmax+1, kmax+1] = 0                       # drop the mean
    return F
end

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

    @testset "MUSIC white-noise files" begin
        field = reshape(Float64.(1:24), 2, 3, 4) ./ 10
        p = tempname() * ".bin"
        ML.write_music_noise(p, field; seed = 7)
        r = ML.read_music_noise(p)
        @test r.seed == 7
        @test r.precision === Float64
        @test r.field == field
        rm(p; force = true)

        ML.write_music_noise(p, field; seed = 8, precision = Float32)
        r32 = ML.read_music_noise(p)
        @test r32.seed == 8
        @test r32.precision === Float32
        @test r32.field ≈ field rtol = 1e-6
        @test ML.mirror_noise(field) == -field
        rm(p; force = true)

        spec = MusicSpec(boxlength = 20.0, levelmin = 5, noise_files = Dict(5 => "/tmp/wn.bin"))
        ML.write_config(spec, p)
        @test occursin("seed[5]      = /tmp/wn.bin", read(p, String))
        rm(p; force = true)

        # :ka_poisson never existed as a MUSIC plugin → rejected up front
        @test_throws ErrorException ML.write_config(
            MusicSpec(boxlength = 20.0, levelmin = 5, poisson_solver = :ka_poisson), p)
    end

    @testset "MUSIC2 config: RNG, cosmology, formats" begin
        p = tempname() * ".conf"
        d = "[Panph1,L16,(31250,23438,39063),S12,CH1050187043,EAGLE_L0100_VOL1]"
        ML.write_config(MusicSpec(boxlength = 100.0, levelmin = 6, rng = :panphasia,
                                  panphasia_descriptor = d), p)
        s = read(p, String)
        @test occursin("generator    = PANPHASIA", s)
        @test occursin("descriptor   = $d", s)
        @test !occursin("seed[", s)                    # PANPHASIA ignores per-level seeds
        # explicit n_s (MUSIC2 name) + nspec (constraints.cc) + CPL DE
        @test occursin("n_s          = 0.9667", s) && occursin("nspec        = 0.9667", s)
        @test occursin("w_0          = -1.0", s)
        @test !occursin("m_nu1", s) && !occursin("A_s", s)   # MUSIC2 defaults untouched

        pd = ML.parse_panphasia_descriptor(d)
        @test pd.level == 16 && pd.origin == (31250, 23438, 39063) && pd.side == 12
        @test pd.check == 1050187043 && pd.name == "EAGLE_L0100_VOL1"
        nd = panphasia_descriptor(level = 10, origin = (1, 2, 3), side = 3, name = "VESPA_TEST")
        @test nd == "[Panph1,L10,(1,2,3),S3,CH-999,VESPA_TEST]"
        @test ML.parse_panphasia_descriptor(nd).check == -999
        @test_throws ErrorException ML.parse_panphasia_descriptor("[Panph1,L10,S3]")
        @test_throws ErrorException panphasia_descriptor(level = 2, origin = (4, 0, 0), name = "x")

        # invalid combinations are caught before MUSIC sees them
        bad(; kw...) = @test_throws ErrorException ML.write_config(
            MusicSpec(; boxlength = 100.0, levelmin = 6, kw...), p)
        bad(rng = :panphasia)                                         # no descriptor
        bad(rng = :panphasia, panphasia_descriptor = d, noise_files = Dict(6 => "/x"))
        bad(rng = :panphasia, panphasia_descriptor = d, coarse_ngenic = true)
        bad(rng = :bogus)
        bad(sigma_8 = nothing)                                        # no normalisation
        bad(A_s = 2.1e-9)                                             # both σ8 and A_s
        bad(sigma_8 = nothing, A_s = 2.1e-9)                          # A_s w/o CLASS

        # music_cosmology: explicit Planck-2018 values, A_s ⇒ CLASS
        c = music_cosmology("Planck2018EE+BAO")
        @test c.sigma_8 === nothing && c.A_s == 2.1073e-9 && c.transfer == "CLASS"
        @test c.Omega_m + c.Omega_L ≈ 1 && c.H0 ≈ 67.702
        ML.write_config(MusicSpec(; c..., boxlength = 100.0, levelmin = 6), p)
        s = read(p, String)
        @test occursin("A_s          = 2.1073e-9", s) && !occursin("sigma_8", s)
        @test occursin("m_nu1        = 0.06", s) && occursin("N_ur         = 2.046", s)
        @test !occursin("ParameterSet", s)            # always explicit values (see ic.jl)
        c8 = music_cosmology("Planck2018EE"; normalization = 0.811)
        @test c8.sigma_8 == 0.811 && c8.A_s === nothing && c8.transfer == "eisenstein"
        @test_throws ErrorException music_cosmology("WMAP7")

        ML.write_config(MusicSpec(boxlength = 20.0, levelmin = 5, format = :gamer2,
                                  filename = "UM_IC"), p)
        s = read(p, String)
        @test occursin("format       = gamer2", s) && occursin("parfilename  = PAR_IC", s)
        rm(p; force = true)
    end

    @testset "format mapping" begin
        @test ML._output_format(:enzo) == "enzo"
        @test ML._output_format(:ramses) == "grafic2"
        @test ML._output_format(:grafic2) == "grafic2"
        @test ML._output_format(:arepo) == "arepo"
        @test ML._output_format(:gadget2) == "gadget2"
        for f in (:swift, :tipsy, :gamer2, :generic, :gadget2_2c)
            @test ML._output_format(f) == String(f)
        end
        @test_throws ErrorException ML._output_format(:bogus)
        @test ML._poisson_solver(:auto) == ""
        @test ML._poisson_solver(:multigrid) == "mg_poisson"
        @test ML._poisson_solver(:fft) == "fft_poisson"
        @test_throws ErrorException ML._poisson_solver(:ka_poisson)
        @test_throws ErrorException ML._poisson_solver(:bogus)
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

        @testset "scratch files land in workdir (music_generate_in)" begin
            @test ML._has_symbol(:music_generate_in)
            here = pwd(); before = Set(readdir(here))
            wd = mktempdir()
            r = ML.generate(MusicSpec(boxlength = 20.0, levelmin = 5, format = :enzo,
                                      filename = "ic_cwd"); workdir = wd)
            @test r.rc == 0
            @test pwd() == here                                   # CWD restored
            @test Set(readdir(here)) == before                    # nothing leaked into CWD
            @test any(startswith("wnoise_"), readdir(wd))         # …it went to workdir
        end

        @testset "MUSIC2 features + build info" begin
            fs = ML.features()
            @info "MUSIC library features" fs ML.build_info()
            @test "CLASS" in fs
            @test ML.has_feature(:panphasia) == ("PANPHASIA" in fs)
        end

        if ML.has_feature("PANPHASIA")
            # GRAFIC2 δ reader (no HDF5 dep): header record, then n3 planes of n1·n2 Float32
            function read_grafic(path)
                open(path) do io
                    h = read(io, Int32); n = (read(io, Int32), read(io, Int32), read(io, Int32))
                    skip(io, h - 12 + 4)
                    a = Array{Float32}(undef, n...)
                    for k in 1:n[3]
                        read(io, Int32); read!(io, view(a, :, :, k)); read(io, Int32)
                    end
                    a
                end
            end
            desc = "[Panph1,L16,(31250,23438,39063),S12,CH1050187043,EAGLE_L0100_VOL1]"
            pgen(lev) = ML.generate(MusicSpec(boxlength = 100.0, zstart = 50.0,
                                              levelmin = lev, levelmax = lev, rng = :panphasia,
                                              panphasia_descriptor = desc, format = :ramses,
                                              filename = "ics_pan"); workdir = mktempdir())
            δ(r, lev) = Float64.(read_grafic(joinpath(r.output, "level_$(lpad(lev, 3, '0'))", "ic_deltab")))

            @testset "PANPHASIA: deterministic from the descriptor" begin
                a, b = pgen(5), pgen(5)
                @test a.rc == 0 && b.rc == 0
                @test occursin("PANPHASIA", read(a.config, String))
                @test δ(a, 5) == δ(b, 5)                 # bit-identical regeneration
            end

            @testset "PANPHASIA: resolution-independent phases (32³ vs 64³)" begin
                d5, d6 = δ(pgen(5), 5), δ(pgen(6), 6)
                # cross-correlate the shared low-k modes (|k| ≤ 6 k_f)
                F5 = fft_lowk(d5, 6); F6 = fft_lowk(d6, 6)
                c = real(sum(F5 .* conj.(F6))) / sqrt(sum(abs2, F5) * sum(abs2, F6))
                @info "PANPHASIA low-k phase consistency 32³↔64³" c
                @test c > 0.95
            end
        else
            @warn "MUSIC library built without PANPHASIA — skipping PANPHASIA generation tests"
        end

        @testset "A_s normalisation via CLASS (music_cosmology)" begin
            spec = MusicSpec(; music_cosmology("Planck2018EE+BAO+SN")..., boxlength = 50.0,
                             zstart = 50.0, levelmin = 5, format = :enzo, filename = "ic_as")
            r = ML.generate(spec; workdir = mktempdir())
            @test r.rc == 0
            @test isfile(joinpath(r.output, "ParticleDisplacements_x"))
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

        @testset "generate Enzo IC from explicit noise file" begin
            workdir = mktempdir()
            nx = 32
            field = Array{Float64}(undef, nx, nx, nx)
            @inbounds for k in 1:nx, j in 1:nx, i in 1:nx
                field[i, j, k] = sin(0.17 * i + 0.23 * j + 0.31 * k) +
                                 cos(0.11 * i - 0.19 * j + 0.07 * k)
            end
            field .-= sum(field) / length(field)
            field ./= sqrt(sum(abs2, field) / length(field))
            noise = joinpath(workdir, "noise_005.bin")
            ML.write_music_noise(noise, field; seed = 5)
            spec = MusicSpec(boxlength = 20.0, zstart = 50.0, levelmin = 5, levelmax = 5,
                             format = :enzo, filename = "ic_noise",
                             noise_files = Dict(5 => noise))
            r = ML.generate(spec; workdir)
            @test r.rc == 0
            @test occursin("seed[5]      = $noise", read(r.config, String))
            @test isfile(joinpath(r.output, "ParticleDisplacements_x"))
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
