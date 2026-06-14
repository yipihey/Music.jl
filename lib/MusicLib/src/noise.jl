# MUSIC direct white-noise files. The `random_music_wnoise_generator`
# constructor reads a Fortran-record style stream:
#
#   record 1: UInt32 nx, UInt32 ny, UInt32 nz, Int32 seed
#   records 2..nz+1: one x-y slab of Float32 or Float64 values
#
# A config line `seed[level] = /path/to/file` selects this path. MUSIC's
# `grafic_sign` flag controls whether the reader flips the sign; we write the
# native MUSIC convention here and let configs decide if they need GRAFIC sign.

"""
    write_music_noise(path, field; seed=0, precision=Float64) -> path

Write a MUSIC-readable white-noise file from a 3-D Julia array. `field[i,j,k]`
is written as MUSIC coordinate `(x=i-1, y=j-1, z=k-1)`. `precision` may be
`Float64` (default) or `Float32`; the reader auto-detects either.
"""
function write_music_noise(path::AbstractString, field::AbstractArray{<:Real,3};
                           seed::Integer = 0, precision::Type{T} = Float64) where {T<:AbstractFloat}
    precision === Float32 || precision === Float64 ||
        error("write_music_noise: precision must be Float32 or Float64")
    nx, ny, nz = size(field)
    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        _write_record(io) do buf
            write(buf, UInt32(nx)); write(buf, UInt32(ny)); write(buf, UInt32(nz))
            write(buf, Int32(seed))
        end
        slab = Vector{T}(undef, nx * ny)
        for k in 1:nz
            q = 0
            @inbounds for j in 1:ny, i in 1:nx
                slab[q += 1] = T(field[i, j, k])
            end
            _write_record(io) do buf
                write(buf, slab)
            end
        end
    end
    return path
end

"""
    read_music_noise(path) -> (; field, seed, precision)

Read a MUSIC direct white-noise file written by [`write_music_noise`](@ref).
This is intended as a round-trip test helper and as a lightweight inspection
tool; MUSIC itself remains the source of truth for how the file is consumed.
"""
function read_music_noise(path::AbstractString)
    open(path, "r") do io
        header = _read_record(io)
        length(header) == 16 || error("read_music_noise: bad header record size $(length(header))")
        nx = Int(reinterpret(UInt32, header[1:4])[1])
        ny = Int(reinterpret(UInt32, header[5:8])[1])
        nz = Int(reinterpret(UInt32, header[9:12])[1])
        seed = Int(reinterpret(Int32, header[13:16])[1])
        first = _read_record(io)
        T = length(first) == nx * ny * sizeof(Float32) ? Float32 :
            length(first) == nx * ny * sizeof(Float64) ? Float64 :
            error("read_music_noise: bad slab record size $(length(first)) for $(nx)x$(ny)")
        field = Array{Float64,3}(undef, nx, ny, nz)
        _decode_slab!(field, first, T, 1)
        for k in 2:nz
            _decode_slab!(field, _read_record(io), T, k)
        end
        return (field = field, seed = seed, precision = T)
    end
end

"The Angulo-Pontzen phase mirror for a real-space white-noise realization."
mirror_noise(field::AbstractArray{<:Real,3}) = -field

function _write_record(f, io)
    buf = IOBuffer()
    f(buf)
    data = take!(buf)
    n = Int32(length(data))
    write(io, n)
    write(io, data)
    write(io, n)
    return nothing
end

function _read_record(io)
    n = read(io, Int32)
    n >= 0 || error("read_music_noise: negative record length $n")
    data = read(io, Int(n))
    n2 = read(io, Int32)
    n == n2 || error("read_music_noise: mismatched record markers $n != $n2")
    return data
end

function _decode_slab!(field, bytes::Vector{UInt8}, ::Type{T}, k::Integer) where {T}
    nx, ny, _ = size(field)
    length(bytes) == nx * ny * sizeof(T) ||
        error("read_music_noise: bad slab size $(length(bytes))")
    vals = reinterpret(T, bytes)
    q = 0
    @inbounds for j in 1:ny, i in 1:nx
        field[i, j, k] = Float64(vals[q += 1])
    end
    return field
end
