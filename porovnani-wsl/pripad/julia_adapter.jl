module BBKernelBenchmark

using Base.Threads: @threads, nthreads
using DelimitedFiles: readdlm, writedlm
import LinearAlgebra
using LinearAlgebra: norm
using Printf: @printf

const source = joinpath(@__DIR__, "kaipartmann-Peridynamics.jl-0a75abf", "src")
const precedent = @__DIR__

function undecorated(node)
    while node isa Expr && node.head == :macrocall
        node = last(node.args)
    end
    return node
end

function inline_or_bare(node)
    while node isa Expr && node.head == :macrocall
        first(node.args) == Symbol("@inline") && return node
        node = last(node.args)
    end
    return node
end

function declaration_name(node)
    node = undecorated(node)
    node isa Expr || return nothing
    if node.head == :struct
        sig = node.args[2]
    elseif node.head in (:function, :(=))
        sig = node.args[1]
    else
        return nothing
    end
    while sig isa Expr && sig.head in (:call, :where, :curly, :(::), :(<:))
        sig = first(sig.args)
    end
    return sig isa Symbol ? sig : nothing
end

function source_nodes(file)
    path = joinpath(source, file)
    return Meta.parseall(read(path, String); filename=path).args
end

function load_upstream(file, names; select=(name, decl)->true)
    loaded = Dict{Symbol,Int}(n => 0 for n in names)
    for node in source_nodes(file)
        name = declaration_name(node)
        haskey(loaded, name) || continue
        decl = undecorated(node)
        select(name, decl) || continue
        if name == :BBStorage
            # The upstream macro generates accessors and registers fields. Keep its exact data layout.
            for i in eachindex(decl.args[3].args)
                field = decl.args[3].args[i]
                if field isa Expr && field.head == :macrocall
                    decl.args[3].args[i] = last(field.args)
                end
            end
        end
        Core.eval(@__MODULE__, name == :BBStorage ? decl : inline_or_bare(node))
        loaded[name] += 1
    end
    for (name, count) in loaded
        count > 0 || error("Missing declaration $name in $file")
    end
end

const upstream_module = only(filter(e->e isa Expr && e.head == :module, source_nodes("Peridynamics.jl")))
for declaration in last(upstream_module.args).args
    if declaration isa Expr && declaration.head == :abstract
        Core.eval(@__MODULE__, declaration)
    end
end

# Local dependency adapter for just the 3-vector operations used by the stock BB kernel.
struct SVector{N,T}
    data::NTuple{N,T}
end
SVector{3,T}(x, y, z) where {T} = SVector{3,T}((x, y, z))
const StaticVector = SVector
@inline Base.getindex(v::SVector, i::Int) = v.data[i]
@inline LinearAlgebra.norm(v::SVector{3}) = sqrt(v[1]*v[1] + v[2]*v[2] + v[3]*v[3])
@inline Base.Broadcast.broadcasted(::typeof(*), a::Real, v::SVector{3,T}) where {T} =
    SVector{3,T}(a*v[1], a*v[2], a*v[3])
@inline Base.Broadcast.materialize(v::SVector) = v
@inline Base.:/(v::SVector{3,T}, b::Real) where {T} = SVector{3,T}(v[1]/b, v[2]/b, v[3]/b)

load_upstream("discretization/chunk_handler.jl", (:ChunkHandler,); select=(n,e)->e.head==:struct)
load_upstream("discretization/bond_system_corrections.jl", (:NoCorrection, :surface_correction_factor);
              select=(n,e)->n==:NoCorrection || occursin("NoCorrection",string(e.args[1])))
load_upstream("discretization/bond_system.jl", (:Bond, :BondSystem);
              select=(n,e)->e.head==:struct)
load_upstream("core/parameters.jl", (:StandardPointParameters,); select=(n,e)->e.head==:struct)
load_upstream("physics/fracture.jl", (:CriticalStretch,); select=(n,e)->e.head==:struct)
load_upstream("physics/bond_based.jl", (:BBMaterial,:BBStorage); select=(n,e)->e.head==:struct)
load_upstream("auxiliary/static_arrays.jl", (:get_vector_diff,:update_add_vector!))

@inline each_point_idx(system::BondSystem) = 1:system.chunk_handler.n_loc_points
@inline each_bond_idx(system::BondSystem, i) = system.bond_ids[i]
@inline get_params(params::AbstractPointParameters, i) = params

load_upstream("physics/bond_based.jl", (:calc_failure!,:force_density_point!);
              select=(n,e)->n==:calc_failure! ?
                (occursin("CriticalStretch",string(e.args[1])) && occursin("AbstractBondBasedMaterial",string(e.args[1]))) :
                (occursin("BBStorage",string(e.args[1])) && occursin("StandardPointParameters",string(e.args[1]))))
load_upstream("discretization/bond_system.jl", (:calc_force_density!,:calc_damage!))

struct PlateChunk{S,M,P,T} <: AbstractBodyChunk{S,M}
    system::S
    mat::M
    paramsetup::P
    storage::T
    left::Vector{Int}
    right::Vector{Int}
end

struct ThreadsBodyDataHandler{S,M,P,T} <: AbstractThreadsBodyDataHandler{S,M,P,T}
    chunks::Vector{PlateChunk{S,M,P,T}}
end

struct NoExport <: AbstractJobOptions
    export_allowed::Bool
    freq::Int
end

@inline each_loc_dof(chunk::PlateChunk) = 1:(3 * chunk.system.chunk_handler.n_loc_points)
exchange_loc_to_halo!(::ThreadsBodyDataHandler, ::Int) = nothing
exchange_halo_to_loc!(::ThreadsBodyDataHandler, ::Int) = nothing

function apply_boundary_conditions!(chunk::PlateChunk, t)
    v = chunk.storage.velocity_half
    for j in chunk.left
        v[1,j] = 0.0
        v[2,j] = 0.0
        v[3,j] = 0.0
    end
    for j in chunk.right
        v[1,j] = 2.0
        v[2,j] = 0.0
        v[3,j] = 0.0
    end
    return nothing
end

function check_for_nans(chunk::PlateChunk, t, dt)
    any(isnan, chunk.storage.position) && error("Nonfinite point positions at time $t")
    return nothing
end

load_upstream("core/threads_body_data_handler.jl", (:calc_force_density!, :export_results))
load_upstream("time_solvers/velocity_verlet.jl",
              (:verlet_timestep!,:update_vel_half!,:update_disp_and_pos!,
               :update_acc_and_vel!,:_update_acc_and_vel!,:_update_acc!,:_update_vel!);
              select=(n,e)->n!=:verlet_timestep! ||
                occursin("AbstractThreadsBodyDataHandler",string(e.args[1])))

function new_storage(position, n_bonds)
    common = Dict{Symbol,Any}(:position=>copy(position), :n_active_bonds=>zeros(Int,size(position,2)),
        :damage=>zeros(size(position,2)), :bond_length=>zeros(n_bonds), :bond_active=>fill(true,n_bonds))
    for k in (:displacement, :velocity, :velocity_half, :acceleration, :b_int, :b_ext)
        common[k] = zeros(size(position))
    end
    fields = ntuple(fieldcount(BBStorage)) do id
        name = fieldname(BBStorage, id)
        if haskey(common, name)
            common[name]
        else
            T = fieldtype(BBStorage, id)
            T(undef, ntuple(_ -> 0, ndims(T)))
        end
    end
    return BBStorage(fields...)
end

function read_plate()
    plate_text = last(split(read(joinpath(precedent,"plate-peri.data"),String),"Atoms # peri"))
    plate = readdlm(IOBuffer(plate_text), Float64)
    positions = permutedims(plate[:,5:7])
    volumes = plate[:,3]
    bonds_text = last(split(replace(read(joinpath(precedent,"plate-harmonic.data"),String),
                        "\r\n"=>"\n"), "\nBonds\n"))
    data = readdlm(IOBuffer(bonds_text), Int)
    n = length(volumes)
    adj = [Int[] for _ in 1:n]
    for row in eachrow(data)
        a,b = row[3],row[4]
        push!(adj[a], b)
        push!(adj[b], a)
    end
    @assert n == 4841
    @assert sum(length, adj) == 128944
    bonds = Bond[]
    ranges = UnitRange{Int}[]
    for i in 1:n
        b0 = length(bonds) + 1
        for j in sort!(adj[i])
            push!(bonds, Bond(j, norm(get_vector_diff(positions,i,j)), true))
        end
        push!(ranges, b0:length(bonds))
    end
    handler = ChunkHandler(n, collect(1:n), 1:n, Int[], Dict{Int,UnitRange{Int}}(), Dict(i=>i for i in 1:n))
    sys = BondSystem(positions, volumes, bonds, length.(adj), ranges,
                     ones(length(bonds)), NoCorrection(), handler)
    left = findall(<=(0.004001), positions[1,:])
    right = findall(>=(0.095999), positions[1,:])
    return sys, left, right
end

end
