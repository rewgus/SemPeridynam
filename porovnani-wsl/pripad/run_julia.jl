include("julia_adapter.jl")

using .BBKernelBenchmark: read_plate, new_storage, StandardPointParameters, BBMaterial,
    NoCorrection, CriticalStretch, NoExport, PlateChunk, ThreadsBodyDataHandler, verlet_timestep!
using Printf: @printf

const DT = 1e-7
const C0 = 2.2281692032865344e22
const S0 = 0.0052634246380607475

function snapshot(io, step, storage)
    write(io, Int64(step), storage.position, storage.damage)
end

function simulate(steps, history)
    system, left, right = read_plate()
    horizon = 0.003
    E, nu = 210e9, 1/3
    K = E / (3 * (1 - 2*nu))
    G = E / (2 * (1 + nu))
    parameters = StandardPointParameters(
        horizon, 7850.0, E, nu, G, K, K - 2*G/3, G, 12500.0, S0, C0,
    )
    material = BBMaterial{NoCorrection}(CriticalStretch())
    options = NoExport(false, 0)
    storage = new_storage(system.position, length(system.bonds))
    chunk = PlateChunk(system, material, parameters, storage, left, right)
    handler = ThreadsBodyDataHandler([chunk])
    @printf("Julia %s, threads %d, c0 %.17g, s0 %.17g\n", VERSION, Threads.nthreads(), C0, S0)
    flush(stdout)

    # Compile on a disposable state so the measured loop starts from an unmodified plate.
    warmup = new_storage(system.position, length(system.bonds))
    warmup_chunk = PlateChunk(system, material, parameters, warmup, left, right)
    warmup_handler = ThreadsBodyDataHandler([warmup_chunk])
    verlet_timestep!(warmup_handler, options, DT, DT/2, 1)
    GC.gc()

    stream = history ? open(joinpath(@__DIR__, "julia-damage.bin"), "w") : nothing
    elapsed = 0.0
    try
        history && snapshot(stream, 0, storage)
        start = time_ns()
        for step in 1:steps
            verlet_timestep!(handler, options, DT, DT/2, step)
            interval = step <= 2000 ? 20 : 500
            if history && (step % interval == 0 || step == steps)
                snapshot(stream, step, storage)
            end
        end
        elapsed = (time_ns() - start) * 1e-9
    finally
        history && close(stream)
    end
    @assert all(isfinite, storage.position)
    @assert all(d -> 0 <= d <= 1, storage.damage)
    @assert maximum(abs, storage.displacement[:, left]) < 1e-12
    @assert maximum(abs, storage.displacement[1, right] .- 2*DT*steps) < 1e-12
    @assert maximum(abs, storage.displacement[2:3, right]) < 1e-12
    broken = count(!, storage.bond_active)
    @assert iseven(broken) && (steps != 50000 || broken > 0)
    @printf(
        "steps %d, loop_seconds %.12g, broken_bonds %d, damaged_points %d, max_damage %.12g, right_displacement_m %.12g\n",
        steps, elapsed, broken ÷ 2, count(>(0), storage.damage), maximum(storage.damage), 2*DT*steps,
    )
end

history = "--history" in ARGS
numeric_args = filter(!=("--history"), ARGS)
steps = isempty(numeric_args) ? 50000 : parse(Int, only(numeric_args))
steps > 0 || error("The step count must be positive")
simulate(steps, history)
