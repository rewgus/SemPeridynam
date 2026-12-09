#!/usr/bin/env python3
import argparse
from io import StringIO
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from peripy_opencl import OpenCL, I, c_double, put, read_buffer


ROOT = Path(__file__).resolve().parent
DT = 1e-7
C0 = 2.2281692032865344e22
S0 = 0.0052634246380607475


def simulate(steps, history):
    cl_dir = ROOT / "peripy-1.0.0" / "peripy" / "cl"
    plate = np.loadtxt(StringIO((ROOT / "plate-peri.data").read_text().split("Atoms # peri")[1]))
    points = np.ascontiguousarray(plate[:, 4:7])
    volumes = np.ascontiguousarray(plate[:, 2])
    densities = np.repeat(plate[:, 3:4], 3, axis=1)
    bonds_text = (ROOT / "plate-harmonic.data").read_text().split("\nBonds\n")[1]
    bonds = np.loadtxt(StringIO(bonds_text), dtype=np.int32, usecols=(2, 3)) - 1
    families = [[] for _ in points]
    for i, j in bonds:
        families[i].append(j)
        families[j].append(i)
    if len(points) != 4841 or len(bonds) != 64472:
        raise ValueError("Unexpected plate or bond count")
    counts = np.asarray(list(map(len, families)))
    width = 1 << (int(counts.max()) - 1).bit_length()
    neighbors = np.full((len(points), width), -1, dtype=np.int32)
    for i, family in enumerate(families):
        neighbors[i, :len(family)] = sorted(family)

    left = points[:, 0] <= 0.004001
    right = points[:, 0] >= 0.095999
    bc_types = np.zeros_like(points, dtype=np.int32)
    bc_types[left | right] = 1
    bc_values = np.zeros_like(points)
    bc_values[right, 0] = 1.0
    zeros = np.zeros_like(points)
    device = OpenCL()
    print(device.name, flush=True)
    force = device.kernel(cl_dir / "peridynamics.cl", "bond_force1")
    verlet = device.kernel(cl_dir / "velocity_verlet.cl", "update_displacement")
    u, ud, udd, f, b_int = (device.buffer(zeros) for _ in range(5))
    nlist = device.buffer(neighbors)
    placeholder_d = device.buffer(np.zeros(1, dtype=np.float64), True)
    placeholder_i = device.buffer(np.zeros(1, dtype=np.int32), True)
    placeholder_float = device.buffer(np.zeros(1, dtype=np.float32), True)
    tmp_regimes = device.buffer(np.zeros(1, dtype=np.int32))
    local_mem = (8 * width,)
    force_args = [
        u, f, b_int, device.buffer(points, True), device.buffer(volumes, True), nlist,
        device.buffer(np.zeros_like(points, dtype=np.int32), True), device.buffer(zeros, True),
        placeholder_d, placeholder_i, tmp_regimes, placeholder_float, local_mem, local_mem,
        # bond_force1 keeps s < cutoff. The next FP64 value gives the shared s <= S0 rule.
        local_mem, c_double(C0), c_double(np.nextafter(S0, np.inf)), c_double(0.0), I(1),
    ]
    verlet_args = [
        f, u, ud, udd, device.buffer(bc_types, True), device.buffer(bc_values, True),
        device.buffer(densities, True), c_double(0.0), c_double(0.0), c_double(DT),
    ]
    for kernel, args in ((force, force_args), (verlet, verlet_args)):
        for index, value in enumerate(args):
            put(kernel, index, value)

    disp = np.empty_like(points)
    active = np.empty_like(neighbors)
    snapshots = []

    def read_state():
        device.transfer(read_buffer, u, disp)
        device.transfer(read_buffer, nlist, active)
        if not np.isfinite(disp).all():
            raise RuntimeError("Nonfinite displacement")
        return points + disp, 1.0 - (active >= 0).sum(axis=1) / counts

    if history:
        snapshots.append((0, points, np.zeros(len(points))))
    start = perf_counter()
    # As in VelocityVerletCL, each update uses the force at the preceding position.
    # Splitting off the first force makes u and Damage refer to the same snapshot time.
    device.run(force, neighbors.size, width)
    for step in range(1, steps + 1):
        put(verlet, 7, c_double(2.0 * DT * step))
        device.run(verlet, points.size)
        device.run(force, neighbors.size, width)
        interval = 20 if step <= 2000 else 500
        if history and (step % interval == 0 or step == steps):
            position, damage = read_state()
            snapshots.append((step, position, damage))
    elapsed = perf_counter() - start

    position, damage = read_state()
    expected = points[right] + np.array([2.0 * DT * steps, 0, 0])
    if not (np.allclose(position[right], expected, atol=1e-12, rtol=0)
            and np.array_equal(position[left], points[left])):
        raise RuntimeError("Grip displacements are incorrect")
    rows, slots = np.where(neighbors >= 0)
    columns = neighbors[rows, slots]
    family_slots = [{j: slot for slot, j in enumerate(sorted(family))} for family in families]
    reverse_slots = np.fromiter(
        (family_slots[j][i] for i, j in zip(rows, columns)),
        dtype=int,
        count=len(rows),
    )
    asymmetric = np.count_nonzero(
        (active[rows, slots] >= 0) != (active[columns, reverse_slots] >= 0)
    )
    broken = int((neighbors >= 0).sum() - (active >= 0).sum())
    if asymmetric or (steps == 50000 and broken == 0):
        raise RuntimeError(f"Unexpected fracture state: {broken} directed breaks and {asymmetric} asymmetries")
    if history:
        snapshot_steps, positions, damages = zip(*snapshots)
        np.savez(
            ROOT / "peripy-damage.npz", steps=snapshot_steps, positions=positions, damage=damages,
        )
    print(json.dumps({
        "device": device.name, "steps": steps, "loop_seconds": elapsed,
        "broken_bonds": broken // 2, "damaged_points": int(np.count_nonzero(damage)),
        "max_damage": float(damage.max()), "right_displacement_m": 2.0 * DT * steps,
    }), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run the PeriPy OpenCL plate fracture benchmark.")
    parser.add_argument("--steps", type=int, default=50000)
    parser.add_argument("--history", action="store_true")
    args = parser.parse_args()
    simulate(args.steps, args.history)
