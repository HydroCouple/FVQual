@page fvq_interfaces Integration, output and sensitivities

## Choose an execution interface

| Interface | Intended use | Contract |
|---|---|---|
| `fvqual run` | Run a time-stepped FVQual composition and record output | Component arguments are read from the document. The CLI writes CSV and a run manifest |
| HydroCouple model component | Compose a receiver with other model components and a scheduler | Configure arguments and connections before preparation. Live SWMM exchanges use explicit interval amounts and acknowledgments |
| C ABI and Python bindings | Drive an owned simulation, inspect arrays, build ensembles or apply supported derivative products | Use opaque C handles and error codes. The Python bindings load the shared native core |

For C, create a mesh and sigma specification, call `fvq_sim_create`, register temperature and species, apply initial conditions and optional operations, then call `fvq_sim_initialize`. The simulation copies the horizontal mesh. `fvq_sim_configure_json` accepts the top-level operations sections before initialization. Use `fvq_sim_advance` for a duration, then read time, diagnostics, scalar snapshots or named budget terms. Check each fallible return against `FVQ_OK` and retrieve `fvq_last_error()` on failure. Destroy the owned handles when finished. See @ref fvqual_sim.h, @ref fvqual_configuration.h and the [C smoke program](../../../../tests/capi/test_capi.c).

For Python, build the shared library, point `FVQUAL_LIBRARY` at the resulting core and add the repository's `python` directory to `PYTHONPATH`. The [recorded example](../../../../examples/swmm_reservoir/README.md) includes commands for packet replay, finite-difference and ensemble runs. Keep seeds, forcing inputs, model version and failed samples with the results.

## Time, exchange and vertical coordinates

Elapsed seconds define operations schedules and the standalone output clock. In a component workflow, align the Julian-day epoch before connecting calendar-based inputs. A transfer frame identifies the beginning and end of its elapsed interval, the destination column, placement, water volume, heat relative to 0 °C and species masses. The receiver checks and applies that interval atomically and retains its receipt in the session. In-memory restore supports deterministic replay. A coordinated, durable restart would also have to restore the donor's ledger, the transfer ID and the scheduler's clock. See @ref FVQual::Coupling::IntervalTransferReceiver.

The layered UGRID writer uses a 2D topology and a vertical dimension. The CF sigma coordinate runs from 0 at the surface to −1 at the bed. Its depth term is positive downward. FVQual's internal normalized coordinate increases downward from 0 to +1. Recover physical elevation from the stored surface, depth and sigma metadata before comparing to a probe at fixed depth. Use @ref FVQual::IO::LayeredUgridWriter for the writer API.

## What a derivative holds fixed

A tangent product (JVP) maps an input perturbation to a first-order change in outputs. An adjoint product (VJP) maps an output weighting back to input sensitivities. Their dot-product identity checks consistency between those two implementations. Comparison with independently perturbed native runs is a separate check that both represent the actual forward calculation.

The qualified passive-scalar path differentiates native upwind transport and implicit vertical diffusion on recorded hydraulic trajectories. The conditional multispecies path also differentiates supported reaction constants and the accepted adaptive reaction integration. Geometry, hydraulics, forcing placement and specified mixing histories remain prescribed in the conditional path. The controlled thermal-column experiments include temperature/density/mixing feedback and supported geometry-scale parameters. Their scope excludes general horizontal reservoir circulation. A preparation failure at an unsupported configuration or switching boundary must be carried forward when interpreting sensitivities. See [reactive derivative verification](../../../../verification/reactive_uncertainty_review.py) and @ref fvq_status.

## Run an independent closed-basin check with Python

With the shared library selected as above, this short program constructs a rectangular basin and checks the volume and constant tracer through the public ABI.

~~~python
from math import isclose
from fvqual import Library, Mesh, Simulation

lib = Library()
species = {"dye": {"units": "kg/m3", "initial": 0.002}}
with Mesh.channel(lib, columns=4, length=100, width=20, bed=-5) as mesh:
    with Simulation(mesh, layers=4, temperature=12, species=species) as sim:
        sim.advance(60)
        assert isclose(sim.volume, 10000.0, rel_tol=1e-10)
        assert isclose(sim.mass("dye"), 20.0, rel_tol=1e-10)
        print(sim.time, sim.volume, sim.mean_temperature)
~~~

The independent oracle is 100 × 20 × 5 = 10,000 m³ and 0.002 × 10,000 = 20 kg. Water and conservative dye should remain constant in the unforced basin. Each context manager owns its native handle and closes it on exit. The C regression checks the same lifecycle using explicit allocation and destruction. [Python binding](../../../../python/fvqual/engine.py) · [C smoke test](../../../../tests/capi/test_capi.c)
