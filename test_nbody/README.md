# N-body integrator tests

Known-answer tests for FARGO3D's two N-body integrators: IAS15
(`NbodyIntegrator IAS15`) and the original fifth-order Runge–Kutta
integrator (`src/runge_kutta.c`, the default `NbodyIntegrator RK5`). IAS15
is provided by the REBOUND library: `src/integrator_ias15.c` is the
interface between FARGO3D and REBOUND and contains no REBOUND code. The
planets are integrated without the gas, so the exact answer is known.

## What is tested

The test driver `nbody_test.c` is linked against FARGO3D's own
`integrator_ias15.c` (and through it, REBOUND's `librebound`) and
`runge_kutta.c`, so the code tested is the code that runs in production.
For IAS15 this tests the coupling: FARGO3D's force law given to REBOUND,
one REBOUND integration per hydro step landing exactly on the end of the
step, and the state passed back and forth. The driver reproduces how
FARGO3D calls the integrators:

- **Timesteps.** Each call advances the planets by one hydro timestep.
  The CFL timestep is 0.038 code units, and the last step of each output
  interval `DT = 6.28318` is shortened so that the interval ends exactly
  on `DT`, as in the `DT` loop of `src/main.c`. These values match the
  production runs (512×512 log grid from 0.5 to 250 AU).
- **Sub-cycling.** RK5 is called 5 times per hydro step with `dt/5`, as
  in `compute_potential()` (`src/potential.c`). IAS15 is called once per
  hydro step and chooses its own sub-steps.
- **Equations of motion.** Heliocentric, with `IndirectTerm = YES` and
  `FeelOthers = YES`. With these settings FARGO3D's equations are exactly
  the Newtonian (N+1)-body problem of the star and planets, so energy and
  angular momentum are conserved.
- **Length.** By default 10⁶ intervals `DT`, about 1 Myr and
  1.66×10⁸ hydro steps, the length of a production run.

Units are FARGO3D's scale-free units: G = M★ = 1 and R0 = 1 AU, so one
year is 2π time units.

### Test systems

| Name | System | Reference |
|---|---|---|
| `kepler_a<a>_e<e>` | One Jupiter-mass planet (m = 9.5511×10⁻⁴), semi-major axis a, eccentricity e, started at pericenter | Exact Kepler solution |
| `oss` | Outer solar system: Jupiter, Saturn, Uranus and Neptune. Initial conditions from REBOUND's `examples/outer_solar_system`, with the Sun's mass set to 1 | Energy and angular momentum conservation |

The Kepler runs cover a = 0.6, 0.8, 1, 1.5, 2 and 3 AU at e = 0.05, which
spans the planets' range between the grid's inner edge and their starting
locations, plus a stress test at a = 3 AU with e = 0.9 (pericenter 0.3 AU).

The exact Kepler solution is evaluated in `plot_tests.py` with 60-digit
decimal arithmetic. It starts from the exact initial state written by the
driver and uses the exact elapsed time, which the driver accumulates with
a compensated sum. A naive running sum of 10⁸ timesteps is off by about
10⁻⁸, which would show up as a spurious phase error.

## Running

Requirements: a C compiler; Python 3 with numpy and matplotlib; and a
REBOUND source tree (version 5) in which the library has been built
(`make -C <rebound>/src` produces `librebound.so`). By default the tests
use a `rebound` directory next to the FARGO3D directory; otherwise set
`REBOUND_DIR`, in the environment or as `make REBOUND_DIR=...`.

```sh
cd test_nbody
./run_tests.sh            # full length (1 Myr), about 15 min on 12 cores
./run_tests.sh 10000      # quick check (10^4 yr), a few seconds
```

`run_tests.sh [nDT] [jobs]` builds the driver, runs every test with both
integrators in parallel (`jobs` defaults to the number of CPUs), and then
calls `plot_tests.py`. To redo only the figures from existing results:

```sh
python3 plot_tests.py results figures
```

The build (`make`) generates FARGO3D's `param.h` and `global_ex.h` with
FARGO3D's own scripts from `std/stdpar.par`, so it does not depend on a
previous FARGO3D build. It uses `-O3` like the default FARGO3D build.

A single run can also be started by hand, for example

```sh
./build/nbody_test -i ias15 -s kepler -a 1.0 -e 0.05 -n 100000 > out.txt
```

See the header of `nbody_test.c` for all options (timestep, output
interval, planet mass, IAS15 epsilon, number of RK5 sub-cycles).

## Output

`results/<test>_<integrator>.txt`: one file per run. `#` lines record
the parameters, for IAS15 the REBOUND version and git hash, and at the end
the CPU time per hydro step. Each checkpoint (about 25 per decade in time)
has the exact elapsed time, ΔE/E, |ΔL|/|L| and the heliocentric state of
every planet. `results/<test>_<integrator>.err` holds anything the
integrators printed; `run_tests.sh` reports any warnings found there.

`figures/`:

- `kepler.pdf` — top row: relative energy error versus time. Bottom
  row: distance from the exact Kepler position, divided by a. Columns:
  a = 3, 1 and 0.6 AU (e = 0.05), and the e = 0.9 stress test. The dotted
  line has slope 1 (linear, secular growth) and is drawn above the RK5
  curve for reference.
- `drift_vs_a.pdf` — energy error at the end of the run versus
  semi-major axis, with the number of hydro steps per orbit on the top
  axis. The dotted line is ∝ a⁻⁹. For a fifth-order method at fixed
  timestep h, the error per step is ∝ (Ωh)⁶ ∝ a⁻⁹, and for a
  non-symplectic method it adds up linearly over the run. The legend gives
  the fitted RK5 slope.
- `outer_solar_system.pdf` — relative energy and angular-momentum
  error versus time for the outer solar system.
- `summary.md` — REBOUND version used, and a table of final errors and
  CPU time per hydro step.

Each figure is also written as a PNG.

## How to read the results

- **RK5** has a secular error: its energy error grows linearly in time
  and its position error quadratically. The error is a drift in
  semi-major axis, with |ΔL/L| ≈ |ΔE/E|/2 and the eccentricity unchanged.
  Its size depends on how many steps per orbit the planet gets, not on the
  total number of steps, which is why it grows steeply (∝ a⁻⁹) as a
  planet moves toward the inner edge of the grid.
- **IAS15** has no secular error. Its timestep is limited by the hydro
  timestep, which is smaller than the step IAS15 would choose itself, so
  its truncation error is below machine precision. What remains is
  round-off: the energy error stays at 10⁻¹⁶–10⁻¹² with no trend, and the
  position error grows roughly as t^(3/2) (Brouwer's law). In the e = 0.9
  test IAS15 sub-steps through pericenter, where the hydro timestep is too
  long for it.

## Using IAS15 in FARGO3D runs

Build FARGO3D with `REBOUND_DIR` set, then select IAS15 in the parameter
file:

```sh
export REBOUND_DIR=/path/to/rebound    # contains src/librebound.so
make clean; make SETUP=fargo           # plus PARALLEL=1 etc. as usual
```

```
NbodyIntegrator    IAS15     # default RK5
IAS15Epsilon       1e-9      # defaults as in REBOUND
IAS15MinDt         0.0
IAS15AdaptiveMode  PRS23     # INDIVIDUAL, GLOBAL, PRS23 or AARSETH85
```

At startup FARGO3D prints the REBOUND version and git hash it uses. A
FARGO3D built without `REBOUND_DIR` runs RK5 as before and stops with an
error message if IAS15 is requested. See the header of
`src/integrator_ias15.c` for how the coupling works. Please cite REBOUND
(Rein & Liu 2012), IAS15 (Rein & Spiegel 2015) and its timestep
criterion (Pham, Rein & Spiegel 2024).

## Tests inside FARGO3D

`fargo_tests.py` runs the planets through FARGO3D itself, with the gas,
so the timestep is the hydro (CFL) timestep. It needs a FARGO3D built
with `REBOUND_DIR` (`--exe`, default `./fargo3d` at the repository root).
Run directories go to `fargo_runs/`, figures to `figures/`. See
`python3 fargo_tests.py -h` for details.

| Command | What it checks | Pass criterion | Where to run |
|---|---|---|---|
| `massless` | One planet with `FeelDisk NO` follows the exact Kepler orbit through FARGO3D's loop (varying CFL timestep, shortened steps at output times). About 5 min. | IAS15: \|ΔE/E\| < 10⁻¹², position error < 10⁻⁸ | anywhere |
| `restart` | A run restarted with `fargo3d -S` reproduces the uninterrupted run (three Jupiters feeling the disk). About 30 s. | RK5 bitwise; IAS15 < 10⁻¹⁰ (its internal state starts afresh) | anywhere |
| `mpi` | 1 vs N MPI processes. Only for MPI builds (`PARALLEL=1`). | bitwise without disk forces, < 10⁻¹⁰ with | cluster: `submit_mpi_test.sh` |
| `production` / `production-plot` | A production run with IAS15 and RK5, at the CFL number and at half of it. Compares the integrator effect with the hydro/coupling effect on a and e. | none (comparison) | cluster: `submit_production_test.sh` |

The first two use a coarse (128×128) version of the production setup.

## Limitations

- `run_tests.sh` checks the N-body integration only. The coupling to the
  gas (the disk's kick on the planets and the planet potential seen by
  the gas) is exercised by `fargo_tests.py production`, which measures it
  by halving the CFL number.
- The tests use `IndirectTerm = YES` and `FeelOthers = YES`. With either
  set to `NO`, the equations are no longer a closed (N+1)-body problem and
  energy is not conserved, so this test does not apply.
- The binary-star and `ReleaseDate` options of FARGO3D are not tested.
