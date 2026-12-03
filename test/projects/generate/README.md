# Generator smearing checks

`smearing_force.cpp` checks the identity map and one and two iterations of
stout and HEX smearing. It compares retained-stack output against ordinary
forward smearing, and checks the unprojected chain derivative against central
differences of a real scalar functional. Four perturbation sizes are used.
The input and tangent fields depend on global site indices, so the same
check can run across MPI decompositions, including boundary links.

Build the library first, then build the validator, for example:

```bash
make -C build_clang/src -j4
make -C build_clang/projects ../bin/smearing_force_validate
mpirun -np 1 build_clang/bin/smearing_force_validate
mpirun -np 2 build_clang/bin/smearing_force_validate
```

To exercise MPI edges spanning two partitioned directions, run with four
ranks in a scratch directory containing this `nissa_config`:

```text
set_t_nranks 2
set_x_nranks 2
set_y_nranks 1
set_z_nranks 1
use_async_communications 0
```

Use the corresponding CUDA build directory for GPU validation. The validator
uses a small `4^3 x 8` lattice and requires no configuration file. A successful
run prints `PASS: smearing stacks and force derivatives` and exits with zero
status. These checks cover smearing derivatives; they do not measure solver
error in a complete pseudofermion trajectory.

`compare_steps.py` runs full single-trajectory comparisons from
`ref/thermalized_conf`, with its saved RNG state. For example:

```bash
python3 test/projects/generate/compare_steps.py --md-residue 1e-10 20 40 80
```

Each trajectory has its own output directory and input. The script prints
the batch directory and writes `summary.tsv` there. The input's smearing
selection comes from `ref/input`: the theory accepts either `Stout` with
`NLevels` and `Rho`, or `Hex` with `NLevels` and `Alphas = {a1,a2,a3}`.
