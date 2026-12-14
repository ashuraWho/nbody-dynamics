# Gravitational N-body dynamics

How much accuracy does a shorter time step buy? For a circular binary the position error after one period falls from **0.0398** to **0.0000394** in code units as the number of steps increases from 32 to 1,024. The final refinement gives an observed order of **1.99994**.

![Three bodies following an eight-shaped orbit and convergence of the binary position error.](figures/orbits.png)

*Dots mark the initial positions in the three-body example. The coloured arcs trace the first 1.37 time units, with the full orbit in grey. The dashed line on the right follows the expected second-order slope.*

## Model and implementation

I first wrote an N-body integrator in C++ in May 2024. This revised implementation retains the kick–drift–kick leapfrog scheme and adds an OpenMP force loop, consistent energy diagnostics, automated checks and two portable examples.

The system is isolated, in units with $G=1$. The acceleration of particle $i$ is

$$
\mathbf{a}_i = \sum_{j\ne i} \frac{m_j(\mathbf{x}_j-\mathbf{x}_i)}
{(|\mathbf{x}_j-\mathbf{x}_i|^2+\epsilon^2)^{3/2}} .
$$

The energy uses the same Plummer softening length $\epsilon$. Each potential pair enters once. A half kick advances the velocities, a full drift advances positions, and the second half kick uses the new acceleration. Each new step reuses that acceleration. Pairwise summation costs $O(N^2)$ per step and storage scales as $O(N)$.

## Reproduce the analysis

The solver requires a C++17 compiler and Make. Python drives the checks and plots. OpenMP is optional.

From the repository root, use Python 3.11–3.13 and a virtual environment. The commands below use a POSIX shell.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python reproduce.py
```

The script writes figures to [figures](figures/) and numerical results to [results](results/). It runs offline once the dependencies are installed.

### Run your own initial conditions

```sh
make
./build/nbody examples/binary.dat 0.001 6284 0 10 > build/orbit.csv
```

The arguments give the input file, time step, number of steps, non-negative softening length and output stride. Each row has seven whitespace-separated fields, `mass x y z vx vy vz`. The output repeats total energy, linear momentum and angular momentum for each particle at a given instant. The final step is always written.

The [binary](examples/binary.dat) has two masses of 0.5, unit separation, angular speed 1 and period $2\pi$. Its initial energy is −0.125. The convergence script selects $\Delta t=2\pi/n$ and measures the final Euclidean position error of the second particle. The [convergence table](results/convergence.csv) includes peak relative energy error. Energy can remain close to its initial value even as orbital phase drifts.

## Shared-memory performance

Each OpenMP thread updates distinct targets and sums contributions in the same source order. The [benchmark](benchmark.py) integrates 768 equal masses for 128 steps at fixed problem size. I timed the complete subprocess, including start-up and output, discarded one warm-up per thread count and shuffled the order within each repeat. All runs returned byte-identical sampled states with the same executable.

| Requested threads | Median wall time | Range over five runs | Speed-up |
|---:|---:|---:|---:|
| 1 | 146.7 ms | 144.2–148.9 ms | 1.00× |
| 2 | 83.3 ms | 83.0–88.6 ms | 1.76× |
| 4 | 53.9 ms | 52.8–57.2 ms | 2.72× |

[Original timings](data/local_timings.csv) were recorded on a local arm64 Mac using Apple Clang 21, `-O3` and LLVM libomp. The measurement includes scheduling and start-up costs. These short runs do not establish scaling on a cluster.

With GCC and OpenMP installed, run

```sh
make test-parallel CXX=g++
python benchmark.py > build/my_timings.csv
```

For Apple Clang with Homebrew libomp, replace the make command with

```sh
lib="$(brew --prefix libomp)/lib"
make test-parallel CXX=clang++ OPENMP="-Xpreprocessor -fopenmp -L$lib -lomp -Wl,-rpath,$lib"
```

## Numerical scope

The tests cover circular and softened binaries, an approximate three-body return, momentum conservation, convergence, input validation and singular initial conditions. A fixed step may fail to resolve a close passage. Softening modifies the force law. Cosmological expansion, mergers and adaptive regularisation are outside this model.

The [three-body example](examples/triple.dat) follows the figure-eight family discovered numerically by C. Moore and studied by [Chenciner & Montgomery (2000)](https://arxiv.org/abs/math/0011268). The calculation uses rounded initial conditions and runs to $t=6.326$.

## Attribution

[Emanuele Anzellotti](https://ashurawho.github.io/) · [ORCID](https://orcid.org/0009-0001-3976-3801) · [Citation metadata](CITATION.cff)

This repository was prepared with AI assistance for code, tests and documentation. Cite the original research and data separately from this implementation.
