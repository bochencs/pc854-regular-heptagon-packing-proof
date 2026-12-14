# PC-854 / Issue #96 — unrestricted packing of regular heptagons

**Affirmative independent verification of Lee Marshall's v1.0.1 bound.**
For a regular heptagon H, with u = cos(π/7), the unrestricted packing density is

$$\delta(H)=\frac{2(-111+492u-356u^2)}{97}.$$

The upper bound holds for arbitrary packings, not only periodic ones. Saturation
and a finite Delaunay triangulation reduce the estimate to two triangle problems.
Signed edge transfers cancel in the interior; the boundary contribution grows
only linearly with window size. An explicit double lattice attains the bound.
`AUDIT.md` gives the argument, including the treatment of degeneracies.

The exact/Arb verifier checks the witness, all 1,530 enabled charts on enlarged
cubes and all 1,529 gluing links. A new C++17/OpenMP interval search closed
**54 main and 45 long roots, 57,746,163 nodes, 28,873,131 leaves, zero open and
zero stuck**. The sum of per-root times was 125.713044 seconds on eight threads.
`results_99_cpp.csv` contains every root. The proof does not rely on a replay
of the deposited solver, a saved frontier or matching historical node counts.
This is a computer-assisted proof, not a formalization in a proof assistant.

## Reproduce the sweep without the archive

Use x86-64 Linux, GNU C++ with SSE2 and OpenMP, and the supplied flags. Keep
assertions enabled. Check the distribution before generating new files:

```sh
sha256sum -c SHA256SUMS
make prover
OMP_NUM_THREADS=8 ./prover > fresh.csv
cut -d, -f1-11 results_99_cpp.csv > expected.counts
cut -d, -f1-11 fresh.csv > fresh.counts
diff -u expected.counts fresh.counts
```

`inputs.bin` is the minimal numerical witness for the executable. The build and
arithmetic assumptions are in §8. Timings are not part of the comparison. To
inspect one region use, for example, `OMP_NUM_THREADS=8 ./prover main_k38`.
An incomplete run, assertion failure, or missing row is not a verification.

## Reconstruct the witness and run the independent checks

Obtain the sole ZIP of Zenodo **10.5281/zenodo.24451168**, save it with the
basename below and extract it into an otherwise empty `release/`. The ZIP is
not redistributed. With Python, `uv`, `unzip` and `gzip` available:

```sh
curl -fL 'https://zenodo.org/api/records/24451168/files/LeeMarshall1113%2Fheptagon-packing-v1.0.1.zip/content' -o heptagon-packing-v1.0.1.zip
sha256sum -c zenodo.sha256
unzip -q heptagon-packing-v1.0.1.zip -d release
(cd release/* && sha256sum -c ../../members.sha256)
check() { uv run --with python-flint==0.9.0 --with numpy==2.5.4 python -B "$@"; }
check verify_stage2.py
check verify_prover.py --prepare --results
make diagnostics
check verify_prover.py --primitives --samples --results
```

`verify_stage2.py` imports `exact.py` and the read-only log reader `replay.py`.
`verify_prover.py` reconstructs the binary input and checks it byte for byte;
`--generate` instead writes it. `--prepare` produces deterministic test inputs.
`make diagnostics` creates new traces from the compiled prover. The last command
checks 100,100 primitive cases, 10,001 boxes in **each** of six pruning categories,
the eight tight subtrees and the complete CSV accounting. `select_stage2.py` is
optional historical path-selection code; unlike the verifiers it imports the
deposited solver. See §§6 and 9 for the distinction between probes and proof.
