# Sandpile injection fix (2026-10-29)

CPU Solve allocates MTD thread-local F/T arrays before calling SetupInjection.
Dynamic insertion must resize every thread buffer before the next force pass.
Without this, ASan reports heap-buffer-overflow at domain.h:804.
The local SetupInjection callback now resizes F/T after each nonempty batch.
No shared MechSys headers or geometry/input parameters were changed.

Domain::Load restores Time. Solve takes an absolute end time, so avalanche
now uses d.Time + p.Tf2 to run for the requested stage duration.

Validation: original input-sandpile.inp, 8 threads, optimized CMake build,
packing duration 1 second plus avalanche duration 1 second, exit 0.
Cumulative iterations: 500001 after packing, 1000001 after avalanche.
ASan injection-fix build: packing duration 0.08 seconds, 40000 steps,
8 threads, no ASan errors (leak detection disabled). This ASan build predates
the avalanche end-time fix and does not validate avalanche advancement.
The final optimized build validates both stages. Numerical convergence was
not established; dt=2e-6 remains above reported CriticalDt=1.58037e-6.

Original source and binary are preserved with .before-injection-fix suffixes.
Run from this directory: ./sandpile input-sandpile 8
