# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

BatchPDLP.jl is a Julia package that solves **batches** (hundreds to tens of thousands) of small, structurally similar LPs at once on an NVIDIA GPU via CUDA.jl, using PDLP (adapted heavily from cuPDLPx). It is meant to run inside a global optimizer (EAGO.jl's ParBB extension), with LPs built from McCormick relaxations computed by SourceCodeMcCormick.jl. It is not a solver for single or large LPs. It assumes LP data already lives on the GPU and never moves data between CPU and GPU itself.

The only dependency is CUDA (`[compat] CUDA = "5 - 6"`, `julia = "1.10"`). Running anything needs an NVIDIA GPU.

## Commands

There is no `test/` directory and no CI beyond TagBot. Development happens interactively:

```julia
julia --project=.
] instantiate
using BatchPDLP
```

Benchmarks also need SourceCodeMcCormick, CSV, Tables, DataFrames and Revise in the active environment. Run them from the repo root, because they `include` paths relative to it:

- `examples/benchmarks/Improved Version Benchmarks/Improved BatchPDLP Benchmarking.jl` (`:rHalpern`)
- `examples/benchmarks/Original Version Benchmarks/BatchPDLP Benchmarking.jl` (`:original`)

Both load the problem list `only_optimal_master_list.jl`, which pulls test NLPs from `examples/all_examples/*.jl`, and write CSVs to `benchmarking_results/`.

## Assumptions built into the design

- Every LP uses an **epigraph reformulation**: variable 1 is the epigraph variable, so every LP has the same objective. `n_vars` counts the epigraph variable.
- There are **no equality constraints**. Every constraint is `A x >= b`, and equalities are split into two inequalities.
- Rescaling uses only Ruiz and Pock–Chambolle. There is no bound or objective rescaling.
- Every LP shares **one sparsity pattern**: a `Matrix{Bool}` of shape `(total_LP_length, n_vars)`, which `sparse_constructor` turns into `PDLPSparsity` (`nz_count` per row is cumulative and stays on the CPU; `nz_rows`/`nz_cols` are on the GPU). Without a pattern, the matrix is treated as dense, which is correct but slow.

## Data layout (`src/structs.jl`)

`PDLPData(n_LPs, n_vars, total_LP_length; sparsity, ...)` is the central object. It holds `original_problem` and `scaled_problem` (both `LinearProgramSet`), rescaling vectors, `KernelStorage` (per-iteration GPU buffers), `PDLPParams`/`TerminationCriteria`, `PDLPDims`, and per-LP status arrays (`termination_reason`, `iterations`, `active_constraint`, ...).

- Per-variable arrays have shape `(n_LPs, n_vars)`.
- The constraint matrix is `(n_LPs * total_LP_length, n_vars)`, and the RHS and per-constraint arrays are `n_LPs * total_LP_length`. Each LP owns a contiguous block of `total_LP_length` rows. Kernels index these as `active_row + local_row`.
- `dims.current_LP_length` is how many constraint rows are filled right now. `dims.total_LP_length` is the preallocated maximum. Adding a constraint writes row `current_LP_length + 1` for each LP, sets `active_constraint` there, then increments `current_LP_length`. Going past `total_LP_length` overwrites the next LP's rows.

## Execution flow

`PDLP(data; solutions, objectives, version=:rHalpern|:original, return_dual_obj, return_both_obj, global_upper_bound)` in `src/primary_subroutines.jl`:

1. `validate` → `reset_all_fields!` → `rescale_problem` (Ruiz + Pock–Chambolle kernels in `kernels.jl`, driven from `lower_level_subroutines.jl`).
2. Initial primal weight, then the step size: `update_constant_step_size` (power iteration) for `:rHalpern`, or `update_step_size` for `:original`.
3. **One monolithic kernel launch**: `blocks = n_LPs`, `threads = clamp(round_up_32(max(n_vars, current_LP_length)), 32, 256)`, and dynamic shared memory of `max(n_vars, current_LP_length)` Float64s. Each CUDA block solves one LP end to end: iterations, restarts, termination checks, and unscaling. The block stride-loops over LPs (`LP += gridDim`), and threads stride-loop over variables, constraints or nonzeros, reducing through `shared_space` with `atomic_add!`, `parallel_sum` or `parallel_max` plus `sync_threads()`.
   - `:rHalpern` → `main_loop_rHalpern_kernel` (`src/main_loop_rHalpern.jl`): restarted Halpern reflection (Lu & Yang 2024).
   - `:original` → `main_loop_original_kernel` (`src/main_loop.jl`): original PDLP with averaging and adaptive restarts.
4. By default the returned objective is the **dual** objective, a conservative lower bound for branch-and-bound. If `global_upper_bound` is set, an LP stops with `TERMINATION_REASON_GLOBAL_UPPER_BOUND_HIT` once a dual-feasible objective goes above it.

Kernel arguments are long positional lists that must match the `@cuda` call sites in `primary_subroutines.jl` exactly. If you add or reorder a kernel argument, update both places.

Constraint-building helpers (`add_LP_constraint`, `add_LP_objective_constraint`, `add_LP_lower_bound`, `add_best_obj_LP_constraints`, `add_best_cons_LP_constraints`, `add_multiple_LP_lower_bound`) live in `lower_level_subroutines.jl`, which wraps the matching `*_kernel` functions in `kernels.jl`. They expect SourceCodeMcCormick/ParBB output formats.

## Experimental kernel files (not loaded)

`src/halpern_kernel.jl`, `src/kkt_restart_kernel.jl` and `src/PID_kernel.jl` are **not** `include`d by `src/BatchPDLP.jl`. The first two are currently byte-for-byte copies of `main_loop.jl` and define the same function name, `main_loop_original_kernel`, so including them would overwrite the real kernel. `PID_kernel.jl` defines `main_loop_original_kernel_withPID`, a variant that uses PID primal-weight control (`pid_KP`, `pid_KI`, `pid_KD`, `i_smooth` in `PDLPParams`) and has `# FOR REVIEWER` diagnostic blocks. Rename the kernel function before wiring any of these in.
