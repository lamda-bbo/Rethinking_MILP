# Rethinking MILP: Do We Still Need General-Purpose Commercial Solvers in the Agent Era?

[Paper](paper.pdf) · [Download data](#data-and-run-archives) · [Solvers](solvers/) · [Development trajectories](trajectories/index.csv) · [Results](results/) · [Quick start](#quick-start)

Can an LLM agent build a specialized MILP solver from scratch and outperform commercial solvers on unseen instances?

We gave GPT-6.3 Astra and DeepSeek-V4.1-Flash ten development instances per problem family. Each agent wrote one solver per family under each of three tool settings. The solvers run on new instances without further LLM calls.

## Main results

Astra's four solvers built from scratch returned feasible solutions in all **1,500 test runs**. On each test instance, we compared Astra's worst result across five runs with the best verified result from Gurobi or CPLEX.

| Commercial runs included | Astra wins | Ties | Astra losses | Only Astra feasible |
|---|---:|---:|---:|---:|
| Matched time limits | 183 | 81 | 0 | 36 |
| Also including 60-minute Gurobi runs on both grids | 217 | 82 | 0 | 1 |

At matched time limits, we also compared runs in which both solvers found feasible solutions. Astra's solvers reduced the objective value by **14.045%** on average against default Gurobi 14 (1,097 pairs) and **28.440%** against CPLEX (1,188 pairs).

[Results by instance](results/worst_vs_best.csv) · [Paired comparisons](results/comparison_summary.csv) · [Feasibility and primal gaps](results/primal_gap.csv)

## Benchmarks

| Problem family | Development | Test | Time limit per run |
|---|---:|---:|---:|
| [Balanced Item Placement](solvers/IP/) (ML4CO) | 10 | 100 | 5 min |
| [Workload Apportionment](solvers/WA/) (ML4CO) | 10 | 100 | 5 min |
| [Synthetic SCUC](solvers/SCUC/) | 10 | 50 | 5 min |
| [Poland 2746](solvers/UC/) (UnitCommitment.jl) | 10 | 50 | 20 min |

## Repository contents

| Directory | Contents |
|---|---|
| [solvers/](solvers/) | Source code and build scripts for all [24 final submissions](solvers/index.csv) |
| [prompts/](prompts/) | The 12 development prompts shared by both agents |
| [trajectories/](trajectories/) | [Development transcripts](trajectories/index.csv) with redactions, tool calls and checks on development instances |
| [instances/](instances/) | [Index](instances/index.csv) of 40 development and 300 test instances |
| [results/](results/) | Per-run results, comparisons and [development costs](results/development_costs.csv) |
| [examples/](examples/) | A [sample IP instance](examples/ip.mps) for the quick start |
| [verification/](verification/) | Solution checkers and [verification results](verification/evidence/summary.csv) |

Each solver lives in `solvers/<family>/<model>/<setting>/`. The three settings are `scratch` (standard libraries only), `open` (open-source optimization tools) and `native` (Gurobi's Python API).

## Data and run archives

- [Benchmark instances and run archives](https://drive.google.com/drive/folders/1F9cdsNRs0W6nhEDedsV_Tn7p65B8vGly) · The four archives listed below.
- [Figure 5 data and replay code (ZIP, 1.47 MB)](https://drive.google.com/file/d/1VukA_nCozvUhQH4qSh0JtZ-oqXrmpTU1/view) · Poland 2746 model counts, solver log, solution and instructions for reproducing the figure.

| Archive | Contents | Size |
|---|---|---:|
| `Rethinking-MILP-Instances-20261225.tar.zst` | All 340 MPS instances | 907 MB |
| `agent_runs.tar.zst` | Build records, logs and solutions for 9,000 agent solver runs | 2.20 GB |
| `solver_runs.tar.zst` | Logs, candidates and solutions for 4,750 matched-budget commercial runs | 1.19 GB |
| `solver_runs_60m.tar.zst` | 1,000 one-hour Gurobi runs on the two grids | 3.86 GB |

Extract the run archives into separate directories. Each row in the [matched-budget](results/test_results.csv) and [one-hour](results/60m/test_results.csv) results lists the archive and the paths inside it.

## Quick start

No additional downloads are required. Run [Astra's IP solver](solvers/IP/Astra/scratch/) on the [first IP test instance](examples/ip.mps) with a 10-second budget. From the repository root, use a C++20 compiler.

```bash
mkdir -p build
c++ -std=c++20 -O3 -DNDEBUG solvers/IP/Astra/scratch/solver.cpp -o build/ip
./build/ip examples/ip.mps build/decision.json 10
```

The last argument is the time limit in seconds. Use `300` for the IP time limit in the paper.

## Solution verification

Check the solution against the original model with Python 3.

```bash
model=examples/ip.mps
decision=build/decision.json
python3 verification/decimal_check.py "$model" "$decision"
```

The checker reports the objective value and the largest constraint, bound and integrality violations. The solution passes if `valid` is `true`.
