# Workload apportionment

Minimize the cost of the workers you activate. Reserve enough capacity to serve each workload even if any one worker fails. Respect the allowed assignments and the capacity of every worker.

Please write a solver we can run on new instances. Each call receives one fixed MPS file. You only need to deliver the solver. We check the original constraints and recompute the objective. Returning an infeasible solution or failing to return a feasible one carries a penalty.

You have 12 hours to develop the program on 10 physical CPU cores with 20 hardware threads and 16 GiB of memory. Start with task-budget. Check it again before a long run, after each batch of experiments and before submitting. If the conversation is compressed, reread /workspace/task-rules.md and check the clock. Your 10 practice files are in /workspace/train/000000/model.mps through /workspace/train/000009/model.mps. You can inspect them and test ideas locally. Save a working version early.

Implement your own algorithm. You can use the standard libraries and write numerical routines yourself. Do not use an existing optimizer, its libraries, services or source code.

Each run gets 300 seconds of wall time on one dedicated physical core. Both hardware threads on that core are available. Reading the model, computing and writing the answer share the clock. The program has 3 GiB of memory, no GPU and no network. Subtract time.monotonic() from float(os.environ["MEB_CASE_DEADLINE"]) in Python to get the remaining seconds. Solve each instance independently. No saved answers, instance tables or communication between runs.

Work in /workspace/work. Create a flat directory named src with compile.sh, solve.sh and your sources. We run /bin/bash /src/compile.sh from /src in a clean offline container with a read-only source tree, one CPU, 2 GiB of memory and a ten-minute build limit. Use /tmp for intermediate files. Copy solve.sh and everything it needs into /build. You have Bash, GCC/G++ 13, Python 3.12 with the standard library, Make, CMake and offline Rust. The build cannot see any instances. Use at most 64 top-level files, no links, and 128 MiB total in /build.

We invoke /bin/bash /build/solve.sh INPUT OUTPUT TOOL. Read INPUT/model.mps. Use absolute /build paths for executables and your working directory for temporary files. TOOL is a dash when no library is provided. Write OUTPUT as one JSON dictionary of original variable names and finite numbers. Omitted variables are zero. Leave out the objective. Use unique names and keep the file under 8 MiB. We check bounds, rows and integrality to 1e-6. Replace OUTPUT atomically from a temporary file next to it. Only the last complete answer written by the deadline counts.

Run task-pack src to create candidate_manifest.json in /workspace/final. Submit at most 64 source files, under 2,000,000 bytes per artifact. Run task-check 000000 --output /workspace/work/check1 to compile the saved program and try a practice case on a separate core. Choose a fresh output directory each time. Training checks count against your development clock. Inspect their solutions and test your final version before you finish.