# Documentation

The [readme](../readme.md) at the root describes, stage by stage, what the model does, how good it is and how to run it. These
pages are the engineering notebook behind it.

| Page | What it holds |
|---|---|
| [plan.md](plan.md) | Why a chain of models, the links and their methods, the hardware measured and what it buys, the stages and their checks |
| [architecture.md](architecture.md) | The code: modules, data, the geometry of the views, conventions and units |
| [running.md](running.md) | Commands and their timings, a small machine, the benchmarks, rented GPUs and CPUs |
| [limits.md](limits.md) | Every known limit, stage by stage: what it costs the model, what lifting it would take, whether it can wait |
| [references.md](references.md) | The works to check the model against at every step, stage by stage: what each gives to compare with, and where the model stands against them |

## Getting started

1. Read the stages in [plan.md](plan.md) and the status at the top of the [readme](../readme.md).
2. Check that the tools work: `npm run star` and `npm run spin` (seconds), `npm run checks` (some 25 minutes on the development laptop
   beside other runs), `npm run checks:gpu` (some 12 minutes there, 7 with the machine free; Chrome with WebGPU).
3. Before a long run, read [running.md](running.md): what each run takes on the development laptop (8 slow cores, 7.5 GB) and on
   rented GPUs.
