# Spin Memory · Entanglement in disordered quantum chains

**Can entanglement continue to increase while a spin chain retains its initial pattern?** This Python study follows an alternating product state in a disordered spin-½ XXZ chain. It compares the same random fields with and without interactions, resolves entanglement by particle number and tests the strongest disorder on fresh field realizations.

[Read the eight-page report](results/Spin_Memory_Study.pdf) · [Mathematical derivation](docs/theory.md) · [Data and protocol](docs/data.md) · [Research exercises](docs/extensions.md) · [Upload guide](docs/upload.md)

![Memory and entanglement of a disordered chain](results/memory.png)

## What repeated?

The main comparison uses 12 spins, field strength W = 7 and two time windows, 5–10 and 40–80 in inverse exchange units. Each contrast is the interacting change minus the free change. Entropies are in nats. The first estimate uses 24 disorder draws and the second uses 48 fresh draws with denser time sampling.

| Quantity | First estimate | Repeat estimate | Repeat 95% interval |
|---|---:|---:|---:|
| Half-chain entropy | 0.0975 | 0.0648 | 0.0341 to 0.0981 |
| Within-sector entropy | 0.0480 | 0.0468 | 0.0266 to 0.0718 |
| Particle-number entropy | 0.0495 | 0.0180 | −0.0027 to 0.0405 |
| Staggered memory | −0.0163 | 0.0057 | −0.0079 to 0.0200 |

In the repeat experiment, 45 of 48 pairs had a positive within-sector contrast. The interacting chain retained mean late memory of 0.667 from an initial value of one. The relative change in memory did not reproduce consistently. The data support coexistence of finite-time memory and entanglement growth in this model. They do not establish a many-body localization transition.

![Repeat experiment and distribution of its individual paired contrasts](results/repeat.png)

## Run locally

From the extracted repository root with Python 3.12 on macOS or Linux, run the following commands. On Windows activate with .venv/Scripts/Activate.ps1 in PowerShell.

~~~bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -v
python manifest.py results --check
python audit.py
~~~

Plot one archived pair or perform a fresh calculation with a different field strength and seed.

~~~bash
python -m spinmemory view --W 3 --seed 101 --output preview.png
python -m spinmemory solve --length 10 --W 5 --seed 905 --stop 80 --output trial.csv
~~~

Use the view command without the output option for a local plot window. The solve command refuses to overwrite an existing CSV. Run the full study with

~~~bash
python reproduce.py
~~~

The workflow uses one BLAS thread per process and writes a separate reproduced directory. It stops if that directory is already populated. Allow space for a second copy of the numerical data. Dependencies are pinned. The [workflow](.github/workflows/test.yml) runs the tests, data audit and plot check on GitHub. Full regeneration is a separate local task.

## Where to start reading the code

| Question | Source |
|---|---|
| How does a spin exchange become a sparse matrix element? | [Sector and Hamiltonian](spinmemory/chain.py) |
| How are Schmidt weights grouped by particle count? | [Sector.observe](spinmemory/chain.py) |
| How can an independent orbital calculation check the result? | [free_reference](spinmemory/chain.py) |
| How is a time-window integral evaluated analytically? | [Spectral integration](spinmemory/windows.py) |
| How do matched changes preserve dependence? | [Analysis](analyze.py) |
| Which controls test sampling and replication? | [Quadrature](quadrature.py) and [fresh fields](repeat.py) |
| How are conservation and physics verified? | [Unit tests](tests/test_physics.py) and [archive audit](audit.py) |

## Provenance

Prepared as a computational physics study for Esther. The initial implementation, simulation protocol, analysis and writing were generated with AI assistance. All data were calculated from the stated Hamiltonians. The project is an educational research demonstration, with no claim of original publication, institutional affiliation, formal proof or prior research experience. Record independent contributions and extensions separately.
