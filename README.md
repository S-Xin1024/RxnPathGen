# RxnPathGen

English | [简体中文](README.zh-CN.md)

RxnPathGen is a lightweight Python package for reaction-path generation, reaction-network construction, and bottleneck-path analysis. It recognizes rule-supported reactions from component inventories and accepts dictionaries of free energies, reaction free-energy changes, and/or activation barriers.

The network core uses only the Python standard library. The current Python import name is `co2rr_network`, and the command-line entry point is `co2rr`.

## Features

- Recognize reaction pairs from source and destination component inventories.
- Construct directed COO topology with deterministic node and edge ordering.
- Build attributed reaction networks from a single energy dictionary.
- Find minimax and maximin paths, reconstruct paths, and identify bottleneck edges.
- Analyze reachability, prune productive subnetworks, and count paths and node occurrences.
- Export JSON, CSV, and Graphviz DOT files.
- Use optional Markov, steady-state, and plotting modules when their dependencies are available.

The package includes finite CO₂RR-to-C₂ reaction-rule catalogs and supports custom rules. It does not run model training, structural optimization, transition-state searches, or external calculation jobs.

## Installation and quick start

From the repository root:

```bash
python -m pip install . --no-deps
co2rr network examples/minimal/network.json
```

You can also run directly from the source checkout. In PowerShell:

```powershell
$env:PYTHONPATH = "src"
python -B -m co2rr_network network examples/minimal/network.json
```

The core does not require a graph framework. Markov and steady-state analysis use NumPy, time propagation additionally uses SciPy, and plotting uses Matplotlib. These are optional and are not imported by the core network and path-search APIs.

## Reaction recognition and COO topology

```python
from co2rr_network import recognize_reaction_pairs, make_reaction_graph

pairs = recognize_reaction_pairs(
    comp_src={"CO", "COCO"},
    comp_dst={"COCO", "COCHO"},
)
# {"CO+CO -> COCO", "COCO -> COCHO"}

(indices,) = make_reaction_graph(pairs)
# [[0, 2], [2, 1]], with logical shape (2, E)

indices, node_labels = make_reaction_graph(pairs, return_labels=True)
# node_labels == ("CO+CO", "COCHO", "COCO")
```

`comp_src` and `comp_dst` are inventories of available single-component names. They accept lists or sets and are not stoichiometric descriptions of a single reaction. Thus `{"CO"}` can supply `CO+CO` when allowed by a coupling rule. Repeated components and ordered sites are preserved in the resulting reaction strings.

Recognition matches the selected rule catalog. An unknown component does not generate a reaction merely because its formula can be balanced. Supply `rules=` to extend the supported mechanism.

The first COO row contains source indices; the second contains destination indices. Both are ordinary Python integer lists. Nodes represent complete reaction-side states: `CO+CO` is one node. Labels and edges are sorted lexicographically, so set iteration order does not affect indexing. Empty input returns `([[], []],)`. Reverse edges and energy attributes are not added automatically.

## One energy dictionary

```python
from co2rr_network import build_network, minimax_path

energies = {
    "CO+CO -> COCO": {"delta_g": 0.4, "barrier": 0.6},
    "COCO -> COCHO": {"delta_g": -0.3, "barrier": 0.2},
}

network = build_network(energies)
path = minimax_path(network, "CO+CO", "COCHO", weights="barrier")
# path["cost"] == 0.6
```

| Key and value | Meaning |
|---|---|
| `"COCO": 0.2` | Formation free energy of a species or state |
| `"CO+CO -> COCO": 0.4` | Reaction free-energy change ΔG |
| `"CO+CO -> COCO": {"barrier": 0.6}` | Activation barrier only |
| `"CO+CO -> COCO": {"delta_g": 0.4, "barrier": 0.6}` | Both ΔG and activation barrier |

Use `energy_type="barrier"` or `energy_type="delta_g"` to specify the meaning of scalar values. A target species name can carry a reaction energy only when the rules identify one unique predecessor; otherwise, use a full `"source -> target"` key.

When only reaction keys are supplied, topology is constructed directly from those keys. Species/state energies use the supplied rules or the built-in CO₂RR rules. Missing absolute state energies and missing ΔG values remain `None`; they are not replaced with zero. Simultaneously supplied state energies and ΔG must agree.

Energies are in eV. Formation energies and ΔG use the U=0, pH=0 reference convention; optional CHE conditions shift them consistently. Barriers are supplied for the requested conditions and are not automatically extrapolated to another potential.

## Path search

```python
from co2rr_network import best_path, minimax_path, maximin_path

# Minimize the maximum raw edge weight; negative values are preserved.
result = minimax_path(network, "CO+CO", "COCHO", weights="delta_g")

# Minimize the maximum supplied activation barrier.
result = minimax_path(network, "CO+CO", "COCHO", weights="barrier")

# Chemical screening using max(0, ΔG) as the step cost.
result = best_path(network, "CO+CO", "COCHO", mode="thermodynamic")
```

- `minimax_path` minimizes the largest edge weight along a path.
- `maximin_path` maximizes the smallest edge weight, as in a widest-capacity path problem.
- Both accept an attribute name, a reaction-ID-to-weight dictionary, or a callable as `weights`.
- `best_path` provides thermodynamic screening with `max(0, ΔG)` or kinetic screening with supplied barriers, using either a minimax or nonnegative-sum objective.

Minimax and maximin serve different objectives. High activation barriers are costs to minimize, whereas maximin is appropriate when larger weights represent greater capacity or reliability. Raw signed-weight search applies no clipping or common energy shift. The bottleneck of an empty path is undefined and is returned as `None`.

DAG path counts use exact Python integers. Cyclic graphs use bounded simple-path enumeration and report `exact=False` if a limit is reached. Optional Markov analysis describes first-order state transitions; its absorption probabilities are not Faradaic efficiencies.

## Graph representation and data exchange

`ReactionNetwork`, `State`, and `Reaction` are standard-library `dataclass` containers. A network stores a node list, an attributed edge list, and a metadata dictionary. Edges reference their endpoints by string IDs; path-search functions construct adjacency lists as needed.

The COO API can be used independently of these containers. The graph core does not use DGL, PyG, or NetworkX graph objects.

`network.save("network.json")` stores the attributed network as JSON. The configuration-driven command also exports `states.csv`, `reactions.csv`, `report.json`, `network.dot`, and productive subnetworks to the configured output directory. CSV import remains available for existing energy tables.

```text
co2rr network CONFIG
co2rr rules --profile direct
co2rr path NETWORK SOURCE TARGET --weight delta_g --objective minimax
co2rr paths NETWORK SOURCE TARGET
co2rr prune NETWORK SOURCE TARGET --output FILE
co2rr import-legacy INPUT OUTPUT --facet 111
co2rr plot INPUT OUTPUT
```

See the [data reference (Chinese)](docs/DATA.md), [algorithm notes (Chinese)](docs/METHODS.md), and [migration notes (Chinese)](docs/MIGRATION.md).

## Built-in rules and examples

- `direct`: 629 states and 1102 reactions, including desorption.
- `out`: 502 states and 957 reactions, excluding desorption.
- Custom rules specify `source`, `target`, and `kind`, with optional formula mappings for site-specific labels.

To run the full-catalog example:

```bash
python examples/full_catalog/generate_demo.py
co2rr network examples/full_catalog/network.json
```

The `synthetic`/`DEMO` energies are generated solely to demonstrate the software and are not research results.

User-supplied Cu(100) and Cu(111) energetic workbooks are available in [`data/co2rr/`](data/co2rr/README.md), with worksheet and column descriptions. These repository datasets are separate from the synthetic examples and are not installed with the Python package.

## Local FAIR-Chem source

The locally supplied historical FAIR-Chem variant is included under `src/co2rr_network/_vendor/fairchem/`. Its numerical implementation is retained; internal module references and dynamic module discovery were adapted to the private namespace.

The network core does not import this source or automatically install its computational dependencies. The original [MIT license](src/co2rr_network/_vendor/fairchem/LICENSE), the original license location, submodule licenses, and copyright notices are retained.

## Development and license

In PowerShell:

```powershell
$env:PYTHONPATH = "src"
python -B -m unittest discover -s tests -v
```

See [LICENSE](LICENSE) for the repository license and [NOTICE.md](NOTICE.md) for source attribution and third-party licensing information.
