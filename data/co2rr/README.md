# CO2RR energetic data

This directory contains two user-supplied energetic workbooks, organized by Cu surface facet:

| Workbook | Facet |
| --- | --- |
| [CO2RR_Reaction_Energetics_Cu100.xlsx](CO2RR_Reaction_Energetics_Cu100.xlsx) | Cu(100) |
| [CO2RR_Reaction_Energetics_Cu111.xlsx](CO2RR_Reaction_Energetics_Cu111.xlsx) | Cu(111) |

Each workbook contains the following worksheets. Record counts exclude the header row.

| Worksheet | Records | Columns |
| --- | ---: | --- |
| `C-C Coupling Reactions` | 2015 | `Name`, `Metal`, `Slab`, `Product`, `Reactant_1`, `Reactant_2`, `Ea` |
| `Intermediate G_rel` | 3410 | `Name`, `Metal`, `Slab`, `Species`, `G_rel` |
| `Slab Energies` | 31 | `Metal`, `Slab`, `E_slab` |
| `Gas-Phase Free Energies` | 4 | `Molecule`, `G` |
| `Species Corrections` | 88 | `Species`, `G_corr`, `Solv_corr` |

`Ea` is the supplied C-C coupling activation barrier, and `G_rel` is the supplied relative intermediate free energy. The worksheets do not state complete energy units, reference conventions, or calculation conditions; use the original calculation documentation to establish these before combining or comparing values.

To prepare an RxnPathGen energy dictionary, first select the intended facet and one `Metal`/`Slab` group. For a coupling row, the reaction key has the form `Reactant_1+Reactant_2 -> Product`, and `Ea` maps to `barrier`. Use `Species` and `G_rel` as state-energy inputs only after confirming their reference convention. `Ea` and reaction free-energy change are different quantities.

The workbooks are repository datasets, separate from the synthetic examples. They are not installed as Python package resources. The current API accepts energy dictionaries and CSV/JSON data; it does not read XLSX files directly.
