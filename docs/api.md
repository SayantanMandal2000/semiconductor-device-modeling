# The `pmmd` package

| Module | Contents |
|---|---|
| `pmmd.constants` | physical constants, silicon parameters, exam-paper constant sets |
| `pmmd.materials` | band gap, n_i(T), Caughey-Thomas mobility, velocity-field models |
| `pmmd.statistics` | Fermi-Dirac integrals, Joyce-Dixon, density of states |
| `pmmd.transport` | Einstein relation, SRH and Auger recombination, decay lengths |
| `pmmd.junctions` | p-n and graded junctions, diode current, WKB tunnelling, thermionic emission |
| `pmmd.mos` | exact MOS charge, surface potential, threshold, C-V |
| `pmmd.mosfet` | square law, velocity saturation, subthreshold, Meyer and Ward-Dutton capacitances |
| `pmmd.scaling` | generalised scaling, Yau charge sharing, natural lengths, DIBL |
| `pmmd.solvers` | 1D Newton Poisson, 2D bulk MOSFET Poisson, 2D double-gate Poisson |
| `pmmd.plotting.ieee` | IEEE figure style, sizes and saving |

```python
from pmmd.scaling import natural_length
natural_length("frank_taur", 9e-7, 1.5e-7) * 1e7   # 5.28 nm
```
