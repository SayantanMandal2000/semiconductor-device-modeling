# Notebooks

The MOSFET story in seven parts, from the gate stack to the first logic gate and its variation. Chapter numbers 10–22 match the original course numbering, so they line up with the course book on the `main` branch.

| Part | Chapters | Topic |
|---|---|---|
| [1 The MOS gate](1_mos_gate/) | 10–13 | MOS capacitor, exact electrostatics, C–V, body effect |
| [2 Long-channel MOSFET](2_long_channel_mosfet/) | 14–17 | I–V, saturation and CLM, subthreshold, capacitances |
| [3 Short-channel MOSFET](3_short_channel_mosfet/) | 18–21 | scaling, 2D electrostatics, DIBL, V_t roll-off, velocity saturation |
| [4 Multi-gate MOSFETs](4_multigate_mosfet/) | 22 | double gate / FinFET, natural length |
| [5 Real-device effects](5_real_device_effects/) | 23–28, 30 | random dopants, aging (BTI, hot carriers), quantum confinement and poly depletion, gate leakage, GIDL and SRH, self-heating, channel mobility and the p-MOSFET |
| [6 The simulator](6_simulator/) | 29 | finite volumes, Scharfetter–Gummel, Newton, Gummel loop, checks |
| [7 Circuits](7_circuits/) | 31–32 | CMOS inverter: transfer curve, noise margins, delay and energy, device sizing; process variation and mismatch |

Planned: series resistance and compact models.

Each chapter folder has a `.md` page with the full derivation and plots (readable on GitHub) next to its notebook. Notebook outputs are stripped before commit; to run them:

```bash
python scripts/run_notebooks.py                  # all, into build/executed/
python scripts/run_notebooks.py 3_short_channel  # one part
```
