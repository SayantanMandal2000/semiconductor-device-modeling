#!/usr/bin/env bash
# Run every pmmd-sim command once, open the plots, and print the CSV results.
#
#   bash run_pmmd_demo.sh            # plots open in windows (close each to continue)
#   SHOW=--no-show bash run_pmmd_demo.sh   # only save the plots, no windows
#
# Results go to sim-results/demo/<step>/, logs to logs/pmmd-sim/.
set -euo pipefail
SHOW="${SHOW:---show}"
OUT=sim-results/demo

# Print a CSV as an aligned table (first N rows), using Python so it works everywhere.
showcsv() {
  python - "$1" "${2:-15}" <<'PY'
import csv, sys
path, n = sys.argv[1], int(sys.argv[2])
rows = list(csv.reader(open(path, encoding="utf-8")))
def fmt(c):
    try:
        v = float(c)
        return f"{v:.4g}"
    except ValueError:
        return c
rows = [[fmt(c) for c in r] for r in rows]
w = [max(len(r[i]) for r in rows[: n + 1]) for i in range(len(rows[0]))]
print(f"\n== {path}  ({len(rows) - 1} rows)")
for k, r in enumerate(rows[: n + 1]):
    print("  ".join(c.rjust(w[i]) for i, c in enumerate(r)))
    if k == 0:
        print("  ".join("-" * x for x in w))
if len(rows) > n + 1:
    print(f"... {len(rows) - 1 - n} more rows")
PY
}

echo "### 1. Transfer curves I_D-V_GS (linear and saturation)"
pmmd-sim idvg --L 100nm --vgs 0:1.2:0.1 --vds 0.05,1.0 --out $OUT/1_idvg $SHOW
showcsv $OUT/1_idvg/idvg.csv
showcsv $OUT/1_idvg/small_signal_VDS_1V.csv

echo "### 2. Output curves I_D-V_DS"
pmmd-sim idvd --L 100nm --vgs 0.6,0.8,1.0 --vds 0:1.2:0.1 --out $OUT/2_idvd $SHOW
showcsv $OUT/2_idvd/idvd.csv
showcsv $OUT/2_idvd/gds.csv

echo "### 3. Figures of merit (V_t, SS, DIBL, I_on/I_off, g_m, C_gg, f_T, gain)"
pmmd-sim extract --L 100nm --output --out $OUT/3_extract $SHOW
showcsv $OUT/3_extract/figures_of_merit.csv 30

echo "### 4. Channel profile (band, charge, velocity, field)"
pmmd-sim profile --L 100nm --vgs 1.0 --vds 0.05,0.5,1.0 --out $OUT/4_profile $SHOW
showcsv $OUT/4_profile/profile_summary.csv

echo "### 5. Body effect (sweep V_BS)"
pmmd-sim sweep --param vbs --values 0,-0.5,-1 --L 100nm --vg-step 0.1 --out $OUT/5_body $SHOW
showcsv $OUT/5_body/sweep.csv
showcsv $OUT/5_body/body_effect.csv

echo "### 6. Effective mobility (long channel, field-dependent mobility)"
pmmd-sim mueff --L 400nm --mobility field --vgs 0.6:1.4:0.2 --out $OUT/6_mueff $SHOW
showcsv $OUT/6_mueff/mueff.csv

echo "### 7. 2D maps of potential and electrons (short channel, off state)"
pmmd-sim maps --L 50nm --vgs 0 --vds 1.0 --out $OUT/7_maps $SHOW

echo
echo "### Run history"
cat logs/pmmd-sim/history.log | tail -8
echo
echo "All results: $OUT/   (open the folder: explorer.exe \"\$(wslpath -w $OUT)\" in WSL, start $OUT in Git Bash)"
