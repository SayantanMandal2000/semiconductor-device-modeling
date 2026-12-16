#!/usr/bin/env bash
# Re-run the simulations behind the numbers and figures of SIMULATOR_GUIDE.md and copy the
# figures into docs/simulator/img. Use it after a change to the physics or the numerics that
# moves results; then update the numbers in the guide's tables from the printed outputs
# (each run's stdout is kept in <out>/<id>.txt).
#
#   scripts/regen_guide.sh [OUT] [JOBS]        default OUT=sim-results/regen_guide, JOBS=2
#   ONLY="idvg extract" scripts/regen_guide.sh  only some of the runs
#   PMMD="python -m pmmd.cli" ...                another way to call the simulator (default pmmd-sim)
#
# Doping-only figures (pmmd-sim doping, compare --command doping) do not depend on the solver
# and are not re-run here.
set -u
OUT=${1:-sim-results/regen_guide}
JOBS=${2:-2}
IMG=docs/simulator/img
mkdir -p "$OUT"

# id | command (run with --out OUT/id) | figure copies "file:dest.png ..." (file relative to OUT/id)
RUNS=$(cat <<'EOF'
idvg|idvg --L 100nm --vgs 0:1:0.25 --vds 0.05,1.0|idvg.png:idvg.png
idvd|idvd --L 100nm --vgs 0.6,1.0 --vds 0:1:0.25|idvd.png:idvd.png
extract|extract|extract.png:extract.png
design|design|design.png:design.png
sweep|sweep --param L --values 200nm,100nm,60nm|sweep.png:sweep.png
maps|maps --L 50nm --vgs 0 --vds 1.0|maps.png:maps.png
profile|profile --L 100nm --vgs 1.0 --vds 0.05,1.0|profile.png:profile.png
mueff|mueff --L 1um --vgs 0.6:1.2:0.2 --mobility full|mueff.png:mueff.png
ac|ac --L 100nm --vgs 0.4:1.0:0.3 --vds 1.0|ac.png:ac.png
rsd|rsd|rsd.png:rsd.png
vsfit|vsfit|vsfit.png:vsfit.png
dose|sweep --param dope --dope gauss:p:{v}:10nm:4nm --values 1e11,3e11,1e12,2e12|sweep.png:sweep_implant_dose.png
depth|sweep --param dope --dope gauss:p:9e12:{v}:10nm --values 25nm,35nm,45nm,60nm,80nm --L 60nm|sweep.png:sweep_punch_stop_depth.png
anneal|sweep --param dope --dope implant:B:15keV:9e12:anneal=1000C/{v} --values 0s,10s,30s,60s,180s --L 60nm|sweep.png:sweep_anneal_time.png
all100|compare --types all -j 1|fom_compare.png:compare_fom.png
lsweep|compare --types baseline,vt_implant,punch_stop,halo_box,sd_extensions --sweep L --values 200nm,100nm,60nm -j 1|sweep_compare.png:compare_sweep.png
design4|compare --types baseline,vt_implant,punch_stop,sd_extensions --command design -j 1|design_compare.png:compare_design.png
diffusion|compare --types implant_punch_stop_b,annealed_punch_stop,implant_halo_tilt,annealed_halo,diffused_sd,baseline --set L=60nm -j 1|
combo|compare --types baseline,shallow_junction,punch_stop,halo_box,combo_short_channel,combo_process,combo_rf,delta_ground_plane,delta_vt_adjust,sims_punch_stop,implant_punch_stop_b --set L=60nm -j 1|
iso60|compare --types baseline,vt_implant,heavy_body,shallow_junction,punch_stop,halo_box,combo_short_channel,combo_process,delta_ground_plane,sd_extensions,diffused_sd,light_body --set L=60nm --set iso_ioff=1e-3 -j 1|ion_ioff.png:compare_ion_ioff.png
isosweep|sweep --param L --values 200nm,100nm,60nm --iso-ioff 1e-3|
batch|batch decks/doping_variants.yaml -j 1|doping_compare.png:batch_doping_compare.png idvg_compare.png:batch_idvg_compare.png
EOF
)

run_one() {
    local line=$1 id cmd figs
    id=${line%%|*}; line=${line#*|}; cmd=${line%%|*}; figs=${line#*|}
    if [ -n "${ONLY:-}" ] && [[ " $ONLY " != *" $id "* ]]; then return 0; fi
    rm -rf "${OUT:?}/$id"
    local t0=$SECONDS
    # shellcheck disable=SC2086
    ${PMMD:-pmmd-sim} $cmd --out "$OUT/$id" --no-show > "$OUT/$id.txt" 2>&1
    local rc=$?
    for f in $figs; do
        [ -f "$OUT/$id/${f%%:*}" ] && cp "$OUT/$id/${f%%:*}" "$IMG/${f#*:}"
    done
    echo "$id: exit $rc in $((SECONDS - t0)) s"
}
export -f run_one
export OUT IMG ONLY PMMD

echo "$RUNS" | xargs -P "$JOBS" -I{} bash -c 'run_one "$@"' _ {}
echo "outputs: $OUT/<id>.txt; figures copied to $IMG"
