#!/usr/bin/env bash
# Re-run the simulations behind the numbers and figures of SIMULATOR_GUIDE.md and copy the
# figures into docs/simulator/img. Use it after a change to the physics or the numerics that
# moves results; then update the numbers in the guide's tables from the printed outputs
# (each run's stdout is kept in <out>/<id>.txt).
#
#   scripts/regen_guide.sh [OUT] [JOBS]        default OUT=sim-results/regen_guide, JOBS=2
#   ONLY="idvg extract" scripts/regen_guide.sh  only some of the runs
#   PMMD="python -m pmmd.cli" ...                another way to call the simulator (default pmmd)
#
# Every figure of the guide is made here. The doping-only ones (dop_*) need no solve and take
# seconds. OUTDIR in a command stands for OUT; ade and overlay are prepared below.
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
maps_fields|maps --L 60nm --gate TiN --vgs 1 --vds 0.5 --fields psi,n,E,J,phin,Ec --cut x=30nm --cut y=1nm|maps.png:maps_fields.png cuts.png:maps_cuts.png
bands|bands --L 60nm --gate-stack SiO2:0.5nm,HfO2:2nm --gate TiN --vgs 0,0.5,1 --vds 0.05|bands.png:bands.png
profile|profile --L 100nm --vgs 1.0 --vds 0.05,1.0|profile.png:profile.png
mueff|mueff --L 1um --vgs 0.6:1.2:0.2 --mobility full|mueff.png:mueff.png
ac|ac --L 100nm --vgs 0.4:1.0:0.3 --vds 1.0|ac.png:ac.png
rsd|rsd|rsd.png:rsd.png
vsfit|vsfit|vsfit.png:vsfit.png
dose|sweep --param dope --dope gauss:p:{v}:10nm:4nm --values 1e11,3e11,1e12,2e12|sweep.png:sweep_implant_dose.png
depth|sweep --param dope --dope gauss:p:9e12:{v}:10nm --values 25nm,35nm,45nm,60nm,80nm --L 60nm|sweep.png:sweep_punch_stop_depth.png sweep_doping.png:sweep_punch_stop_depth_doping.png
anneal|sweep --param dope --dope implant:B:15keV:9e12:anneal=1000C/{v} --values 0s,10s,30s,60s,180s --L 60nm|sweep.png:sweep_anneal_time.png sweep_doping.png:sweep_anneal_time_doping.png
all100|compare --types all -j 1|fom_compare.png:compare_fom.png
lsweep|compare --types baseline,vt_implant,punch_stop,halo_box,sd_extensions --sweep L --values 200nm,100nm,60nm -j 1|sweep_compare.png:compare_sweep.png
design4|compare --types baseline,vt_implant,punch_stop,sd_extensions --command design -j 1|design_compare.png:compare_design.png
diffusion|compare --types implant_punch_stop_b,annealed_punch_stop,implant_halo_tilt,annealed_halo,diffused_sd,baseline --set L=60nm -j 1|
combo|compare --types baseline,shallow_junction,punch_stop,halo_box,combo_short_channel,combo_process,combo_rf,delta_ground_plane,delta_vt_adjust,sims_punch_stop,implant_punch_stop_b --set L=60nm -j 1|
iso60|compare --types baseline,vt_implant,heavy_body,shallow_junction,punch_stop,halo_box,combo_short_channel,combo_process,delta_ground_plane,sd_extensions,diffused_sd,light_body --set L=60nm --set iso_ioff=1e-3 -j 1|ion_ioff.png:compare_ion_ioff.png
isosweep|sweep --param L --values 200nm,100nm,60nm --iso-ioff 1e-3|
batch|batch decks/doping_variants.yaml -j 1|doping_compare.png:batch_doping_compare.png idvg_compare.png:batch_idvg_compare.png
dop_surface|doping --dope uniform:p:5e17:surface:15nm|doping.png:doping.png
dop_box|doping --xj 30nm --dope box:n:2e19:-inf,48nm,0,10nm:2nm --dope box:n:2e19:132nm,inf,0,10nm:2nm|doping.png:doping_box.png
dop_halo|doping --dope gauss:p:3e12:20nm:6nm:xs-5nm,xs+15nm:3nm --dope gauss:p:3e12:20nm:6nm:xd-15nm,xd+5nm:3nm|doping.png:doping_gauss_halo.png
dop_gauss|compare --command doping --abs --types baseline,vt_implant,gauss_vt_implant,punch_stop,gauss_punch_stop,halo_box,gauss_halo,retrograde_step,gauss_retrograde|doping_compare.png:compare_gauss_doping.png
dop_diffusion|compare --command doping --abs --set L=60nm --types baseline,implant_punch_stop_b,annealed_punch_stop,implant_halo_tilt,annealed_halo,diffused_sd|doping_compare.png:compare_diffusion_doping.png
dop_combo|compare --command doping --set L=60nm --types baseline,shallow_junction,punch_stop,halo_box,combo_short_channel,combo_process,combo_rf,delta_ground_plane,delta_vt_adjust,sims_punch_stop,implant_punch_stop_b,light_body|doping_compare.png:compare_combo_delta_file.png
dop_all|compare --command doping --types all --group|doping_compare.png:compare_doping.png doping_compare_sd.png:compare_doping_sd.png doping_maps_sd.png:compare_doping_maps_sd.png
dop_relative|compare --command doping --relative-to baseline --cut-depth 45nm --types punch_stop,gauss_punch_stop,implant_punch_stop_b,annealed_punch_stop,implant_counter_doping|doping_compare.png:compare_doping_relative.png
ade|ade run --state OUTDIR/ade_state.yaml|waveforms.png:ade_waveforms.png
overlay|plot OUTDIR/overlay_tox1nm OUTDIR/overlay_tox2nm --labels tox=1nm,tox=2nm --what idvd|plot_idvd.png:plot_overlay_idvd.png
EOF
)

run_one() {
    local line=$1 id cmd figs
    id=${line%%|*}; line=${line#*|}; cmd=${line%%|*}; figs=${line#*|}
    if [ -n "${ONLY:-}" ] && [[ " $ONLY " != *" $id "* ]]; then return 0; fi
    rm -rf "${OUT:?}/$id"
    cmd=${cmd//OUTDIR/$OUT}
    # what a run needs first: the default ade state, the two runs to overlay
    [ "$id" = ade ] && ${PMMD:-pmmd} ade init --force --state "$OUT/ade_state.yaml" > "$OUT/ade_init.txt" 2>&1
    if [ "$id" = overlay ]; then
        for t in 1nm 2nm; do
            ${PMMD:-pmmd} idvd --tox $t --vgs 0.6:1.2:0.2 --vds 0.05:1.2:0.05 --out "$OUT/overlay_tox$t" --no-show \
                > "$OUT/overlay_tox$t.txt" 2>&1
        done
    fi
    local t0=$SECONDS
    # shellcheck disable=SC2086
    ${PMMD:-pmmd} $cmd --out "$OUT/$id" --no-show > "$OUT/$id.txt" 2>&1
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
