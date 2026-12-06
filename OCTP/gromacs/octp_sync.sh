#!/usr/bin/env bash
# Shared helper for OCTP GROMACS build scripts (can be sourced or executed directly).
#
# octp_sync [gromacs_root]
#   1. Syncs OCTP/gromacs/src/* into <gromacs_root>/src/gromacs/applied_forces/ordern/
#      and OCTP/gromacs/doc/ordern.rst into <gromacs_root>/docs/reference-manual/special/ordern.rst,
#      only updating files whose bytes changed so incremental builds stay fast.
#   2. Saves untouched <file>.octp_orig backups of the GROMACS integration and Sphinx doc files
#      on first run, applies the Order-n IMDModule registration, step-loop, and manual hooks,
#      and rewrites each target file only when the resulting bytes differ.
#   3. Records all managed paths in <gromacs_root>/.octp_synced.
#
# octp_unsync [gromacs_root]
#   Restores <file>.octp_orig backups and removes the synced ordern/ directory.

octp_sync() {
    local octp_default
    octp_default=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
    local octp_dir=${OCTP_DIR:-$octp_default}
    local root_default
    root_default=$(cd "$octp_dir/../.." && pwd)/gromacs
    local root=${1:-${GROMACS_DIR:-$root_default}}
    local src_in=$octp_dir/src
    local dst_mod=$root/src/gromacs/applied_forces/ordern
    local manifest=$root/.octp_synced
    local -A old=()
    local new=() f name rel

    if [[ ! -d $src_in ]]; then
        echo "ERROR: OCTP GROMACS src directory not found: $src_in" >&2
        return 1
    fi
    if [[ ! -d $root/src/gromacs ]]; then
        echo "ERROR: GROMACS source tree not found: $root/src/gromacs" >&2
        return 1
    fi

    mkdir -p "$dst_mod"

    if [[ -f $manifest ]]; then
        while IFS= read -r rel; do
            [[ -n $rel && $rel == src/gromacs/applied_forces/ordern/* ]] && old[$rel]=1
        done < "$manifest"
    fi

    echo "Syncing OCTP GROMACS sources from $src_in into $dst_mod"
    shopt -s nullglob
    for f in "$src_in"/*.cpp "$src_in"/*.h "$src_in"/CMakeLists.txt; do
        name=$(basename "$f")
        rel="src/gromacs/applied_forces/ordern/$name"
        if ! cmp -s "$f" "$dst_mod/$name"; then
            cp "$f" "$dst_mod/$name"
            echo "  updated $rel"
        fi
        new+=("$rel")
        unset "old[$rel]"
    done
    shopt -u nullglob

    for rel in "${!old[@]}"; do
        rm -f "$root/$rel"
        echo "  removed $rel (no longer in OCTP directory)"
    done

    local doc_src="$octp_dir/doc/ordern.rst"
    local doc_dst="$root/docs/reference-manual/special/ordern.rst"
    if [[ -f $doc_src && -d $root/docs/reference-manual/special ]]; then
        if ! cmp -s "$doc_src" "$doc_dst"; then
            cp "$doc_src" "$doc_dst"
            echo "  updated docs/reference-manual/special/ordern.rst"
        fi
        new+=("docs/reference-manual/special/ordern.rst")
    fi

    python3 - "$root" "$octp_dir" <<'PY'
import pathlib
import shutil
import sys

root = pathlib.Path(sys.argv[1])
octp_dir = pathlib.Path(sys.argv[2])

def patch_from_backup(rel_path: str, transform_fn) -> str:
    target = root / rel_path
    backup = root / (rel_path + ".octp_orig")
    if not target.is_file():
        raise RuntimeError(f"Missing expected GROMACS file: {target}")
    if not backup.is_file():
        shutil.copy2(target, backup)
    orig_text = backup.read_text(encoding="utf-8")
    patched_text = transform_fn(orig_text)
    current_text = target.read_text(encoding="utf-8")
    if patched_text != current_text:
        target.write_text(patched_text, encoding="utf-8")
        print(f"  hooked  {rel_path}")
    return rel_path

def replace_once(text: str, old: str, new: str, label: str) -> str:
    cnt = text.count(old)
    if cnt != 1:
        raise RuntimeError(f"Expected 1 occurrence of anchor [{label}], found {cnt}")
    return text.replace(old, new, 1)

def hook_applied_forces_cmake(s: str) -> str:
    return replace_once(
        s,
        "add_subdirectory(nnpot)\n",
        "add_subdirectory(nnpot)\nadd_subdirectory(ordern)\n",
        "applied_forces/CMakeLists.txt:add_subdirectory",
    )

def hook_notifiers_h(s: str) -> str:
    s = replace_once(
        s,
        '#include "gromacs/utility/vectypes.h"\n',
        '#include "gromacs/utility/vectypes.h"\n#include "gromacs/applied_forces/ordern/ordern_mdmodule.h"\n',
        "mdmodulesnotifiers.h:include",
    )
    s = replace_once(
        s,
        "    BuildMDModulesNotifier<const MDModulesAtomsRedistributedSignal&,\n"
        "                           const MDModulesPairlistConstructedSignal&>::type simulationRunNotifier_;",
        "    BuildMDModulesNotifier<const MDModulesAtomsRedistributedSignal&,\n"
        "                           const MDModulesPairlistConstructedSignal&,\n"
        "                           const MDModulesStepWorkSignal&,\n"
        "                           const MDModulesPrepareCheckpointSignal&,\n"
        "                           const MDModulesCoordinatesReadySignal&,\n"
        "                           const MDModulesEndOfStepSignal&>::type simulationRunNotifier_;",
        "mdmodulesnotifiers.h:simulationRunNotifier_",
    )
    return s

def hook_mdmodules_cpp(s: str) -> str:
    s = replace_once(
        s,
        '#include "gromacs/applied_forces/nnpot/nnpot.h"\n',
        '#include "gromacs/applied_forces/nnpot/nnpot.h"\n'
        '#include "gromacs/applied_forces/ordern/ordern_mdmodule.h"\n',
        "mdmodules.cpp:include",
    )
    s = replace_once(
        s,
        "        modules_[std::string(NNPotModuleInfo::sc_name)]         = NNPotModuleInfo::create();\n",
        "        modules_[std::string(NNPotModuleInfo::sc_name)]         = NNPotModuleInfo::create();\n"
        "        modules_[std::string(OrderNModuleInfo::sc_name)]        = OrderNModuleInfo::create();\n",
        "mdmodules.cpp:Impl",
    )
    old_list_indent8 = (
        "                                             ColvarsModuleInfo::sc_name,\n"
        "                                             NNPotModuleInfo::sc_name })"
    )
    new_list_indent8 = (
        "                                             ColvarsModuleInfo::sc_name,\n"
        "                                             NNPotModuleInfo::sc_name,\n"
        "                                             OrderNModuleInfo::sc_name })"
    )
    s = replace_once(s, old_list_indent8, new_list_indent8, "mdmodules.cpp:makeModuleOptions")

    old_list_indent4 = (
        "                                         ColvarsModuleInfo::sc_name,\n"
        "                                         NNPotModuleInfo::sc_name })"
    )
    new_list_indent4 = (
        "                                         ColvarsModuleInfo::sc_name,\n"
        "                                         NNPotModuleInfo::sc_name,\n"
        "                                         OrderNModuleInfo::sc_name })"
    )
    if s.count(old_list_indent4) != 2:
        raise RuntimeError("Expected 2 occurrences of applied-forces list in initMdpTransform/buildMdpOutput")
    s = s.replace(old_list_indent4, new_list_indent4)
    return s

def hook_md_cpp(s: str) -> str:
    s = replace_once(
        s,
        "    tensor    force_vir = { { 0 } }, shake_vir = { { 0 } }, total_vir = { { 0 } }, pres = { { 0 } };\n",
        "    tensor    force_vir = { { 0 } }, shake_vir = { { 0 } }, total_vir = { { 0 } }, pres = { { 0 } };\n"
        "    tensor    orderNPrevHalfStepEkin = { { 0 } };\n"
        "    bool      haveOrderNPrevHalfEkin = false;\n",
        "md.cpp:orderNPrevHalfStepEkin",
    )

    s = replace_once(
        s,
        "        const bool bCalcEnerStep = do_per_step(step, outputControl.nstcalcenergy);\n"
        "        const bool bCalcVir      = [&]() -> bool\n"
        "        {\n"
        "            auto doPressureCoupling = [ir](int64_t s) -> bool\n"
        "            {\n"
        "                return ir->pressureCouplingOptions.epc != PressureCoupling::No\n"
        "                       && do_per_step(s, ir->pressureCouplingOptions.nstpcouple);\n"
        "            };\n"
        "            if (EI_VV(ir->eI) && (!bInitStep))\n"
        "            {\n"
        "                return bCalcEnerStep || needEnergyAndVirial || doPressureCoupling(step)\n"
        "                       || doPressureCoupling(step - 1);\n"
        "            }\n"
        "            else\n"
        "            {\n"
        "                return bCalcEnerStep || needEnergyAndVirial || doPressureCoupling(step);\n"
        "            }\n"
        "        }();\n\n"
        "        const bool bCalcEner = bCalcEnerStep || needEnergyAndVirial;\n\n"
        "        // bCalcEner is only here for when the last step is not a multiple of nstfep\n"
        "        const bool computeDHDL = ((ir->efep != FreeEnergyPerturbationType::No || ir->bSimTemp)\n"
        "                                  && (do_per_step(step, nstfep) || bCalcEner));\n\n"
        "        /* Do we need global communication ? */\n"
        "        const bool bGStat =\n"
        "                (bCalcVir || bCalcEner || bStopCM || do_per_step(step, nstglobalcomm)\n"
        "                 || (EI_VV(ir->eI) && inputrecNvtTrotter(ir) && do_per_step(step - 1, nstglobalcomm)));",
        "        bool mdModuleNeedVirial     = false;\n"
        "        bool mdModuleNeedVirialNext = false;\n"
        "        bool mdModuleNeedHostX      = false;\n"
        "        mdModulesNotifiers_.simulationRunNotifier_.notify(\n"
        "                MDModulesStepWorkSignal{ step, &mdModuleNeedVirial, &mdModuleNeedHostX });\n"
        "        mdModulesNotifiers_.simulationRunNotifier_.notify(\n"
        "                MDModulesStepWorkSignal{ step + 1, &mdModuleNeedVirialNext, nullptr });\n\n"
        "        tensor orderNVvLocalEkin     = { { 0 } };\n"
        "        bool   haveOrderNVvLocalEkin = false;\n"
        "        tensor orderNLocalPres       = { { 0 } };\n"
        "        tensor orderNLocalVir        = { { 0 } };\n"
        "        bool   useOrderNLocalP       = false;\n\n"
        "        const bool bCalcEnerStep = do_per_step(step, outputControl.nstcalcenergy);\n"
        "        const bool bCalcVirCore  = [&]() -> bool\n"
        "        {\n"
        "            auto doPressureCoupling = [ir](int64_t s) -> bool\n"
        "            {\n"
        "                return ir->pressureCouplingOptions.epc != PressureCoupling::No\n"
        "                       && do_per_step(s, ir->pressureCouplingOptions.nstpcouple);\n"
        "            };\n"
        "            if (EI_VV(ir->eI) && (!bInitStep))\n"
        "            {\n"
        "                return bCalcEnerStep || needEnergyAndVirial || doPressureCoupling(step)\n"
        "                       || doPressureCoupling(step - 1);\n"
        "            }\n"
        "            else\n"
        "            {\n"
        "                return bCalcEnerStep || needEnergyAndVirial || doPressureCoupling(step);\n"
        "            }\n"
        "        }();\n\n"
        "        // When safe, decouple module-only virial steps from bGStat so each PP rank\n"
        "        // integrates its local pressure via Simpson 1/3 without per-step MPI_Allreduce.\n"
        "        const bool canDeferModuleVirial =\n"
        "                !bFirstStep && !fr_->haveBoxDeformation && (ir->cos_accel == 0.0_real)\n"
        "                && (!EI_VV(ir->eI) || (ir->eI == IntegrationAlgorithm::VV && !bTrotter))\n"
        "                && (EI_VV(ir->eI) || haveOrderNPrevHalfEkin);\n"
        "        // TODO(OCTP/GPU): GROMACS currently disables GPU force reduction (useGpuFBufferOps)\n"
        "        // and MD GPU Graphs on any computeVirial step, forcing full D2H copies of x, f, and\n"
        "        // v plus H2D upload of f. Moving atomic-virial and kinetic-energy tensor reductions\n"
        "        // into GROMACS's GPU force-reduction and UpdateConstrainGpu kernels would avoid\n"
        "        // those PCIe round-trips and keep viscosity sampling GPU-resident.\n"
        "        const bool bCalcVir = bCalcVirCore || mdModuleNeedVirial\n"
        "                              || (EI_VV(ir->eI) && !canDeferModuleVirial && mdModuleNeedVirialNext);\n\n"
        "        const bool bCalcEner = bCalcEnerStep || needEnergyAndVirial;\n\n"
        "        // bCalcEner is only here for when the last step is not a multiple of nstfep\n"
        "        const bool computeDHDL = ((ir->efep != FreeEnergyPerturbationType::No || ir->bSimTemp)\n"
        "                                  && (do_per_step(step, nstfep) || bCalcEner));\n\n"
        "        /* Do we need global communication ? */\n"
        "        const bool bGStat =\n"
        "                (bCalcVirCore || (mdModuleNeedVirial && !canDeferModuleVirial) || bCalcEner\n"
        "                 || bStopCM || do_per_step(step, nstglobalcomm)\n"
        "                 || (EI_VV(ir->eI) && inputrecNvtTrotter(ir) && do_per_step(step - 1, nstglobalcomm)));",
        "md.cpp:bCalcVir_bGStat",
    )

    s = replace_once(
        s,
        "        runScheduleWork_->stepWork = setupStepWorkload(legacyForceFlags,\n"
        "                                                       ir->mtsLevels,\n"
        "                                                       step,\n"
        "                                                       isCheckpointingStep,\n"
        "                                                       runScheduleWork_->domainWork,\n"
        "                                                       simulationWork,\n"
        "                                                       *ir);\n",
        "        runScheduleWork_->stepWork = setupStepWorkload(legacyForceFlags,\n"
        "                                                       ir->mtsLevels,\n"
        "                                                       step,\n"
        "                                                       isCheckpointingStep,\n"
        "                                                       runScheduleWork_->domainWork,\n"
        "                                                       simulationWork,\n"
        "                                                       *ir);\n"
        "        if (simulationWork.useGpuUpdate && mdModuleNeedHostX)\n"
        "        {\n"
        "            runScheduleWork_->stepWork.copyXFromGpuForIO = true;\n"
        "        }\n",
        "md.cpp:copyXFromGpuForIO",
    )

    s = replace_once(
        s,
        "        const bool needHalfStepKineticEnergy =\n"
        "                (!EI_VV(ir->eI) && (do_per_step(step + 1, nstglobalcomm) || step_rel + 1 == ir->nsteps));\n",
        "        const bool canDeferModuleVirialNext =\n"
        "                !fr_->haveBoxDeformation && (ir->cos_accel == 0.0_real) && !EI_VV(ir->eI);\n"
        "        const bool needHalfStepKineticEnergy =\n"
        "                (!EI_VV(ir->eI)\n"
        "                 && (do_per_step(step + 1, nstglobalcomm) || step_rel + 1 == ir->nsteps\n"
        "                     || (mdModuleNeedVirialNext && !canDeferModuleVirialNext)));\n",
        "md.cpp:needHalfStepKineticEnergy",
    )

    s = replace_once(
        s,
        "                        && !needHalfStepKineticEnergy && !runScheduleWork_->stepWork.copyXFromGpuForIO\n",
        "                        && !needHalfStepKineticEnergy && !mdModuleNeedVirialNext\n"
        "                        && !runScheduleWork_->stepWork.copyXFromGpuForIO\n",
        "md.cpp:canUseMdGpuGraphThisStep",
    )

    s = replace_once(
        s,
        "            do_md_trajectory_writing(fpLog_,\n"
        "                                     cr_,\n"
        "                                     nFile_,\n"
        "                                     fnm_,\n"
        "                                     step,\n"
        "                                     step_rel,\n"
        "                                     t,\n"
        "                                     ir,\n"
        "                                     state_,\n"
        "                                     stateGlobal_,\n"
        "                                     observablesHistory_,\n"
        "                                     topGlobal_,\n"
        "                                     fr_,\n"
        "                                     outf,\n"
        "                                     energyOutput,\n"
        "                                     bGStat ? ekind_ : nullptr,\n"
        "                                     f.view().force(),\n"
        "                                     virtualSites_,\n"
        "                                     isCheckpointingStep,\n"
        "                                     bRerunMD,\n"
        "                                     bLastStep,\n"
        "                                     mdrunOptions_.writeConfout);\n",
        "            if (isCheckpointingStep)\n"
        "            {\n"
        "                mdModulesNotifiers_.simulationRunNotifier_.notify(\n"
        "                        MDModulesPrepareCheckpointSignal{ cr_ });\n"
        "            }\n"
        "            do_md_trajectory_writing(fpLog_,\n"
        "                                     cr_,\n"
        "                                     nFile_,\n"
        "                                     fnm_,\n"
        "                                     step,\n"
        "                                     step_rel,\n"
        "                                     t,\n"
        "                                     ir,\n"
        "                                     state_,\n"
        "                                     stateGlobal_,\n"
        "                                     observablesHistory_,\n"
        "                                     topGlobal_,\n"
        "                                     fr_,\n"
        "                                     outf,\n"
        "                                     energyOutput,\n"
        "                                     bGStat ? ekind_ : nullptr,\n"
        "                                     f.view().force(),\n"
        "                                     virtualSites_,\n"
        "                                     isCheckpointingStep,\n"
        "                                     bRerunMD,\n"
        "                                     bLastStep,\n"
        "                                     mdrunOptions_.writeConfout);\n"
        "            if (EI_VV(ir->eI) && mdModuleNeedVirial && !bGStat)\n"
        "            {\n"
        "                computeOrderNLocalKineticEnergy(\n"
        "                        makeConstArrayRef(state_->v),\n"
        "                        *mdAtoms_,\n"
        "                        constArrayRefFromArray(ir->opts.nrdf, ir->opts.ngtc),\n"
        "                        orderNVvLocalEkin);\n"
        "                haveOrderNVvLocalEkin = true;\n"
        "            }\n"
        "            mdModulesNotifiers_.simulationRunNotifier_.notify(\n"
        "                    MDModulesCoordinatesReadySignal{ step,\n"
        "                                                     t,\n"
        "                                                     static_cast<bool>(bLastStep),\n"
        "                                                     state_->box,\n"
        "                                                     makeConstArrayRef(state_->x),\n"
        "                                                     *mdAtoms_,\n"
        "                                                     cr_ });\n",
        "md.cpp:do_md_trajectory_writing",
    )

    s = replace_once(
        s,
        "                if (bGStat || needHalfStepKineticEnergy || bDoReplEx)\n"
        "                {\n"
        "                    stateGpu->copyVelocitiesFromGpu(state_->v, AtomLocality::Local);\n"
        "                    stateGpu->waitVelocitiesReadyOnHost(AtomLocality::Local);\n"
        "                }\n"
        "            }\n\n"
        "            if (bGStat || needHalfStepKineticEnergy || doInterSimSignal)\n",
        "                const bool needLocalVForOrderN =\n"
        "                        !EI_VV(ir->eI)\n"
        "                        && ((mdModuleNeedVirial && !bGStat) || mdModuleNeedVirialNext);\n"
        "                if (bGStat || needHalfStepKineticEnergy || bDoReplEx || needLocalVForOrderN)\n"
        "                {\n"
        "                    stateGpu->copyVelocitiesFromGpu(state_->v, AtomLocality::Local);\n"
        "                    stateGpu->waitVelocitiesReadyOnHost(AtomLocality::Local);\n"
        "                }\n"
        "            }\n\n"
        "            if (!EI_VV(ir->eI) && ((mdModuleNeedVirial && !bGStat) || mdModuleNeedVirialNext))\n"
        "            {\n"
        "                tensor currHalfStepEkin = { { 0 } };\n"
        "                computeOrderNLocalKineticEnergy(\n"
        "                        makeConstArrayRef(state_->v),\n"
        "                        *mdAtoms_,\n"
        "                        constArrayRefFromArray(ir->opts.nrdf, ir->opts.ngtc),\n"
        "                        currHalfStepEkin);\n"
        "                if (mdModuleNeedVirial && !bGStat)\n"
        "                {\n"
        "                    GMX_RELEASE_ASSERT(\n"
        "                            haveOrderNPrevHalfEkin,\n"
        "                            \"Missing previous half-step kinetic energy for deferred Order-n pressure.\");\n"
        "                    Matrix3x3 localEkin =\n"
        "                            (createMatrix3x3FromLegacyMatrix(orderNPrevHalfStepEkin)\n"
        "                             + createMatrix3x3FromLegacyMatrix(currHalfStepEkin))\n"
        "                            * 0.5_real;\n"
        "                    m_add(force_vir, shake_vir, orderNLocalVir);\n"
        "                    Matrix3x3 localPresMat;\n"
        "                    calc_pres(fr_->pbcType,\n"
        "                              ir->nwall,\n"
        "                              lastbox,\n"
        "                              localEkin,\n"
        "                              createMatrix3x3FromLegacyMatrix(orderNLocalVir),\n"
        "                              &localPresMat);\n"
        "                    fillLegacyMatrix(localPresMat, orderNLocalPres);\n"
        "                    useOrderNLocalP = true;\n"
        "                }\n"
        "                if (mdModuleNeedVirialNext)\n"
        "                {\n"
        "                    copy_mat(currHalfStepEkin, orderNPrevHalfStepEkin);\n"
        "                    haveOrderNPrevHalfEkin = true;\n"
        "                }\n"
        "                else\n"
        "                {\n"
        "                    haveOrderNPrevHalfEkin = false;\n"
        "                }\n"
        "            }\n"
        "            else if (!EI_VV(ir->eI))\n"
        "            {\n"
        "                haveOrderNPrevHalfEkin = false;\n"
        "            }\n"
        "            else if (haveOrderNVvLocalEkin)\n"
        "            {\n"
        "                m_add(force_vir, shake_vir, orderNLocalVir);\n"
        "                Matrix3x3 localPresMat;\n"
        "                calc_pres(fr_->pbcType,\n"
        "                          ir->nwall,\n"
        "                          lastbox,\n"
        "                          createMatrix3x3FromLegacyMatrix(orderNVvLocalEkin),\n"
        "                          createMatrix3x3FromLegacyMatrix(orderNLocalVir),\n"
        "                          &localPresMat);\n"
        "                fillLegacyMatrix(localPresMat, orderNLocalPres);\n"
        "                useOrderNLocalP = true;\n"
        "            }\n\n"
        "            if (bGStat || needHalfStepKineticEnergy || doInterSimSignal)\n",
        "md.cpp:localOrderNPressure",
    )

    s = replace_once(
        s,
        "        if (bDoExpanded)\n"
        "        {\n"
        "            /* Have to do this part _after_ outputting the logfile and the edr file */\n",
        "        mdModulesNotifiers_.simulationRunNotifier_.notify(\n"
        "                MDModulesEndOfStepSignal{ step,\n"
        "                                          t,\n"
        "                                          static_cast<bool>(bLastStep),\n"
        "                                          !useOrderNLocalP,\n"
        "                                          bGStat || static_cast<bool>(bLastStep),\n"
        "                                          lastbox,\n"
        "                                          useOrderNLocalP ? orderNLocalPres : pres,\n"
        "                                          useOrderNLocalP ? orderNLocalVir : total_vir,\n"
        "                                          makeConstArrayRef(state_->x),\n"
        "                                          *mdAtoms_,\n"
        "                                          cr_ });\n"
        "        if (bDoExpanded)\n"
        "        {\n"
        "            /* Have to do this part _after_ outputting the logfile and the edr file */\n",
        "md.cpp:MDModulesEndOfStepSignal",
    )

    s = replace_once(
        s,
        "        if (bDoReplEx)\n"
        "        {\n"
        "            bExchanged =\n"
        "                    replica_exchange(fpLog_, cr_, ms_, repl_ex, stateGlobal_, enerd_, state_, step, t);\n"
        "        }\n",
        "        if (bDoReplEx)\n"
        "        {\n"
        "            bExchanged =\n"
        "                    replica_exchange(fpLog_, cr_, ms_, repl_ex, stateGlobal_, enerd_, state_, step, t);\n"
        "            if (bExchanged)\n"
        "            {\n"
        "                haveOrderNPrevHalfEkin = false;\n"
        "            }\n"
        "        }\n",
        "md.cpp:resetHalfStepEkinOnReplEx",
    )
    return s

def hook_modularsimulator_cpp(s: str) -> str:
    s = replace_once(
        s,
        '#include "gromacs/commandline/filenm.h"\n',
        '#include "gromacs/applied_forces/ordern/ordern_mdmodule.h"\n'
        '#include "gromacs/commandline/filenm.h"\n',
        "modularsimulator.cpp:include",
    )
    s = replace_once(
        s,
        "    reasonsForIncompatibility.appendIf(GMX_FAHCORE,\n"
        '                                       "GMX_FAHCORE not supported by the modular simulator.");\n',
        "    reasonsForIncompatibility.appendIf(GMX_FAHCORE,\n"
        '                                       "GMX_FAHCORE not supported by the modular simulator.");\n'
        "    reasonsForIncompatibility.appendIf(\n"
        "            orderNModuleIsActive(inputrec->params),\n"
        '            "OCTP Order-n sampling is not supported by the modular simulator.");\n',
        "modularsimulator.cpp:isInputCompatible",
    )
    return s

def hook_pleasecite_cpp(s: str) -> str:
    entry = (
        '        { "Jamali2019",\n'
        '          "S. H. Jamali, L. Wolff, T. M. Becker, M. de Groen, M. Ramdin, R. Hartkamp, "\n'
        '          "A. Bardow, T. J. H. Vlugt, O. A. Moultos",\n'
        '          "OCTP: A Tool for On-the-Fly Calculation of Transport Properties of Fluids with "\n'
        '          "the Order-n Algorithm in LAMMPS",\n'
        '          "J. Chem. Inf. Model.",\n'
        '          2019,\n'
        '          "10.1021/acs.jcim.8b00939" },\n'
    )
    return replace_once(
        s,
        "    };\n#define NSTR static_cast<int>(asize(citedb))\n",
        entry + "    };\n#define NSTR static_cast<int>(asize(citedb))\n",
        "pleasecite.cpp:citedb",
    )

hooked = [
    patch_from_backup("src/gromacs/applied_forces/CMakeLists.txt", hook_applied_forces_cmake),
    patch_from_backup("src/gromacs/mdrunutility/mdmodulesnotifiers.h", hook_notifiers_h),
    patch_from_backup("src/gromacs/mdrun/mdmodules.cpp", hook_mdmodules_cpp),
    patch_from_backup("src/gromacs/mdrun/md.cpp", hook_md_cpp),
    patch_from_backup("src/gromacs/modularsimulator/modularsimulator.cpp", hook_modularsimulator_cpp),
    patch_from_backup("src/gromacs/utility/pleasecite.cpp", hook_pleasecite_cpp),
]

special_rst = root / "docs/reference-manual/special/special.rst"
if special_rst.is_file():
    patch_from_backup(
        "docs/reference-manual/special/special.rst",
        lambda s: replace_once(s, "   fmm\n", "   fmm\n   ordern\n", "special.rst:toctree"),
    )

mdp_rst = root / "docs/user-guide/mdp-options.rst"
mdp_frag = octp_dir / "doc/mdp-options-ordern.rst"
if mdp_rst.is_file() and mdp_frag.is_file():
    frag_text = mdp_frag.read_text(encoding="utf-8").rstrip() + "\n\n\n"
    patch_from_backup(
        "docs/user-guide/mdp-options.rst",
        lambda s: replace_once(
            s,
            "User defined thingies\n^^^^^^^^^^^^^^^^^^^^^\n",
            frag_text + "User defined thingies\n^^^^^^^^^^^^^^^^^^^^^\n",
            "mdp-options.rst:mdp-ordern",
        ),
    )
PY

    {
        printf '%s\n' "${new[@]}"
        printf 'hooked:%s\n' \
            "src/gromacs/applied_forces/CMakeLists.txt" \
            "src/gromacs/mdrunutility/mdmodulesnotifiers.h" \
            "src/gromacs/mdrun/mdmodules.cpp" \
            "src/gromacs/mdrun/md.cpp" \
            "src/gromacs/modularsimulator/modularsimulator.cpp" \
            "src/gromacs/utility/pleasecite.cpp" \
            "docs/reference-manual/special/special.rst" \
            "docs/user-guide/mdp-options.rst"
    } > "$manifest"
}

octp_unsync() {
    local octp_default
    octp_default=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
    local root_default
    root_default=$(cd "$octp_default/../.." && pwd)/gromacs
    local root=${1:-${GROMACS_DIR:-$root_default}}

    for rel in \
        "src/gromacs/applied_forces/CMakeLists.txt" \
        "src/gromacs/mdrunutility/mdmodulesnotifiers.h" \
        "src/gromacs/mdrun/mdmodules.cpp" \
        "src/gromacs/mdrun/md.cpp" \
        "src/gromacs/modularsimulator/modularsimulator.cpp" \
        "src/gromacs/utility/pleasecite.cpp" \
        "docs/reference-manual/special/special.rst" \
        "docs/user-guide/mdp-options.rst"; do
        if [[ -f "$root/$rel.octp_orig" ]]; then
            mv -f "$root/$rel.octp_orig" "$root/$rel"
            echo "  restored $rel"
        fi
    done
    rm -rf "$root/src/gromacs/applied_forces/ordern" \
           "$root/docs/reference-manual/special/ordern.rst" \
           "$root/.octp_synced"
}

if [[ "${BASH_SOURCE[0]}" == "$0" ]]; then
    set -euo pipefail
    if [[ "${1:-}" == "--unsync" ]]; then
        shift
        octp_unsync "$@"
    else
        octp_sync "$@"
    fi
fi
