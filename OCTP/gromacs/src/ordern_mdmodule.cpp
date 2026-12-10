/*
 * OCTP - On-the-fly Calculation of Transport Properties
 * Order-n module for GROMACS (https://www.gromacs.org/)
 *
 * This file is distributed under the GNU Lesser General Public License,
 * version 2.1 (LGPL-2.1). See the LICENSE file in the top-level OCTP
 * directory.
 */
/*! \internal \file
 * \brief Implements the GROMACS Order-n IMDModule.
 *
 * \ingroup module_applied_forces
 */
#include "gmxpre.h"

#include "ordern_mdmodule.h"

#include <cinttypes>
#include <cstdint>
#include <cmath>
#include <cstdio>

#include <algorithm>
#include <memory>
#include <string>
#include <vector>

#include "gromacs/domdec/domdec.h"
#include "gromacs/fileio/oenv.h"
#include "gromacs/fileio/warninp.h"
#include "gromacs/mdlib/gmx_omp_nthreads.h"
#include "gromacs/mdrunutility/mdmodulesnotifiers.h"
#include "gromacs/mdtypes/commrec.h"
#include "gromacs/mdtypes/imdmodule.h"
#include "gromacs/mdtypes/imdpoptionprovider.h"
#include "gromacs/mdtypes/imdpoptionprovider_helpers.h"
#include "gromacs/mdtypes/imdoutputprovider.h"
#include "gromacs/mdtypes/mdatoms.h"
#include "gromacs/options/basicoptions.h"
#include "gromacs/options/ioptionscontainerwithsections.h"
#include "gromacs/options/optionsection.h"
#include "gromacs/topology/topology.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/gmxassert.h"
#include "gromacs/utility/keyvaluetree.h"
#include "gromacs/utility/keyvaluetreebuilder.h"
#include "gromacs/utility/keyvaluetreetransform.h"
#include "gromacs/utility/logger.h"
#include "gromacs/utility/mpicomm.h"
#include "gromacs/utility/pleasecite.h"
#include "gromacs/utility/programcontext.h"
#include "gromacs/utility/real.h"
#include "gromacs/utility/strconvert.h"
#include "gromacs/utility/stringutil.h"

#include "molecule_tracker.h"
#include "observables_transport.h"
#include "ordern_observable.h"

namespace gmx
{

namespace
{

struct OrderNMdpSettings
{
    bool        diffusivity = false;
    bool        onsager     = false;
    bool        elecCond    = false;
    bool        viscosity   = false;
    bool        dxyz        = false;
    // Order-n blocks and elements per block: fixed, as in the OCTP LAMMPS plugin
    // (FixOrderN::ORDERN_NB, ORDERN_NBE), so both engines write the same lag grid.
    static constexpr int nb  = 15;
    static constexpr int nbe = 20;
    int64_t     start       = 0; // First MD step that is sampled, as start in LAMMPS fix ordern
    int         nstpos      = 100;
    int         nstvisc     = 2;
    int         nstout      = 10000;
    std::string diffFile    = "selfdiffusivity.xvg";
    std::string onsagerFile = "onsagercoefficient.xvg";
    std::string elecFile    = "electricalconductivity.xvg";
    std::string elecCharges = "";
    std::string viscFile    = "viscosity.xvg";
    std::string format      = "%g";
    std::string title       = ""; // Written as "#TITLE:" in the output headers when not empty

    bool isActive() const { return diffusivity || onsager || elecCond || viscosity; }
};

// Factory where colleagues can append custom IOrderNObservable implementations.
std::vector<std::unique_ptr<IOrderNObservable>> createConfiguredObservables(const OrderNMdpSettings& cfg)
{
    std::vector<std::unique_ptr<IOrderNObservable>> list;
    if (cfg.diffusivity)
    {
        list.push_back(std::make_unique<DiffusivityObservable>(
                cfg.nstpos, cfg.nstout, cfg.diffFile, cfg.dxyz));
    }
    if (cfg.onsager)
    {
        list.push_back(std::make_unique<OnsagerObservable>(
                cfg.nstpos, cfg.nstout, cfg.onsagerFile, cfg.dxyz));
    }
    if (cfg.elecCond)
    {
        list.push_back(std::make_unique<ElectricalConductivityObservable>(
                cfg.nstpos, cfg.nstout, cfg.elecFile, cfg.elecCharges));
    }
    if (cfg.viscosity)
    {
        list.push_back(std::make_unique<ViscosityObservable>(
                cfg.nstvisc, cfg.nstout, cfg.viscFile));
    }
    return list;
}

class OrderNMDModule final : public IMDModule, public IMdpOptionProvider, public IMDOutputProvider
{
public:
    IMdpOptionProvider* mdpOptionProvider() override { return this; }
    IMDOutputProvider*  outputProvider() override { return this; }
    void                initForceProviders(ForceProviders* /* forceProviders */) override {}

    void initMdpTransform(IKeyValueTreeTransformRules* rules) override
    {
        const auto strId = [](std::string s) { return s; };
        constexpr auto mod = OrderNModuleInfo::sc_name;

        addMdpTransformFromString<bool>(rules, &fromStdString<bool>, mod, "diffusivity");
        addMdpTransformFromString<bool>(rules, &fromStdString<bool>, mod, "onsager");
        addMdpTransformFromString<bool>(rules, &fromStdString<bool>, mod, "elec-cond");
        addMdpTransformFromString<bool>(rules, &fromStdString<bool>, mod, "viscosity");
        addMdpTransformFromString<bool>(rules, &fromStdString<bool>, mod, "dxyz");
        addMdpTransformFromString<std::int64_t>(rules, &fromStdString<std::int64_t>, mod, "start");
        addMdpTransformFromString<int>(rules, &fromStdString<int>, mod, "nstpos");
        addMdpTransformFromString<int>(rules, &fromStdString<int>, mod, "nstvisc");
        addMdpTransformFromString<int>(rules, &fromStdString<int>, mod, "nstout");
        addMdpTransformFromString<std::string>(rules, strId, mod, "diff-file");
        addMdpTransformFromString<std::string>(rules, strId, mod, "onsager-file");
        addMdpTransformFromString<std::string>(rules, strId, mod, "elec-file");
        addMdpTransformFromString<std::string>(rules, strId, mod, "elec-charges");
        addMdpTransformFromString<std::string>(rules, strId, mod, "visc-file");
        addMdpTransformFromString<std::string>(rules, strId, mod, "format");
        addMdpTransformFromString<std::string>(rules, strId, mod, "title");
    }

    void initMdpOptions(IOptionsContainerWithSections* options) override
    {
        auto sec = options->addSection(OptionSection(std::string(OrderNModuleInfo::sc_name).c_str()));
        sec.addOption(BooleanOption("diffusivity").store(&cfg_.diffusivity));
        sec.addOption(BooleanOption("onsager").store(&cfg_.onsager));
        sec.addOption(BooleanOption("elec-cond").store(&cfg_.elecCond));
        sec.addOption(BooleanOption("viscosity").store(&cfg_.viscosity));
        sec.addOption(BooleanOption("dxyz").store(&cfg_.dxyz));
        sec.addOption(Int64Option("start").store(&cfg_.start));
        sec.addOption(IntegerOption("nstpos").store(&cfg_.nstpos));
        sec.addOption(IntegerOption("nstvisc").store(&cfg_.nstvisc));
        sec.addOption(IntegerOption("nstout").store(&cfg_.nstout));
        sec.addOption(StringOption("diff-file").store(&cfg_.diffFile));
        sec.addOption(StringOption("onsager-file").store(&cfg_.onsagerFile));
        sec.addOption(StringOption("elec-file").store(&cfg_.elecFile));
        sec.addOption(StringOption("elec-charges").store(&cfg_.elecCharges));
        sec.addOption(StringOption("visc-file").store(&cfg_.viscFile));
        sec.addOption(StringOption("format").store(&cfg_.format));
        sec.addOption(StringOption("title").store(&cfg_.title));
    }

    void buildMdpOutput(KeyValueTreeObjectBuilder* builder) const override
    {
        constexpr auto mod = OrderNModuleInfo::sc_name;
        addMdpOutputComment(builder, mod, "empty-line", "");
        addMdpOutputComment(builder, mod, "header", "; OCTP on-the-fly Order-n transport properties");
        addMdpOutputValue(builder, mod, "diffusivity", cfg_.diffusivity);
        addMdpOutputValue(builder, mod, "onsager", cfg_.onsager);
        addMdpOutputValue(builder, mod, "elec-cond", cfg_.elecCond);
        addMdpOutputValue(builder, mod, "viscosity", cfg_.viscosity);
        if (cfg_.isActive())
        {
            addMdpOutputValue(builder, mod, "dxyz", cfg_.dxyz);
            addMdpOutputValue(builder, mod, "start", cfg_.start);
            addMdpOutputValue(builder, mod, "nstpos", cfg_.nstpos);
            addMdpOutputValue(builder, mod, "nstvisc", cfg_.nstvisc);
            addMdpOutputValue(builder, mod, "nstout", cfg_.nstout);
            addMdpOutputValue(builder, mod, "diff-file", cfg_.diffFile);
            addMdpOutputValue(builder, mod, "onsager-file", cfg_.onsagerFile);
            addMdpOutputValue(builder, mod, "elec-file", cfg_.elecFile);
            addMdpOutputValue(builder, mod, "elec-charges", cfg_.elecCharges);
            addMdpOutputValue(builder, mod, "visc-file", cfg_.viscFile);
            addMdpOutputValue(builder, mod, "format", cfg_.format);
            addMdpOutputValue(builder, mod, "title", cfg_.title);
        }
    }

    void subscribeToPreProcessingNotifications(MDModulesNotifiers* notifiers) override
    {
        if (!cfg_.isActive())
        {
            return;
        }
        notifiers->preProcessingNotifier_.subscribe(
                [this](EnergyCalculationFrequencyErrors* freqErrors)
                {
                    if (cfg_.nstout <= 0)
                    {
                        freqErrors->addError("ordern-nstout must be > 0.");
                    }
                    if (cfg_.start < 0)
                    {
                        freqErrors->addError("ordern-start must be >= 0.");
                    }
                    if ((cfg_.diffusivity || cfg_.onsager || cfg_.elecCond) && cfg_.nstpos > 0
                        && cfg_.start % cfg_.nstpos != 0)
                    {
                        freqErrors->addError("ordern-nstpos must divide ordern-start.");
                    }
                    if (!isValidFloatFormat(cfg_.format))
                    {
                        freqErrors->addError(
                                "ordern-format must be a single C printf floating-point specifier "
                                "(e.g. %g, %.10g, %.6e).");
                    }
                    if (cfg_.viscosity && cfg_.nstvisc > 0 && cfg_.start % (2 * cfg_.nstvisc) != 0)
                    {
                        freqErrors->addError(
                                "2 * ordern-nstvisc must divide ordern-start (Simpson 1/3 rule).");
                    }
                    if ((cfg_.diffusivity || cfg_.onsager || cfg_.elecCond)
                        && (cfg_.nstpos <= 0 || cfg_.nstout % cfg_.nstpos != 0))
                    {
                        freqErrors->addError(
                                "ordern-nstpos must be > 0 and must divide ordern-nstout.");
                    }
                    if (cfg_.elecCond)
                    {
                        std::vector<ElecChargeOverride> overrides;
                        const std::string err = parseElecChargeOverrides(cfg_.elecCharges, &overrides);
                        if (!err.empty())
                        {
                            freqErrors->addError(err);
                        }
                    }
                    if (cfg_.viscosity)
                    {
                        if (cfg_.nstvisc <= 0 || cfg_.nstout % (2 * cfg_.nstvisc) != 0)
                        {
                            freqErrors->addError(
                                    "ordern-nstvisc must be > 0 and 2 * ordern-nstvisc must divide "
                                    "ordern-nstout (Simpson 1/3 rule).");
                        }
                    }
                });
        if (cfg_.elecCond)
        {
            notifiers->preProcessingNotifier_.subscribe(
                    [this](WarningHandler* wi) { preprocWarn_ = wi; });
            notifiers->preProcessingNotifier_.subscribe(
                    [this](gmx_mtop_t* mtop)
                    {
                        if (mtop == nullptr || preprocWarn_ == nullptr)
                        {
                            return;
                        }
                        std::vector<ElecChargeOverride> overrides;
                        if (!parseElecChargeOverrides(cfg_.elecCharges, &overrides).empty())
                        {
                            return; // Syntax error already reported via freqErrors
                        }
                        const std::string err = validateElecChargesForTopology(*mtop, overrides);
                        if (!err.empty())
                        {
                            preprocWarn_->addError(err);
                        }
                    });
        }
    }

    void subscribeToSimulationSetupNotifications(MDModulesNotifiers* notifiers) override
    {
        observables_ = createConfiguredObservables(cfg_);
        if (observables_.empty())
        {
            return;
        }

        notifiers->simulationSetupNotifier_.subscribe([this](const gmx_mtop_t& mtop)
                                                      { mtop_ = &mtop; });
        notifiers->simulationSetupNotifier_.subscribe([this](const PbcType& pbc)
                                                      { pbcType_ = pbc; });
        notifiers->simulationSetupNotifier_.subscribe([this](const SimulationTimeStep& ts)
                                                      { dt_ = ts.delta_t; });

        notifiers->checkpointingNotifier_.subscribe(
                [this](MDModulesWriteCheckpointData ckpt)
                {
                    if (!initialized_)
                    {
                        return;
                    }
                    if (tracker_ != nullptr)
                    {
                        auto sub = ckpt.builder_.addObject("ordern-tracker");
                        tracker_->writeCheckpoint(sub);
                    }
                    for (const auto& obs : observables_)
                    {
                        auto sub = ckpt.builder_.addObject("ordern-obs-" + obs->id());
                        obs->writeCheckpoint(sub);
                    }
                });

        notifiers->checkpointingNotifier_.subscribe(
                [this](MDModulesCheckpointReadingDataOnMain ckpt)
                {
                    if (ckpt.checkpointedData_.keyExists("ordern-tracker"))
                    {
                        pendingTrackerTree_ = ckpt.checkpointedData_["ordern-tracker"].asObject();
                        hasPendingTrackerTree_ = true;
                    }
                    for (auto& obs : observables_)
                    {
                        const std::string key = "ordern-obs-" + obs->id();
                        if (ckpt.checkpointedData_.keyExists(key))
                        {
                            obs->readCheckpointOnMain(ckpt.checkpointedData_[key].asObject());
                        }
                    }
                });
    }

    void subscribeToSimulationRunNotifications(MDModulesNotifiers* notifiers) override
    {
        if (observables_.empty())
        {
            return;
        }

        notifiers->simulationRunNotifier_.subscribe(
                [this](const MDModulesStepWorkSignal& req)
                {
                    for (const auto& obs : observables_)
                    {
                        if (isSampleStep(*obs, req.step))
                        {
                            if (obs->needsVirial() && req.needVirial != nullptr)
                            {
                                *req.needVirial = true;
                            }
                            if (obs->needsHostCoordinates() && req.needHostX != nullptr)
                            {
                                *req.needHostX = true;
                            }
                        }
                    }
                });

        notifiers->simulationRunNotifier_.subscribe(
                [this](const MDModulesPrepareCheckpointSignal& sig)
                {
                    ensureInitialized(sig.cr);
                    const MpiComm& ppComm = sig.cr->commMyGroup;
                    if (tracker_ != nullptr)
                    {
                        tracker_->prepareCheckpoint(ppComm);
                    }
                    for (auto& obs : observables_)
                    {
                        obs->prepareCheckpoint(ppComm);
                    }
                });

        notifiers->simulationRunNotifier_.subscribe(
                [this](const MDModulesCoordinatesReadySignal& sig)
                {
                    ensureInitialized(sig.cr);
                    checkConstantVolume(sig.box, sig.step);

                    bool anyCoordObsThisStep = false;
                    for (const auto& obs : observables_)
                    {
                        if (!obs->needsVirial() && isSampleStep(*obs, sig.step))
                        {
                            anyCoordObsThisStep = true;
                            break;
                        }
                    }
                    if (!anyCoordObsThisStep && !sig.isLastStep)
                    {
                        return;
                    }

                    if (anyCoordObsThisStep && tracker_ != nullptr)
                    {
                        tracker_->updateAtStep(
                                sig.step, sig.box, sig.x, sig.mdAtoms, sig.cr, sig.cr->commMyGroup);
                    }

                    tensor zeroMat = { { 0 } };
                    OrderNStepContext stepCtx{ sig.step,
                                                     sig.time,
                                                     sig.box,
                                                     zeroMat,
                                                     zeroMat,
                                                     sig.x,
                                                     sig.mdAtoms,
                                                     sig.cr,
                                                     sig.cr->commMyGroup,
                                                     tracker_.get() };

                    for (auto& obs : observables_)
                    {
                        if (obs->needsVirial())
                        {
                            continue;
                        }
                        if (isSampleStep(*obs, sig.step))
                        {
                            obs->sample(stepCtx);
                        }
                        if (sig.step > cfg_.start
                            && ((sig.step % obs->outputEverySteps() == 0) || sig.isLastStep))
                        {
                            obs->writeOutput(&stepCtx);
                        }
                    }
                });

        notifiers->simulationRunNotifier_.subscribe(
                [this](const MDModulesEndOfStepSignal& sig)
                {
                    ensureInitialized(sig.cr);
                    checkConstantVolume(sig.box, sig.step);

                    OrderNStepContext stepCtx{ sig.step,
                                                     sig.time,
                                                     sig.box,
                                                     sig.pres,
                                                     sig.totalVirial,
                                                     sig.x,
                                                     sig.mdAtoms,
                                                     sig.cr,
                                                     sig.cr->commMyGroup,
                                                     tracker_.get(),
                                                     sig.pressureIsGlobal };

                    for (auto& obs : observables_)
                    {
                        if (!obs->needsVirial())
                        {
                            continue;
                        }
                        if (isSampleStep(*obs, sig.step))
                        {
                            obs->sample(stepCtx);
                        }
                        if (sig.canFlush)
                        {
                            obs->flush(stepCtx.ppComm);
                        }
                        if (sig.step > cfg_.start
                            && ((sig.step % obs->outputEverySteps() == 0) || sig.isLastStep))
                        {
                            obs->writeOutput(&stepCtx);
                        }
                    }
                });
    }

    void initOutput(FILE* fplog, int /*nfile*/, const t_filenm /*fnm*/[], bool /*bAppendFiles*/, const gmx_output_env_t* oenv) override
    {
        // Called on the main rank, which writes the output files: they follow mdrun -xvg.
        oenv_ = oenv;
        if (!observables_.empty() && fplog != nullptr)
        {
            std::fprintf(fplog, "\nOCTP Order-n module active (nb=%d, nbe=%d).\n", cfg_.nb, cfg_.nbe);
            please_cite(fplog, "Jamali2019");
        }
    }

    void finishOutput() override {}

private:
    //! Sample steps are ordern-start and every sampleEverySteps() after it (start in LAMMPS fix ordern).
    bool isSampleStep(const IOrderNObservable& obs, int64_t step) const
    {
        return step >= cfg_.start && (step - cfg_.start) % obs.sampleEverySteps() == 0;
    }

    /*! \brief Stops the run if the box volume changes (pressure coupling or deform).
     *
     * The Einstein-Helfand MSDs of the order-n correlator assume a fixed box, so only NVE or
     * NVT (any thermostat) runs are supported. The box is identical on all ranks, so every
     * rank throws consistently. With -cpi the box is restored from the checkpoint, so the
     * reference taken at the first sample after (re)start is sufficient.
     */
    void checkConstantVolume(const matrix box, int64_t step)
    {
        // GROMACS boxes are lower triangular: volume = product of the diagonal
        const double volume = static_cast<double>(box[XX][XX]) * box[YY][YY] * box[ZZ][ZZ];
        if (referenceVolume_ <= 0.0)
        {
            referenceVolume_ = volume;
            return;
        }
        if (std::fabs(volume - referenceVolume_) > 10.0 * GMX_REAL_EPS * referenceVolume_)
        {
            GMX_THROW(InconsistentInputError(formatString(
                    "The Order-n transport module requires a constant box volume (NVE or NVT "
                    "ensemble), but the box volume changed from %.10g to %.10g nm^3 at step %" PRId64
                    ". Disable pressure coupling (pcoupl = no) and box deformation (deform) for "
                    "the production run, or disable the ordern-* observables.",
                    referenceVolume_,
                    volume,
                    step)));
        }
    }

    void ensureInitialized(const t_commrec* cr)
    {
        if (initialized_)
        {
            return;
        }
        GMX_RELEASE_ASSERT(mtop_ != nullptr && cr != nullptr,
                           "OrderNMDModule missing topology or commrec at first simulation step.");

        const MpiComm& ppComm = cr->commMyGroup;
        bool           needTracker = false;
        bool           needDipoles = false;
        for (const auto& obs : observables_)
        {
            needTracker = needTracker || obs->needsMoleculeTracker();
            needDipoles = needDipoles || obs->needsMolecularDipoles();
        }

        if (needTracker)
        {
            tracker_ = std::make_unique<MoleculeTracker>();
            tracker_->init(*mtop_, pbcType_, ppComm, needDipoles);
            if (hasPendingTrackerTree_)
            {
                tracker_->readCheckpointOnMain(pendingTrackerTree_);
            }
            tracker_->broadcastCheckpoint(ppComm);
        }

        if (oenv_ == nullptr)
        {
            // No mdrun output environment (non-main rank or API use): default xmgrace format
            gmx_output_env_t* oenv = nullptr;
            output_env_init(&oenv, getProgramContext(), TimeUnit::Picoseconds, false, XvgFormat::Xmgrace, 0);
            fallbackOenv_.reset(oenv);
            oenv_ = oenv;
        }

        OrderNSetupContext setupCtx{ *mtop_,      pbcType_, dt_,           cfg_.nb, cfg_.nbe, cfg_.format,
                                     cfg_.title, ppComm,   tracker_.get(), oenv_ };
        for (auto& obs : observables_)
        {
            obs->setup(setupCtx);
            obs->broadcastCheckpoint(ppComm);
        }

        initialized_ = true;
    }

    OrderNMdpSettings                                     cfg_;
    std::vector<std::unique_ptr<IOrderNObservable>> observables_;
    std::unique_ptr<MoleculeTracker>                tracker_;

    const gmx_mtop_t* mtop_        = nullptr;
    PbcType           pbcType_     = PbcType::Xyz;
    double            dt_          = 0.002;
    WarningHandler*   preprocWarn_ = nullptr;
    //! mdrun output environment for the xvg output files (from initOutput, else fallbackOenv_)
    const gmx_output_env_t* oenv_ = nullptr;
    struct OenvDeleter
    {
        void operator()(gmx_output_env_t* oenv) const { output_env_done(oenv); }
    };
    std::unique_ptr<gmx_output_env_t, OenvDeleter> fallbackOenv_;
    //! Box volume (nm^3) at the first sample of this run; must stay constant.
    double referenceVolume_ = 0.0;

    bool               initialized_           = false;
    bool               hasPendingTrackerTree_ = false;
    KeyValueTreeObject pendingTrackerTree_;
};

} // namespace

void computeOrderNLocalKineticEnergy(ArrayRef<const RVec> v,
                                     const MDAtoms&       mdAtoms,
                                     ArrayRef<const real> tcGroupNrdf,
                                     tensor               outEkin)
{
    const int nthread = std::max(1, gmx_omp_nthreads_get(ModuleMultiThread::Update));
    std::vector<double> threadSums(static_cast<std::size_t>(nthread) * DIM * DIM, 0.0);

#pragma omp parallel for num_threads(nthread) schedule(static)
    for (int th = 0; th < nthread; ++th)
    {
        const int start = (th * mdAtoms.numHomeAtoms) / nthread;
        const int end   = ((th + 1) * mdAtoms.numHomeAtoms) / nthread;
        double*   sum   = threadSums.data() + static_cast<std::size_t>(th) * DIM * DIM;
        int       gt    = 0;
        for (int n = start; n < end; ++n)
        {
            if (!mdAtoms.cTC.empty())
            {
                gt = mdAtoms.cTC[n];
            }
            if (!tcGroupNrdf.empty() && tcGroupNrdf[gt] <= 0)
            {
                continue;
            }
            const double     hm = 0.5 * static_cast<double>(mdAtoms.massT[n]);
            const gmx::RVec& vn = v[n];
            for (int m = 0; m < DIM; ++m)
            {
                for (int d = 0; d < DIM; ++d)
                {
                    sum[m * DIM + d] += hm * static_cast<double>(vn[m]) * static_cast<double>(vn[d]);
                }
            }
        }
    }

    for (int m = 0; m < DIM; ++m)
    {
        for (int d = 0; d < DIM; ++d)
        {
            double total = 0.0;
            for (int th = 0; th < nthread; ++th)
            {
                total += threadSums[static_cast<std::size_t>(th) * DIM * DIM + m * DIM + d];
            }
            outEkin[m][d] = static_cast<real>(total);
        }
    }
}

bool orderNModuleIsActive(const KeyValueTreeObject* params)
{
    if (params == nullptr)
    {
        return false;
    }
    const KeyValueTreeObject* root = params;
    if (root->keyExists("applied-forces"))
    {
        root = &(*root)["applied-forces"].asObject();
    }
    const std::string mod(OrderNModuleInfo::sc_name);
    if (!root->keyExists(mod))
    {
        return false;
    }
    const auto& sec = (*root)[mod].asObject();
    for (const char* key : { "diffusivity", "onsager", "elec-cond", "viscosity" })
    {
        if (sec.keyExists(key) && sec[key].cast<bool>())
        {
            return true;
        }
    }
    return false;
}

std::unique_ptr<IMDModule> OrderNModuleInfo::create()
{
    return std::make_unique<OrderNMDModule>();
}

} // namespace gmx
