#include "gmxpre.h"

#include "ordern_mdmodule.h"

#include <cstdio>

#include <algorithm>
#include <memory>
#include <string>
#include <vector>

#include "gromacs/domdec/domdec.h"
#include "gromacs/mdrunutility/mdmodulesnotifiers.h"
#include "gromacs/mdtypes/commrec.h"
#include "gromacs/mdtypes/imdmodule.h"
#include "gromacs/mdtypes/imdpoptionprovider.h"
#include "gromacs/mdtypes/imdpoptionprovider_helpers.h"
#include "gromacs/mdtypes/imdoutputprovider.h"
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
    int         nb          = 15;
    int         nbe         = 20;
    int         nstpos      = 100;
    int         nstvisc     = 2;
    int         nstout      = 10000;
    std::string diffFile    = "selfdiffusivity.dat";
    std::string onsagerFile = "onsagercoefficient.dat";
    std::string elecFile    = "electricalconductivity.dat";
    std::string viscFile    = "viscosity.dat";
    std::string format      = "%g";

    bool isActive() const { return diffusivity || onsager || elecCond || viscosity; }
};

// Factory where colleagues can append custom IOrderNObservable implementations.
std::vector<std::unique_ptr<octp::IOrderNObservable>> createConfiguredObservables(const OrderNMdpSettings& cfg)
{
    std::vector<std::unique_ptr<octp::IOrderNObservable>> list;
    if (cfg.diffusivity)
    {
        list.push_back(std::make_unique<octp::DiffusivityObservable>(
                cfg.nstpos, cfg.nstout, cfg.diffFile, cfg.dxyz));
    }
    if (cfg.onsager)
    {
        list.push_back(std::make_unique<octp::OnsagerObservable>(
                cfg.nstpos, cfg.nstout, cfg.onsagerFile, cfg.dxyz));
    }
    if (cfg.elecCond)
    {
        list.push_back(std::make_unique<octp::ElectricalConductivityObservable>(
                cfg.nstpos, cfg.nstout, cfg.elecFile));
    }
    if (cfg.viscosity)
    {
        list.push_back(std::make_unique<octp::ViscosityObservable>(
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
        addMdpTransformFromString<int>(rules, &fromStdString<int>, mod, "nb");
        addMdpTransformFromString<int>(rules, &fromStdString<int>, mod, "nbe");
        addMdpTransformFromString<int>(rules, &fromStdString<int>, mod, "nstpos");
        addMdpTransformFromString<int>(rules, &fromStdString<int>, mod, "nstvisc");
        addMdpTransformFromString<int>(rules, &fromStdString<int>, mod, "nstout");
        addMdpTransformFromString<std::string>(rules, strId, mod, "diff-file");
        addMdpTransformFromString<std::string>(rules, strId, mod, "onsager-file");
        addMdpTransformFromString<std::string>(rules, strId, mod, "elec-file");
        addMdpTransformFromString<std::string>(rules, strId, mod, "visc-file");
        addMdpTransformFromString<std::string>(rules, strId, mod, "format");
    }

    void initMdpOptions(IOptionsContainerWithSections* options) override
    {
        auto sec = options->addSection(OptionSection(std::string(OrderNModuleInfo::sc_name).c_str()));
        sec.addOption(BooleanOption("diffusivity").store(&cfg_.diffusivity));
        sec.addOption(BooleanOption("onsager").store(&cfg_.onsager));
        sec.addOption(BooleanOption("elec-cond").store(&cfg_.elecCond));
        sec.addOption(BooleanOption("viscosity").store(&cfg_.viscosity));
        sec.addOption(BooleanOption("dxyz").store(&cfg_.dxyz));
        sec.addOption(IntegerOption("nb").store(&cfg_.nb));
        sec.addOption(IntegerOption("nbe").store(&cfg_.nbe));
        sec.addOption(IntegerOption("nstpos").store(&cfg_.nstpos));
        sec.addOption(IntegerOption("nstvisc").store(&cfg_.nstvisc));
        sec.addOption(IntegerOption("nstout").store(&cfg_.nstout));
        sec.addOption(StringOption("diff-file").store(&cfg_.diffFile));
        sec.addOption(StringOption("onsager-file").store(&cfg_.onsagerFile));
        sec.addOption(StringOption("elec-file").store(&cfg_.elecFile));
        sec.addOption(StringOption("visc-file").store(&cfg_.viscFile));
        sec.addOption(StringOption("format").store(&cfg_.format));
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
            addMdpOutputValue(builder, mod, "nb", cfg_.nb);
            addMdpOutputValue(builder, mod, "nbe", cfg_.nbe);
            addMdpOutputValue(builder, mod, "nstpos", cfg_.nstpos);
            addMdpOutputValue(builder, mod, "nstvisc", cfg_.nstvisc);
            addMdpOutputValue(builder, mod, "nstout", cfg_.nstout);
            addMdpOutputValue(builder, mod, "diff-file", cfg_.diffFile);
            addMdpOutputValue(builder, mod, "onsager-file", cfg_.onsagerFile);
            addMdpOutputValue(builder, mod, "elec-file", cfg_.elecFile);
            addMdpOutputValue(builder, mod, "visc-file", cfg_.viscFile);
            addMdpOutputValue(builder, mod, "format", cfg_.format);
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
                    if (cfg_.nb < 1 || cfg_.nbe < 2)
                    {
                        freqErrors->addError("ordern-nb must be >= 1 and ordern-nbe must be >= 2.");
                    }
                    if (cfg_.nstout <= 0)
                    {
                        freqErrors->addError("ordern-nstout must be > 0.");
                    }
                    if ((cfg_.diffusivity || cfg_.onsager || cfg_.elecCond)
                        && (cfg_.nstpos <= 0 || cfg_.nstout % cfg_.nstpos != 0))
                    {
                        freqErrors->addError(
                                "ordern-nstpos must be > 0 and must divide ordern-nstout.");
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
        notifiers->simulationSetupNotifier_.subscribe(
                [this](const EnsembleTemperature& temp)
                {
                    if (temp.constantEnsembleTemperature_.has_value())
                    {
                        ensembleTemp_ = temp.constantEnsembleTemperature_.value();
                    }
                });
        notifiers->simulationSetupNotifier_.subscribe([this](const MpiComm& comm)
                                                      { simComm_ = &comm; });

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
                        if (req.step >= obs->startStep()
                            && ((req.step - obs->startStep()) % obs->sampleEverySteps() == 0))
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

                    bool anyCoordObsThisStep = false;
                    for (const auto& obs : observables_)
                    {
                        if (!obs->needsVirial() && sig.step >= obs->startStep()
                            && ((sig.step - obs->startStep()) % obs->sampleEverySteps() == 0))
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
                    octp::OrderNStepContext stepCtx{ sig.step,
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
                        if (sig.step >= obs->startStep()
                            && ((sig.step - obs->startStep()) % obs->sampleEverySteps() == 0))
                        {
                            obs->sample(stepCtx);
                        }
                        if (sig.step > obs->startStep()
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

                    octp::OrderNStepContext stepCtx{ sig.step,
                                                     sig.time,
                                                     sig.box,
                                                     sig.pres,
                                                     sig.totalVirial,
                                                     sig.x,
                                                     sig.mdAtoms,
                                                     sig.cr,
                                                     sig.cr->commMyGroup,
                                                     tracker_.get() };

                    for (auto& obs : observables_)
                    {
                        if (!obs->needsVirial())
                        {
                            continue;
                        }
                        if (sig.step >= obs->startStep()
                            && ((sig.step - obs->startStep()) % obs->sampleEverySteps() == 0))
                        {
                            obs->sample(stepCtx);
                        }
                        if (sig.step > obs->startStep()
                            && ((sig.step % obs->outputEverySteps() == 0) || sig.isLastStep))
                        {
                            obs->writeOutput(&stepCtx);
                        }
                    }
                });
    }

    void initOutput(FILE* fplog, int /*nfile*/, const t_filenm /*fnm*/[], bool /*bAppendFiles*/, const gmx_output_env_t* /*oenv*/) override
    {
        if (!observables_.empty() && fplog != nullptr)
        {
            std::fprintf(fplog,
                         "\nOCTP Order-n module active (nb=%d, nbe=%d). Please cite:\n"
                         "  Jamali et al., J. Chem. Inf. Model. 2019, 59 (4), 1290-1294 "
                         "(DOI: 10.1021/acs.jcim.8b00939)\n\n",
                         cfg_.nb,
                         cfg_.nbe);
        }
    }

    void finishOutput() override {}

private:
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
            tracker_ = std::make_unique<octp::MoleculeTracker>();
            tracker_->init(*mtop_, pbcType_, ppComm, needDipoles);
            if (hasPendingTrackerTree_)
            {
                tracker_->readCheckpointOnMain(pendingTrackerTree_);
            }
            tracker_->broadcastCheckpoint(ppComm);
        }

        octp::OrderNSetupContext setupCtx{
            *mtop_, pbcType_, dt_, ensembleTemp_, cfg_.nb, cfg_.nbe, cfg_.format, ppComm, tracker_.get()
        };
        for (auto& obs : observables_)
        {
            obs->setup(setupCtx);
            obs->broadcastCheckpoint(ppComm);
        }

        initialized_ = true;
    }

    OrderNMdpSettings                                     cfg_;
    std::vector<std::unique_ptr<octp::IOrderNObservable>> observables_;
    std::unique_ptr<octp::MoleculeTracker>                tracker_;

    const gmx_mtop_t* mtop_         = nullptr;
    PbcType           pbcType_      = PbcType::Xyz;
    double            dt_           = 0.002;
    real              ensembleTemp_ = 0.0;
    const MpiComm*    simComm_      = nullptr;

    bool               initialized_           = false;
    bool               hasPendingTrackerTree_ = false;
    KeyValueTreeObject pendingTrackerTree_;
};

} // namespace

std::unique_ptr<IMDModule> OrderNModuleInfo::create()
{
    return std::make_unique<OrderNMDModule>();
}

} // namespace gmx
