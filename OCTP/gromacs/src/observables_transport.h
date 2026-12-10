/*
 * OCTP - On-the-fly Calculation of Transport Properties
 * Order-n module for GROMACS (https://www.gromacs.org/)
 *
 * This file is distributed under the GNU Lesser General Public License,
 * version 2.1 (LGPL-2.1). See the LICENSE file in the top-level OCTP
 * directory.
 */
/*! \internal \file
 * \brief Declares built-in GROMACS Order-n transport observables.
 *
 * \ingroup module_applied_forces
 */
#ifndef GMX_APPLIED_FORCES_ORDERN_OBSERVABLES_TRANSPORT_H
#define GMX_APPLIED_FORCES_ORDERN_OBSERVABLES_TRANSPORT_H

#include <array>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "ordern_observable.h"
#include "ordern_sampler.h"

namespace gmx
{

// One entry of ordern-elec-charges: molecule type `name` enters the electrical-conductivity
// dipole as a fixed, non-polarizable point charge `charge` at its center of mass (0 leaves the
// type out). Types not listed enter with their real dipole from the current atom charges.
struct ElecChargeOverride
{
    std::string name;
    double      charge = 0.0;
};

//! Parses ordern-elec-charges ("SOL 0 NA 1 CL -1"); returns empty string on success, else error.
std::string parseElecChargeOverrides(const std::string& text, std::vector<ElecChargeOverride>* out);

//! Validates ordern-elec-charges against a topology (molecule names and net neutrality).
std::string validateElecChargesForTopology(const gmx_mtop_t&                      mtop,
                                           const std::vector<ElecChargeOverride>& overrides);

//! Returns true if fmt is a single printf floating-point specifier (e.g. "%g", "%.10g", "%.6e").
bool isValidFloatFormat(const std::string& fmt);

class DiffusivityObservable final : public IOrderNObservable
{
public:
    DiffusivityObservable(int64_t sampleEvery, int64_t outputEvery, std::string filename, bool writeXyz);

    std::string id() const override { return "diffusivity"; }
    int64_t     sampleEverySteps() const override { return sampleEvery_; }
    int64_t     outputEverySteps() const override { return outputEvery_; }
    bool        needsHostCoordinates() const override { return true; }
    bool        needsMoleculeTracker() const override { return true; }

    void setup(const OrderNSetupContext& ctx) override;
    void sample(const OrderNStepContext& ctx) override;
    void writeOutput(const OrderNStepContext* ctx) override;

    void prepareCheckpoint(const gmx::MpiComm& ppComm) override;
    void writeCheckpoint(gmx::KeyValueTreeObjectBuilder builder) const override;
    void readCheckpointOnMain(const gmx::KeyValueTreeObject& tree) override;
    void broadcastCheckpoint(const gmx::MpiComm& ppComm) override;

private:
    int64_t                        sampleEvery_ = 100;
    int64_t                        outputEvery_ = 10000;
    std::string                    filename_;
    bool                           writeXyz_    = false;
    std::string                    numFormat_   = " %g";
    std::string                    title_;
    const gmx_output_env_t*        oenv_        = nullptr;
    const MoleculeTracker*         tracker_     = nullptr;
    std::unique_ptr<OrderNSampler> sampler_;

    bool                hasPendingCkpt_ = false;
    OrderNSamplerState  pendingBaseCkpt_;
    std::vector<double> pendingGlobalOldint_;
    std::vector<double> pendingGlobalRint_;
    std::vector<double> pendingGlobalSamp_;

    std::vector<int64_t> stagedInts_;
    std::vector<double>  stagedNsamp_;
    std::vector<double>  stagedGlobalOldint_;
    std::vector<double>  stagedGlobalRint_;
    std::vector<double>  stagedGlobalSamp_;
};

class OnsagerObservable final : public IOrderNObservable
{
public:
    OnsagerObservable(int64_t sampleEvery, int64_t outputEvery, std::string filename, bool writeXyz);

    std::string id() const override { return "onsager"; }
    int64_t     sampleEverySteps() const override { return sampleEvery_; }
    int64_t     outputEverySteps() const override { return outputEvery_; }
    bool        needsHostCoordinates() const override { return true; }
    bool        needsMoleculeTracker() const override { return true; }

    void setup(const OrderNSetupContext& ctx) override;
    void sample(const OrderNStepContext& ctx) override;
    void writeOutput(const OrderNStepContext* ctx) override;

    void writeCheckpoint(gmx::KeyValueTreeObjectBuilder builder) const override;
    void readCheckpointOnMain(const gmx::KeyValueTreeObject& tree) override;
    void broadcastCheckpoint(const gmx::MpiComm& ppComm) override;

private:
    int64_t                        sampleEvery_ = 100;
    int64_t                        outputEvery_ = 10000;
    std::string                    filename_;
    bool                           writeXyz_    = false;
    std::string                    numFormat_   = " %g";
    std::string                    title_;
    const gmx_output_env_t*        oenv_        = nullptr;
    double                         sumVolume_   = 0.0;
    int64_t                        numVolume_   = 0;
    const MoleculeTracker*         tracker_     = nullptr;
    std::unique_ptr<OrderNSampler> sampler_;
    std::vector<double>            localSpeciesCom_;
    std::vector<double>            globalSpeciesCom_;

    bool               hasPendingCkpt_ = false;
    OrderNSamplerState pendingCkpt_;
    double             pendingSumV_    = 0.0;
    int64_t            pendingNumV_    = 0;
};

class ElectricalConductivityObservable final : public IOrderNObservable
{
public:
    ElectricalConductivityObservable(int64_t     sampleEvery,
                                     int64_t     outputEvery,
                                     std::string filename,
                                     std::string chargeOverrides = "");

    std::string id() const override { return "elec-cond"; }
    int64_t     sampleEverySteps() const override { return sampleEvery_; }
    int64_t     outputEverySteps() const override { return outputEvery_; }
    bool        needsHostCoordinates() const override { return true; }
    bool        needsMoleculeTracker() const override { return true; }
    bool        needsMolecularDipoles() const override { return true; }

    void setup(const OrderNSetupContext& ctx) override;
    void sample(const OrderNStepContext& ctx) override;
    void writeOutput(const OrderNStepContext* ctx) override;

    void writeCheckpoint(gmx::KeyValueTreeObjectBuilder builder) const override;
    void readCheckpointOnMain(const gmx::KeyValueTreeObject& tree) override;
    void broadcastCheckpoint(const gmx::MpiComm& ppComm) override;

private:
    int64_t                        sampleEvery_ = 100;
    int64_t                        outputEvery_ = 10000;
    std::string                    filename_;
    std::string                    numFormat_   = " %g";
    std::string                    title_;
    const gmx_output_env_t*        oenv_        = nullptr;
    double                         sumVolume_   = 0.0;
    int64_t                        numVolume_   = 0;
    const MoleculeTracker*         tracker_     = nullptr;
    std::unique_ptr<OrderNSampler> sampler_;

    // ordern-elec-charges, and per species whether it has a fixed charge, and which:
    std::vector<ElecChargeOverride> chargeOverrides_;
    std::vector<char>               speciesFixed_;
    std::vector<double>             speciesFixedCharge_;
    std::string                     chargesHeader_;

    bool               hasPendingCkpt_ = false;
    OrderNSamplerState pendingCkpt_;
    double             pendingSumV_    = 0.0;
    int64_t            pendingNumV_    = 0;
};

class ViscosityObservable final : public IOrderNObservable
{
public:
    ViscosityObservable(int64_t sampleEvery, int64_t outputEvery, std::string filename);

    std::string id() const override { return "viscosity"; }
    int64_t     sampleEverySteps() const override { return sampleEvery_; }
    int64_t     outputEverySteps() const override { return outputEvery_; }
    bool        needsVirial() const override { return true; }

    void setup(const OrderNSetupContext& ctx) override;
    void sample(const OrderNStepContext& ctx) override;
    void flush(const gmx::MpiComm& ppComm) override;
    void writeOutput(const OrderNStepContext* ctx) override;

    void prepareCheckpoint(const gmx::MpiComm& ppComm) override;
    void writeCheckpoint(gmx::KeyValueTreeObjectBuilder builder) const override;
    void readCheckpointOnMain(const gmx::KeyValueTreeObject& tree) override;
    void broadcastCheckpoint(const gmx::MpiComm& ppComm) override;

private:
    static constexpr int         c_numChannels       = 10;
    static constexpr std::size_t c_maxBufferedPanels = 256;

    int64_t                        sampleEvery_ = 2;
    int64_t                        outputEvery_ = 10000;
    double                         dt_          = 0.002;
    std::string                    filename_;
    std::string                    numFormat_   = " %g";
    std::string                    title_;
    const gmx_output_env_t*        oenv_        = nullptr;

    // Per-PP-rank local Simpson 1/3 integration state (linear across ranks; reduced in batches).
    int64_t                            localIcount_         = -1;
    std::array<double, c_numChannels>  localSimpf0_         = {};
    std::array<double, c_numChannels>  localSimpf1_         = {};
    double                             localPendingSumP_    = 0.0;
    int64_t                            localPendingSamples_ = 0;
    std::vector<double>                pendingIncrements_;

    // Main-rank running integral, averages, and Order-n correlator.
    std::array<double, c_numChannels>  globalRint_ = {};
    double                             sumP_       = 0.0;
    double                             sumVolume_  = 0.0;
    int64_t                            numP_       = 0;
    std::unique_ptr<OrderNSampler>     sampler_;

    // Staged global Simpson boundary values filled collectively in prepareCheckpoint().
    std::array<double, c_numChannels>  stagedGlobalSimpf0_ = {};
    std::array<double, c_numChannels>  stagedGlobalSimpf1_ = {};

    bool                               hasPendingCkpt_ = false;
    OrderNSamplerState                 pendingCkpt_;
    int64_t                            pendingIcount_  = -1;
    std::array<double, c_numChannels>  pendingRint_    = {};
    std::array<double, c_numChannels>  pendingSimpf0_  = {};
    std::array<double, c_numChannels>  pendingSimpf1_  = {};
    double                             pendingSumP_    = 0.0;
    double                             pendingSumV_    = 0.0;
    int64_t                            pendingNumP_    = 0;
};

} // namespace gmx

#endif // GMX_APPLIED_FORCES_ORDERN_OBSERVABLES_TRANSPORT_H
