/*
 * OCTP - On-the-fly Calculation of Transport Properties
 * Order-n module for GROMACS (https://www.gromacs.org/)
 *
 * This file is distributed under the GNU Lesser General Public License,
 * version 2.1 (LGPL-2.1). See the LICENSE file in the top-level OCTP
 * directory.
 */
/*
 * Built-in GROMACS transport observables built on the decoupled OrderNSampler:
 *   - DiffusivityObservable            (selfdiffusivity.dat)
 *   - OnsagerObservable                (onsagercoefficient.dat)
 *   - ElectricalConductivityObservable (electricalconductivity.dat)
 *   - ViscosityObservable              (viscosity.dat)
 */
#ifndef OCTP_GROMACS_OBSERVABLES_TRANSPORT_H
#define OCTP_GROMACS_OBSERVABLES_TRANSPORT_H

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "ordern_observable.h"
#include "ordern_sampler.h"

namespace gmx
{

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
    const MoleculeTracker*         tracker_     = nullptr;
    std::unique_ptr<OrderNSampler> sampler_;

    bool                hasPendingCkpt_ = false;
    OrderNSamplerState  pendingBaseCkpt_;
    std::vector<double> pendingGlobalOldint_;
    std::vector<double> pendingGlobalRint_;
    std::vector<double> pendingGlobalSamp_;
    std::vector<double> pendingGlobalZeroSum_;

    std::vector<int64_t> stagedInts_;
    std::vector<double>  stagedNsamp_;
    std::vector<double>  stagedGlobalOldint_;
    std::vector<double>  stagedGlobalRint_;
    std::vector<double>  stagedGlobalSamp_;
    std::vector<double>  stagedGlobalZeroSum_;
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
    ElectricalConductivityObservable(int64_t sampleEvery, int64_t outputEvery, std::string filename);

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
    double                         sumVolume_   = 0.0;
    int64_t                        numVolume_   = 0;
    const MoleculeTracker*         tracker_     = nullptr;
    std::unique_ptr<OrderNSampler> sampler_;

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
    void writeOutput(const OrderNStepContext* ctx) override;

    void writeCheckpoint(gmx::KeyValueTreeObjectBuilder builder) const override;
    void readCheckpointOnMain(const gmx::KeyValueTreeObject& tree) override;
    void broadcastCheckpoint(const gmx::MpiComm& ppComm) override;

private:
    int64_t                        sampleEvery_ = 2;
    int64_t                        outputEvery_ = 10000;
    std::string                    filename_;
    std::string                    numFormat_   = " %g";
    double                         sumP_        = 0.0;
    double                         sumVolume_   = 0.0;
    int64_t                        numP_        = 0;
    std::unique_ptr<OrderNSampler> sampler_;

    bool               hasPendingCkpt_ = false;
    OrderNSamplerState pendingCkpt_;
    double             pendingSumP_    = 0.0;
    double             pendingSumV_    = 0.0;
    int64_t            pendingNumP_    = 0;
};

} // namespace gmx

#endif // OCTP_GROMACS_OBSERVABLES_TRANSPORT_H
