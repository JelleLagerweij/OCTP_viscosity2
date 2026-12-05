/*
 * OCTP - On-the-fly Calculation of Transport Properties
 * Order-n module for GROMACS (https://www.gromacs.org/)
 *
 * This file is distributed under the GNU Lesser General Public License,
 * version 2.1 (LGPL-2.1). See the LICENSE file in the top-level OCTP
 * directory.
 */
/*! \internal \file
 * \brief Declares the multi-block Order-n correlation sampler.
 *
 * \ingroup module_applied_forces
 */
#ifndef GMX_APPLIED_FORCES_ORDERN_ORDERN_SAMPLER_H
#define GMX_APPLIED_FORCES_ORDERN_ORDERN_SAMPLER_H

#include <cstddef>
#include <cstdint>
#include <vector>

namespace gmx
{

//! Correlation mode for OrderNSampler.
enum class OrderNCorrelationMode : int
{
    //! < (X_k(t + tau) - X_k(t))^2 > for k in [0, numChannels), with optional linear drift.
    AutoMSD = 0,

    //! < (X_{a,d}(t + tau) - X_{a,d}(t)) * (X_{b,d}(t + tau) - X_{b,d}(t)) > for 0 <= a <= b.
    SymmetricCrossMSD = 1
};

//! One lag row extracted from OrderNSampler (strictly increasing lag times).
struct OrderNLagRow
{
    int                 block    = 0;
    int                 lagIndex = 0;
    double              time     = 0.0;
    double              nsamp    = 0.0;
    std::vector<double> values;      //!< Mean squared differences normalized by 1 / nsamp
    std::vector<double> linearDrift; //!< < X_k(t + tau) - X_k(t) > when trackLinearDrift is true
};

//! Serialized checkpoint state of an OrderNSampler.
struct OrderNSamplerState
{
    std::vector<int64_t> ints;
    std::vector<double>  reals;
};

/*! \internal
 * \brief Hierarchical multi-block Order-n MSD correlator with optional Simpson 1/3 integration.
 */
class OrderNSampler
{
public:
    OrderNSampler(int                   numBlocks,
                  int                   blockElements,
                  double                rawSampleDt,
                  OrderNCorrelationMode mode,
                  int                   numVectors,
                  int                   vecDim,
                  int                   simpsonChannels  = 0,
                  bool                  trackLinearDrift = false);

    //! Resets all shift registers and accumulators.
    void reset();

    //! Pushes one raw sample of size numChannels(); returns true when the Order-n hierarchy advances.
    bool push(const double* sample, std::size_t len);
    bool push(const std::vector<double>& sample) { return push(sample.data(), sample.size()); }

    int    numBlocks() const { return tnb_; }
    int    blockElements() const { return tnbe_; }
    int    numChannels() const { return numChannels_; }
    double baseLagDt() const { return deltat_; }

    //! Extracts strictly increasing lag rows (omitting duplicate block boundaries).
    std::vector<OrderNLagRow> collectRows() const;

    //! Raw accumulator accessors for MPI-sharded reductions and rank-portable checkpointing.
    int                        activeBlockLimit() const;
    int                        activeElementsInBlock(int block) const;
    int64_t                    blockStride(int block) const { return blockStride_[block]; }
    double                     sampleWeight(int block, int slot) const { return nsamp_[block * tnbe_ + slot]; }
    const std::vector<double>& rawNsamp() const { return nsamp_; }
    const std::vector<double>& rawOldint() const { return oldint_; }
    const std::vector<double>& rawRint() const { return rint_; }
    const std::vector<double>& rawCorrelationSums() const { return samp_; }

    //! Packs integer metadata (config + counters + nbe_) for sharded checkpointing.
    std::vector<int64_t> packMetaInts() const;

    //! Restores an AutoMSD shard directly from unpacked metadata and sharded buffers.
    void unpackShardedAutoMsd(const std::vector<int64_t>& metaInts,
                              const std::vector<double>&  nsamp,
                              const std::vector<double>&  oldint,
                              const std::vector<double>&  rint,
                              const std::vector<double>&  samp);

    //! Full checkpoint serialization for single-rank (non-sharded) samplers.
    OrderNSamplerState packState() const;
    void               unpackState(const OrderNSamplerState& state);

private:
    void advanceOrderN(const double* x);
    void accumulateAtSlot(int block, int slot, const double* current, const double* reference);

    int                   tnb_              = 15;
    int                   tnbe_             = 20;
    double                rawDt_            = 0.0;
    double                deltat_           = 0.0;
    OrderNCorrelationMode mode_             = OrderNCorrelationMode::AutoMSD;
    int                   numVectors_       = 0;
    int                   vecDim_           = 0;
    int                   numChannels_      = 0;
    int                   numPairs_         = 0;
    int                   corrStride_       = 0;
    int                   simpsonChannels_  = 0;
    bool                  trackLinearDrift_ = false;

    int64_t cnb_    = 1;
    int64_t count_  = -1;
    int64_t icount_ = -1;

    std::vector<int64_t> blockStride_;
    std::vector<int64_t> nbe_;
    std::vector<double>  nsamp_;
    std::vector<double>  oldint_;
    std::vector<double>  rint_;
    std::vector<double>  simpf0_;
    std::vector<double>  simpf1_;
    std::vector<double>  samp_;
    std::vector<double>  driftSamp_;
};

} // namespace gmx

#endif // GMX_APPLIED_FORCES_ORDERN_ORDERN_SAMPLER_H
