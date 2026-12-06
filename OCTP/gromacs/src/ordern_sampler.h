/*
 * OCTP - On-the-fly Calculation of Transport Properties
 * Order-n module for GROMACS (https://www.gromacs.org/)
 *
 * This file is distributed under the GNU Lesser General Public License,
 * version 2.1 (LGPL-2.1). See the LICENSE file in the top-level OCTP
 * directory.
 */
/*
 * Standalone Order-n and multi-tau correlation sampler.
 *
 * Completely independent of GROMACS and LAMMPS data structures so new
 * observables (transport properties, elastic moduli, vector correlations)
 * only need to push sample vectors into an OrderNSampler instance.
 */
#ifndef OCTP_GROMACS_ORDERN_SAMPLER_H
#define OCTP_GROMACS_ORDERN_SAMPLER_H

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace gmx
{

enum class OrderNCorrelationMode : int
{
    // < (X_k(t + tau) - X_k(t))^2 > for k in [0, numChannels).
    // Uses exact decimation across block strides (blockElements^b).
    AutoMSD = 0,

    // < (X_{a,d}(t + tau) - X_{a,d}(t)) * (X_{b,d}(t + tau) - X_{b,d}(t)) >
    // for upper-triangular vector pairs 0 <= a <= b < numVectors and component d in [0, vecDim).
    SymmetricCrossMSD = 1,

    // < Y_{a,d}(t + tau) * Y_{b,d}(t) > with Ramirez block-averaging across levels,
    // plus exact zero-lag mean <Y_{a,d}> and zero-lag covariance <Y_{a,d} * Y_{b,d}>
    // (for elastic moduli, box/strain fluctuations, and stress/orientation relaxation).
    DirectCorrelation = 2
};

struct OrderNLagRow
{
    int                block    = 0;
    int                lagIndex = 0;
    double             time     = 0.0;
    double             nsamp    = 0.0;
    // Normalized by 1 / nsamp:
    // - AutoMSD: size = numChannels (mean squared differences)
    // - SymmetricCrossMSD / DirectCorrelation: size = numPairs * vecDim,
    //   indexed by (pairIndex(a, b) * vecDim + d)
    std::vector<double> values;
    // Populated when trackLinearDrift == true in AutoMSD mode: < X_k(t + tau) - X_k(t) >
    std::vector<double> linearDrift;
};

struct OrderNSamplerState
{
    std::vector<int64_t> ints;
    std::vector<double>  reals;
};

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

    void reset();

    // Push one raw sample of size numChannels() = numVectors * vecDim.
    // When simpsonChannels > 0, odd calls store the Simpson midpoint and even calls
    // complete a 2 * rawSampleDt panel and advance the Order-n hierarchy.
    // Returns true whenever the Order-n hierarchy advanced by one base sample.
    bool push(const double* sample, std::size_t len);
    bool push(const std::vector<double>& sample) { return push(sample.data(), sample.size()); }

    int                   numBlocks() const { return tnb_; }
    int                   blockElements() const { return tnbe_; }
    int                   numVectors() const { return numVectors_; }
    int                   vecDim() const { return vecDim_; }
    int                   numChannels() const { return numChannels_; }
    int                   numPairs() const { return numPairs_; }
    int                   corrStride() const { return corrStride_; }
    double                baseLagDt() const { return deltat_; }
    int64_t               sampleCount() const { return count_; }
    int64_t               rawSampleCount() const { return icount_; }
    OrderNCorrelationMode mode() const { return mode_; }

    // Upper-triangular pair index for 0 <= a <= b < numVectors.
    int pairIndex(int a, int b) const;

    // Extract strictly increasing lag rows (omitting duplicate block boundaries).
    std::vector<OrderNLagRow> collectRows() const;

    // Raw accumulator access for MPI reductions across molecule-sharded ranks.
    int                        activeBlockLimit() const;
    int                        activeElementsInBlock(int block) const;
    int64_t                    blockStride(int block) const { return blockStride_[block]; }
    double                     sampleWeight(int block, int slot) const { return nsamp_[block * tnbe_ + slot]; }
    const std::vector<double>& rawCorrelationSums() const { return samp_; }
    const std::vector<double>& rawLinearDriftSums() const { return driftSamp_; }

    // Zero-lag statistics tracked for DirectCorrelation (and available for all modes):
    int64_t                    zeroLagCount() const { return zeroLagCount_; }
    const std::vector<double>& zeroLagMeanSum() const { return zeroLagSum_; }
    const std::vector<double>& zeroLagPairProductSum() const { return zeroLagProdSum_; }

    // Checkpoint serialization.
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

    // Block-averaging staging buffers for DirectCorrelation mode.
    std::vector<double>  blockAccum_;
    std::vector<int64_t> blockAccumCount_;

    // Exact zero-lag accumulators over raw samples.
    int64_t             zeroLagCount_ = 0;
    std::vector<double> zeroLagSum_;
    std::vector<double> zeroLagProdSum_;
};

} // namespace gmx

#endif // OCTP_GROMACS_ORDERN_SAMPLER_H
