/*
 * OCTP - On-the-fly Calculation of Transport Properties
 * Order-n module for GROMACS (https://www.gromacs.org/)
 *
 * This file is distributed under the GNU Lesser General Public License,
 * version 2.1 (LGPL-2.1). See the LICENSE file in the top-level OCTP
 * directory.
 */
#include "ordern_sampler.h"

#include <algorithm>
#include <limits>
#include <stdexcept>

namespace gmx
{

OrderNSampler::OrderNSampler(int                   numBlocks,
                             int                   blockElements,
                             double                rawSampleDt,
                             OrderNCorrelationMode mode,
                             int                   numVectors,
                             int                   vecDim,
                             int                   simpsonChannels,
                             bool                  trackLinearDrift) :
    tnb_(numBlocks),
    tnbe_(blockElements),
    rawDt_(rawSampleDt),
    deltat_((simpsonChannels > 0 ? 2.0 : 1.0) * rawSampleDt),
    mode_(mode),
    numVectors_(numVectors),
    vecDim_(vecDim),
    numChannels_(numVectors * vecDim),
    numPairs_((numVectors * (numVectors + 1)) / 2),
    corrStride_(mode == OrderNCorrelationMode::AutoMSD ? numChannels_ : numPairs_ * vecDim),
    simpsonChannels_(std::clamp(simpsonChannels, 0, numChannels_)),
    trackLinearDrift_(trackLinearDrift && mode == OrderNCorrelationMode::AutoMSD)
{
    if (tnb_ < 1 || tnbe_ < 2 || rawDt_ <= 0.0 || numVectors_ < 0 || vecDim_ < 1)
    {
        throw std::invalid_argument("Invalid OrderNSampler configuration parameters");
    }

    constexpr int64_t kMaxInt = std::numeric_limits<int64_t>::max();
    blockStride_.assign(tnb_, 0);
    blockStride_[0] = 1;
    for (int i = 1; i < tnb_; ++i)
    {
        if (blockStride_[i - 1] > 0 && blockStride_[i - 1] <= kMaxInt / tnbe_)
        {
            blockStride_[i] = blockStride_[i - 1] * tnbe_;
        }
    }

    reset();
}

void OrderNSampler::reset()
{
    cnb_    = 1;
    count_  = -1;
    icount_ = -1;

    nbe_.assign(tnb_, 1);
    nsamp_.assign(static_cast<std::size_t>(tnb_) * tnbe_, 0.0);

    const std::size_t allocCh = std::max(1, numChannels_);
    oldint_.assign(static_cast<std::size_t>(tnb_) * tnbe_ * allocCh, 0.0);
    rint_.assign(allocCh, 0.0);

    if (simpsonChannels_ > 0)
    {
        simpf0_.assign(simpsonChannels_, 0.0);
        simpf1_.assign(simpsonChannels_, 0.0);
    }
    else
    {
        simpf0_.clear();
        simpf1_.clear();
    }

    const std::size_t allocCorr = std::max(1, corrStride_);
    samp_.assign(static_cast<std::size_t>(tnb_) * tnbe_ * allocCorr, 0.0);
    if (trackLinearDrift_)
    {
        driftSamp_.assign(static_cast<std::size_t>(tnb_) * tnbe_ * allocCh, 0.0);
    }
    else
    {
        driftSamp_.clear();
    }

    if (mode_ == OrderNCorrelationMode::DirectCorrelation)
    {
        blockAccum_.assign(static_cast<std::size_t>(tnb_) * allocCh, 0.0);
        blockAccumCount_.assign(tnb_, 0);
    }
    else
    {
        blockAccum_.clear();
        blockAccumCount_.clear();
    }

    zeroLagCount_ = 0;
    zeroLagSum_.assign(allocCh, 0.0);
    if (mode_ != OrderNCorrelationMode::AutoMSD)
    {
        zeroLagProdSum_.assign(std::max(1, numPairs_ * vecDim_), 0.0);
    }
    else
    {
        zeroLagProdSum_.clear();
    }
}

int OrderNSampler::pairIndex(int a, int b) const
{
    if (a > b)
    {
        std::swap(a, b);
    }
    return a * numVectors_ - (a * (a - 1)) / 2 + (b - a);
}

bool OrderNSampler::push(const double* sample, std::size_t len)
{
    if (static_cast<int>(len) != numChannels_)
    {
        throw std::invalid_argument("Sample vector length does not match OrderNSampler::numChannels()");
    }

    constexpr int64_t kMaxInt = std::numeric_limits<int64_t>::max();
    if (icount_ == kMaxInt || count_ == kMaxInt)
    {
        return false;
    }

    // Update exact zero-lag mean and cross-product statistics on raw inputs.
    ++zeroLagCount_;
    for (int k = 0; k < numChannels_; ++k)
    {
        zeroLagSum_[k] += sample[k];
    }
    if (mode_ != OrderNCorrelationMode::AutoMSD)
    {
        int pIdx = 0;
        for (int a = 0; a < numVectors_; ++a)
        {
            const double* va = sample + a * vecDim_;
            for (int b = a; b < numVectors_; ++b, ++pIdx)
            {
                const double* vb = sample + b * vecDim_;
                double*       dst = zeroLagProdSum_.data() + static_cast<std::size_t>(pIdx) * vecDim_;
                for (int d = 0; d < vecDim_; ++d)
                {
                    dst[d] += va[d] * vb[d];
                }
            }
        }
    }

    if (count_ < 0)
    {
        count_  = 0;
        icount_ = 0;
    }
    else
    {
        ++icount_;
        if (simpsonChannels_ == 0 || (icount_ % 2 == 0))
        {
            ++count_;
        }
    }

    for (int k = simpsonChannels_; k < numChannels_; ++k)
    {
        rint_[k] = sample[k];
    }

    if (simpsonChannels_ > 0)
    {
        if (icount_ == 0)
        {
            for (int k = 0; k < simpsonChannels_; ++k)
            {
                rint_[k]   = 0.0;
                simpf0_[k] = sample[k];
            }
        }
        else if ((icount_ % 2) == 1)
        {
            for (int k = 0; k < simpsonChannels_; ++k)
            {
                simpf1_[k] = sample[k];
            }
            return false;
        }
        else
        {
            // deltat_ = 2 * rawDt_, so deltat_ / 6 == rawDt_ / 3 (composite Simpson 1/3 rule).
            const double weight = deltat_ / 6.0;
            for (int k = 0; k < simpsonChannels_; ++k)
            {
                rint_[k] += weight * (simpf0_[k] + 4.0 * simpf1_[k] + sample[k]);
                simpf0_[k] = sample[k];
                simpf1_[k] = 0.0;
            }
        }
    }

    advanceOrderN(rint_.data());
    return true;
}

void OrderNSampler::advanceOrderN(const double* x)
{
    const std::size_t ch = std::max(1, numChannels_);

    if (mode_ == OrderNCorrelationMode::DirectCorrelation)
    {
        // Level 0 correlates every base sample directly; higher levels correlate
        // non-overlapping block averages of length tnbe_ from the preceding level.
        const double* levelVal = x;
        for (int i = 0; i < tnb_; ++i)
        {
            if (blockStride_[i] <= 0)
            {
                break;
            }
            // Number of stored history slots in block i prior to inserting levelVal:
            // nbe_[i] starts at 1 ( meaning 0 prior slots; wait: in DirectCorrelation,
            // first arrival stores slot tnbe_-1 without lag>=1 pairs, second arrival correlates lag 1).
            const int64_t stored = nbe_[i] - 1;
            const int     cnbe   = static_cast<int>(std::min<int64_t>(std::max<int64_t>(stored, 0), tnbe_));
            for (int j = tnbe_ - 1; j >= tnbe_ - cnbe; --j)
            {
                nsamp_[i * tnbe_ + j] += 1.0;
                const double* ref = oldint_.data() + (static_cast<std::size_t>(i) * tnbe_ + j) * ch;
                accumulateAtSlot(i, j, levelVal, ref);
            }
            if (nbe_[i] <= tnbe_)
            {
                ++nbe_[i];
            }
            if (i + 1 > cnb_)
            {
                cnb_ = i + 1;
            }
            for (int j = 1; j < tnbe_; ++j)
            {
                double*       dst = oldint_.data() + (static_cast<std::size_t>(i) * tnbe_ + (j - 1)) * ch;
                const double* src = oldint_.data() + (static_cast<std::size_t>(i) * tnbe_ + j) * ch;
                std::copy(src, src + numChannels_, dst);
            }
            double* newest = oldint_.data() + (static_cast<std::size_t>(i) * tnbe_ + (tnbe_ - 1)) * ch;
            std::copy(levelVal, levelVal + numChannels_, newest);

            // Feed next coarser block with the average of tnbe_ consecutive samples at level i.
            if (i + 1 >= tnb_ || blockStride_[i + 1] <= 0)
            {
                break;
            }
            double* nextAccum = blockAccum_.data() + static_cast<std::size_t>(i + 1) * ch;
            for (int k = 0; k < numChannels_; ++k)
            {
                nextAccum[k] += levelVal[k];
            }
            ++blockAccumCount_[i + 1];
            if (blockAccumCount_[i + 1] < tnbe_)
            {
                break;
            }
            const double invN = 1.0 / static_cast<double>(tnbe_);
            for (int k = 0; k < numChannels_; ++k)
            {
                nextAccum[k] *= invN;
            }
            levelVal               = nextAccum;
            blockAccumCount_[i + 1] = 0;
            // After next iteration consumes nextAccum, clear it:
            // Copy to a temporary or clear after loop unwinds.
        }
        // Zero any completed staging accumulators that were consumed above.
        for (int i = 1; i < tnb_; ++i)
        {
            if (blockAccumCount_[i] == 0)
            {
                double* acc = blockAccum_.data() + static_cast<std::size_t>(i) * ch;
                std::fill(acc, acc + numChannels_, 0.0);
            }
        }
        return;
    }

    // AutoMSD and SymmetricCrossMSD: exact OCTP decimation hierarchy.
    if (count_ == 0)
    {
        for (int i = 0; i < tnb_; ++i)
        {
            double* newest = oldint_.data() + (static_cast<std::size_t>(i) * tnbe_ + (tnbe_ - 1)) * ch;
            std::copy(x, x + numChannels_, newest);
        }
        return;
    }

    while (cnb_ < tnb_ && blockStride_[cnb_] > 0 && count_ >= blockStride_[cnb_])
    {
        ++cnb_;
    }

    const int maxBlock = static_cast<int>(std::min<int64_t>(cnb_, tnb_));
    for (int i = 0; i < maxBlock; ++i)
    {
        if (blockStride_[i] > 0 && (count_ % blockStride_[i]) == 0)
        {
            const int cnbe = static_cast<int>(std::min<int64_t>(std::max<int64_t>(nbe_[i], 0), tnbe_));
            for (int j = tnbe_ - 1; j >= tnbe_ - cnbe; --j)
            {
                nsamp_[i * tnbe_ + j] += 1.0;
                const double* ref = oldint_.data() + (static_cast<std::size_t>(i) * tnbe_ + j) * ch;
                accumulateAtSlot(i, j, x, ref);
            }
            if (nbe_[i] <= tnbe_)
            {
                ++nbe_[i];
            }
            for (int j = 1; j < tnbe_; ++j)
            {
                double*       dst = oldint_.data() + (static_cast<std::size_t>(i) * tnbe_ + (j - 1)) * ch;
                const double* src = oldint_.data() + (static_cast<std::size_t>(i) * tnbe_ + j) * ch;
                std::copy(src, src + numChannels_, dst);
            }
            double* newest = oldint_.data() + (static_cast<std::size_t>(i) * tnbe_ + (tnbe_ - 1)) * ch;
            std::copy(x, x + numChannels_, newest);
        }
    }
}

void OrderNSampler::accumulateAtSlot(int block, int slot, const double* current, const double* reference)
{
    const std::size_t corrOffset =
            (static_cast<std::size_t>(block) * tnbe_ + slot) * std::max(1, corrStride_);
    double* out = samp_.data() + corrOffset;

    if (mode_ == OrderNCorrelationMode::AutoMSD)
    {
        double* driftOut = trackLinearDrift_
                                   ? (driftSamp_.data()
                                      + (static_cast<std::size_t>(block) * tnbe_ + slot)
                                                * std::max(1, numChannels_))
                                   : nullptr;
        for (int k = 0; k < numChannels_; ++k)
        {
            const double diff = current[k] - reference[k];
            out[k] += diff * diff;
            if (driftOut != nullptr)
            {
                driftOut[k] += diff;
            }
        }
        return;
    }

    if (mode_ == OrderNCorrelationMode::SymmetricCrossMSD)
    {
        int pIdx = 0;
        for (int a = 0; a < numVectors_; ++a)
        {
            const int baseA = a * vecDim_;
            for (int b = a; b < numVectors_; ++b, ++pIdx)
            {
                const int baseB = b * vecDim_;
                double*   pairOut = out + static_cast<std::size_t>(pIdx) * vecDim_;
                for (int d = 0; d < vecDim_; ++d)
                {
                    const double da = current[baseA + d] - reference[baseA + d];
                    const double db = current[baseB + d] - reference[baseB + d];
                    pairOut[d] += da * db;
                }
            }
        }
        return;
    }

    // DirectCorrelation: < current_a * reference_b > symmetrized over (a, b) for a <= b.
    int pIdx = 0;
    for (int a = 0; a < numVectors_; ++a)
    {
        const int baseA = a * vecDim_;
        for (int b = a; b < numVectors_; ++b, ++pIdx)
        {
            const int baseB   = b * vecDim_;
            double*   pairOut = out + static_cast<std::size_t>(pIdx) * vecDim_;
            if (a == b)
            {
                for (int d = 0; d < vecDim_; ++d)
                {
                    pairOut[d] += current[baseA + d] * reference[baseA + d];
                }
            }
            else
            {
                for (int d = 0; d < vecDim_; ++d)
                {
                    pairOut[d] += 0.5
                                  * (current[baseA + d] * reference[baseB + d]
                                     + current[baseB + d] * reference[baseA + d]);
                }
            }
        }
    }
}

int OrderNSampler::activeBlockLimit() const
{
    return static_cast<int>(std::min<int64_t>(tnb_, cnb_));
}

int OrderNSampler::activeElementsInBlock(int block) const
{
    if (block < 0 || block >= tnb_ || blockStride_[block] <= 0)
    {
        return 0;
    }
    const int64_t active = nbe_[block] - 1;
    if (active <= 0)
    {
        return 0;
    }
    return static_cast<int>(std::min<int64_t>(active, tnbe_));
}

std::vector<OrderNLagRow> OrderNSampler::collectRows() const
{
    std::vector<OrderNLagRow> rows;
    const int                 maxBlock   = activeBlockLimit();
    const std::size_t         allocCorr  = std::max(1, corrStride_);
    const std::size_t         allocCh    = std::max(1, numChannels_);

    for (int i = 0; i < maxBlock; ++i)
    {
        const int cnbe   = activeElementsInBlock(i);
        const int jStart = (i == 0) ? 1 : 2;
        for (int j = jStart; j <= cnbe; ++j)
        {
            const int    slot = tnbe_ - j;
            const double w    = nsamp_[i * tnbe_ + slot];
            if (w <= 0.0)
            {
                continue;
            }

            OrderNLagRow row;
            row.block    = i;
            row.lagIndex = j;
            row.time     = static_cast<double>(j) * deltat_ * static_cast<double>(blockStride_[i]);
            row.nsamp    = w;
            row.values.resize(corrStride_, 0.0);

            const double* src = samp_.data() + (static_cast<std::size_t>(i) * tnbe_ + slot) * allocCorr;
            const double  invW = 1.0 / w;
            for (int k = 0; k < corrStride_; ++k)
            {
                row.values[k] = src[k] * invW;
            }

            if (trackLinearDrift_)
            {
                row.linearDrift.resize(numChannels_, 0.0);
                const double* dsrc =
                        driftSamp_.data() + (static_cast<std::size_t>(i) * tnbe_ + slot) * allocCh;
                for (int k = 0; k < numChannels_; ++k)
                {
                    row.linearDrift[k] = dsrc[k] * invW;
                }
            }
            rows.push_back(std::move(row));
        }
    }
    return rows;
}

OrderNSamplerState OrderNSampler::packState() const
{
    OrderNSamplerState s;
    s.ints.reserve(8 + nbe_.size() + blockAccumCount_.size());
    s.ints.push_back(tnb_);
    s.ints.push_back(tnbe_);
    s.ints.push_back(static_cast<int>(mode_));
    s.ints.push_back(numVectors_);
    s.ints.push_back(vecDim_);
    s.ints.push_back(simpsonChannels_);
    s.ints.push_back(trackLinearDrift_ ? 1 : 0);
    s.ints.push_back(cnb_);
    s.ints.push_back(count_);
    s.ints.push_back(icount_);
    s.ints.push_back(zeroLagCount_);
    s.ints.insert(s.ints.end(), nbe_.begin(), nbe_.end());
    s.ints.insert(s.ints.end(), blockAccumCount_.begin(), blockAccumCount_.end());

    s.reals.reserve(2 + nsamp_.size() + oldint_.size() + rint_.size() + simpf0_.size() + simpf1_.size()
                    + samp_.size() + driftSamp_.size() + blockAccum_.size() + zeroLagSum_.size()
                    + zeroLagProdSum_.size());
    s.reals.push_back(rawDt_);
    s.reals.push_back(deltat_);
    auto appendVec = [&s](const std::vector<double>& v) { s.reals.insert(s.reals.end(), v.begin(), v.end()); };
    appendVec(nsamp_);
    appendVec(oldint_);
    appendVec(rint_);
    appendVec(simpf0_);
    appendVec(simpf1_);
    appendVec(samp_);
    appendVec(driftSamp_);
    appendVec(blockAccum_);
    appendVec(zeroLagSum_);
    appendVec(zeroLagProdSum_);
    return s;
}

void OrderNSampler::unpackState(const OrderNSamplerState& s)
{
    const std::size_t expectedInts = 11 + nbe_.size() + blockAccumCount_.size();
    const std::size_t expectedReals =
            2 + nsamp_.size() + oldint_.size() + rint_.size() + simpf0_.size() + simpf1_.size()
            + samp_.size() + driftSamp_.size() + blockAccum_.size() + zeroLagSum_.size()
            + zeroLagProdSum_.size();

    if (s.ints.size() != expectedInts || s.reals.size() != expectedReals)
    {
        throw std::runtime_error("OrderNSampler checkpoint state size mismatch");
    }
    if (s.ints[0] != tnb_ || s.ints[1] != tnbe_ || s.ints[2] != static_cast<int>(mode_)
        || s.ints[3] != numVectors_ || s.ints[4] != vecDim_ || s.ints[5] != simpsonChannels_
        || s.ints[6] != (trackLinearDrift_ ? 1 : 0))
    {
        throw std::runtime_error("OrderNSampler checkpoint configuration mismatch");
    }

    cnb_          = s.ints[7];
    count_        = s.ints[8];
    icount_       = s.ints[9];
    zeroLagCount_ = s.ints[10];

    std::size_t ipos = 11;
    std::copy_n(s.ints.begin() + ipos, nbe_.size(), nbe_.begin());
    ipos += nbe_.size();
    std::copy_n(s.ints.begin() + ipos, blockAccumCount_.size(), blockAccumCount_.begin());

    std::size_t rpos = 2; // rawDt_ and deltat_ come from current run setup
    auto        readVec = [&s, &rpos](std::vector<double>& v)
    {
        std::copy_n(s.reals.begin() + rpos, v.size(), v.begin());
        rpos += v.size();
    };
    readVec(nsamp_);
    readVec(oldint_);
    readVec(rint_);
    readVec(simpf0_);
    readVec(simpf1_);
    readVec(samp_);
    readVec(driftSamp_);
    readVec(blockAccum_);
    readVec(zeroLagSum_);
    readVec(zeroLagProdSum_);
}

} // namespace gmx
