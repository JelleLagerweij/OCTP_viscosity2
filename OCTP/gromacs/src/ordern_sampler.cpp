/*
 * OCTP - On-the-fly Calculation of Transport Properties
 * Order-n module for GROMACS (https://www.gromacs.org/)
 *
 * This file is distributed under the GNU Lesser General Public License,
 * version 2.1 (LGPL-2.1). See the LICENSE file in the top-level OCTP
 * directory.
 */
/*! \internal \file
 * \brief Implements the multi-block Order-n correlation sampler.
 *
 * \ingroup module_applied_forces
 */
#include "gmxpre.h"

#include "ordern_sampler.h"

#include <algorithm>
#include <limits>

#include "gromacs/utility/exceptions.h"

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
        GMX_THROW(InconsistentInputError("Invalid OrderNSampler configuration parameters."));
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
}

bool OrderNSampler::push(const double* sample, std::size_t len)
{
    if (static_cast<int>(len) != numChannels_)
    {
        GMX_THROW(InternalError("Sample vector length does not match OrderNSampler::numChannels()."));
    }

    constexpr int64_t kMaxInt = std::numeric_limits<int64_t>::max();
    if (icount_ == kMaxInt || count_ == kMaxInt)
    {
        return false;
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

    int pIdx = 0;
    for (int a = 0; a < numVectors_; ++a)
    {
        const int baseA = a * vecDim_;
        for (int b = a; b < numVectors_; ++b, ++pIdx)
        {
            const int baseB   = b * vecDim_;
            double*   pairOut = out + static_cast<std::size_t>(pIdx) * vecDim_;
            for (int d = 0; d < vecDim_; ++d)
            {
                const double da = current[baseA + d] - reference[baseA + d];
                const double db = current[baseB + d] - reference[baseB + d];
                pairOut[d] += da * db;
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
    const int                 maxBlock  = activeBlockLimit();
    const std::size_t         allocCorr = std::max(1, corrStride_);
    const std::size_t         allocCh   = std::max(1, numChannels_);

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

            const double* src  = samp_.data() + (static_cast<std::size_t>(i) * tnbe_ + slot) * allocCorr;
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

std::vector<int64_t> OrderNSampler::packMetaInts() const
{
    std::vector<int64_t> ints;
    ints.reserve(10 + nbe_.size());
    ints.push_back(tnb_);
    ints.push_back(tnbe_);
    ints.push_back(static_cast<int>(mode_));
    ints.push_back(numVectors_);
    ints.push_back(vecDim_);
    ints.push_back(simpsonChannels_);
    ints.push_back(trackLinearDrift_ ? 1 : 0);
    ints.push_back(cnb_);
    ints.push_back(count_);
    ints.push_back(icount_);
    ints.insert(ints.end(), nbe_.begin(), nbe_.end());
    return ints;
}

void OrderNSampler::unpackShardedAutoMsd(const std::vector<int64_t>& metaInts,
                                         const std::vector<double>&  nsamp,
                                         const std::vector<double>&  oldint,
                                         const std::vector<double>&  rint,
                                         const std::vector<double>&  samp)
{
    const std::size_t expectedInts = 10 + nbe_.size();
    if (metaInts.size() != expectedInts || nsamp.size() != nsamp_.size()
        || oldint.size() != oldint_.size() || rint.size() != rint_.size() || samp.size() != samp_.size())
    {
        GMX_THROW(InconsistentInputError("OrderNSampler sharded checkpoint state size mismatch."));
    }
    if (metaInts[0] != tnb_ || metaInts[1] != tnbe_ || metaInts[2] != static_cast<int>(mode_)
        || metaInts[4] != vecDim_ || metaInts[5] != simpsonChannels_
        || metaInts[6] != (trackLinearDrift_ ? 1 : 0))
    {
        GMX_THROW(InconsistentInputError("OrderNSampler sharded checkpoint configuration mismatch."));
    }

    cnb_    = metaInts[7];
    count_  = metaInts[8];
    icount_ = metaInts[9];
    std::copy_n(metaInts.begin() + 10, nbe_.size(), nbe_.begin());
    nsamp_  = nsamp;
    oldint_ = oldint;
    rint_   = rint;
    samp_   = samp;
}

OrderNSamplerState OrderNSampler::packState() const
{
    OrderNSamplerState s;
    s.ints = packMetaInts();
    s.reals.reserve(2 + nsamp_.size() + oldint_.size() + rint_.size() + simpf0_.size()
                    + simpf1_.size() + samp_.size() + driftSamp_.size());
    s.reals.push_back(rawDt_);
    s.reals.push_back(deltat_);
    auto appendVec = [&s](const std::vector<double>& v)
    { s.reals.insert(s.reals.end(), v.begin(), v.end()); };
    appendVec(nsamp_);
    appendVec(oldint_);
    appendVec(rint_);
    appendVec(simpf0_);
    appendVec(simpf1_);
    appendVec(samp_);
    appendVec(driftSamp_);
    return s;
}

void OrderNSampler::unpackState(const OrderNSamplerState& s)
{
    const std::size_t expectedInts = 10 + nbe_.size();
    const std::size_t expectedReals =
            2 + nsamp_.size() + oldint_.size() + rint_.size() + simpf0_.size() + simpf1_.size()
            + samp_.size() + driftSamp_.size();

    if (s.ints.size() != expectedInts || s.reals.size() != expectedReals)
    {
        GMX_THROW(InconsistentInputError("OrderNSampler checkpoint state size mismatch."));
    }
    if (s.ints[0] != tnb_ || s.ints[1] != tnbe_ || s.ints[2] != static_cast<int>(mode_)
        || s.ints[3] != numVectors_ || s.ints[4] != vecDim_ || s.ints[5] != simpsonChannels_
        || s.ints[6] != (trackLinearDrift_ ? 1 : 0))
    {
        GMX_THROW(InconsistentInputError("OrderNSampler checkpoint configuration mismatch."));
    }

    cnb_    = s.ints[7];
    count_  = s.ints[8];
    icount_ = s.ints[9];
    std::copy_n(s.ints.begin() + 10, nbe_.size(), nbe_.begin());

    std::size_t rpos    = 2; // rawDt_ and deltat_ come from current run setup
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
}

} // namespace gmx
