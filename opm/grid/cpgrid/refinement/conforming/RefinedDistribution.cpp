/*
  Copyright 2026 Equinor ASA.

  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM.  If not, see <http://www.gnu.org/licenses/>.
*/
#ifdef HAVE_CONFIG_H
#include "config.h"
#endif

#include <opm/grid/cpgrid/refinement/conforming/RefinedDistribution.hpp>

#include <opm/grid/CpGrid.hpp>
#include <opm/grid/utility/OpmLog.hpp>

#include <opm/common/ErrorMacros.hpp>

#include <dune/grid/common/rangegenerators.hh>

#include <algorithm>
#include <array>
#include <cstddef>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>

namespace Opm::Refinement
{

namespace
{

// Rank 0 holds the undistributed grid and finds the error; every rank throws with its message.
[[noreturn]] void throwOnEveryRank(const std::string& message,
                      const Dune::cpgrid::CpGridDataTraits::Communication& comm)
{
    if (comm.rank() == 0) {
        OPM_THROW(std::runtime_error, message);
    }
    OPM_THROW_NOLOG(std::runtime_error, message);
}

} // anonymous namespace

std::vector<int> leafPartitionFromLevelZero(const Dune::CpGrid& grid,
                                            const std::vector<int>& level0Part)
{
    const auto& comm = grid.comm();
    // On rank 0: the entries of level0Part, the level-zero cells, and the entries that are no rank.
    std::array<int, 3> check{static_cast<int>(level0Part.size()), grid.levelGridView(0).size(0),
                             static_cast<int>(std::ranges::count_if(level0Part, [&comm](const int part)
                                                                    { return part < 0 || part >= comm.size(); }))};
    comm.broadcast(check.data(), 3, 0);
    if (check[0] != check[1] || check[2] > 0) {
        throwOnEveryRank("Distributing the refined leaf needs the rank of each of the " + std::to_string(check[1])
                         + " level-zero cells; the partition has " + std::to_string(check[0]) + " entries, "
                         + std::to_string(check[2]) + " of them not a rank.", comm);
    }
    const auto leaf = grid.leafGridView();
    std::vector<int> leafPart(leaf.size(0), -1);
    for (const auto& element : Dune::elements(leaf)) {
        leafPart[element.index()] = level0Part[element.getOrigin().index()];
    }
    return leafPart;
}

std::vector<int> levelZeroPartitionFromLeaf(const Dune::CpGrid& grid,
                                            const std::vector<int>& leafPart)
{
    const auto& comm = grid.comm();
    const auto leaf = grid.leafGridView();
    // On rank 0: the entries of leafPart and the leaf cells.
    std::array<int, 2> sizes{static_cast<int>(leafPart.size()), leaf.size(0)};
    comm.broadcast(sizes.data(), 2, 0);
    if (sizes[0] != sizes[1]) {
        throwOnEveryRank("Loadbalance: the partition has " + std::to_string(sizes[0]) + " entries for "
                         + std::to_string(sizes[1]) + " leaf cells.", comm);
    }
    std::vector<int> level0Part(grid.levelGridView(0).size(0), -1);
    std::vector<char> disagree(level0Part.size(), 0);
    for (const auto& element : Dune::elements(leaf)) {
        auto& part = level0Part[element.getOrigin().index()];
        if (part == -1) {
            part = leafPart[element.index()];
        } else if (part != leafPart[element.index()]) {
            disagree[element.getOrigin().index()] = 1;
        }
    }
    // A level-zero cell whose children the box's MINPV removed has no leaf cell to distribute.
    // It stays on rank 0, which holds the undistributed grid; part 0 is in every partition.
    std::ranges::replace(level0Part, -1, 0);
    int split = static_cast<int>(std::ranges::count(disagree, 1));
    comm.broadcast(&split, 1, 0);
    if (split > 0) {
        throwOnEveryRank("Loadbalance: the partition gives the leaf cells of " + std::to_string(split)
                         + " level-zero cells different ranks; a grid refined before load balancing"
                         + " is distributed by level-zero cell.", comm);
    }
    return level0Part;
}

std::vector<double> levelZeroTransmissibilities(const Dune::CpGrid& grid,
                                                const double* leafTransmissibilities)
{
    // The leaf faces between the leaf cells of two level-zero cells, summed per pair.
    std::map<std::pair<int, int>, double> pairTransmissibility;
    const auto leaf = grid.leafGridView();
    for (const auto& element : Dune::elements(leaf)) {
        const int inside = element.getOrigin().index();
        for (const auto& intersection : Dune::intersections(leaf, element)) {
            if (intersection.neighbor()) {
                // Each face is seen from both sides; count it from the side of the smaller ancestor.
                if (const int outside = intersection.outside().getOrigin().index(); inside < outside) {
                    pairTransmissibility[{inside, outside}] += leafTransmissibilities[intersection.id()];
                }
            }
        }
    }
    std::vector<double> transmissibilities(grid.numFaces(0), 0.0);
    for (int face = 0; face < grid.numFaces(0); ++face) {
        const int cell0 = grid.faceCell(face, 0, 0);
        const int cell1 = grid.faceCell(face, 1, 0);
        if (cell0 >= 0 && cell1 >= 0) {
            if (const auto it = pairTransmissibility.find(std::minmax(cell0, cell1)); it != pairTransmissibility.end()) {
                transmissibilities[face] = it->second;
            }
        }
    }
    return transmissibilities;
}

void prepareLeafForScatter(Dune::cpgrid::CpGridData& leaf,
                           const std::vector<int>& leafPart,
                           const Dune::cpgrid::CpGridDataTraits::Communication& comm)
{
    if (comm.rank() == 0) {
        std::vector<int> counts(comm.size(), 0);
        for (const int p : leafPart) {
            if (p >= 0 && p < comm.size()) {
                ++counts[p];
            }
        }
        std::string msg = "Refined leaf of " + std::to_string(leafPart.size()) + " cells, per rank:";
        for (std::size_t r = 0; r < counts.size(); ++r) {
            msg += " " + std::to_string(counts[r]);
        }
        Opm::OpmLog::info(msg);
    }
#if HAVE_MPI
    // Rank 0 owns the whole serial leaf, so local index = global id keeps the export list ordered.
    using AttributeSet = Dune::cpgrid::CpGridDataTraits::AttributeSet;
    using LocalIndex = Dune::cpgrid::CpGridDataTraits::ParallelIndexSet::LocalIndex;
    auto& indexSet = leaf.cellIndexSet();
    indexSet.beginResize();
    for (int i = 0, n = leaf.size(0); i < n; ++i) {
        indexSet.add(i, LocalIndex(i, AttributeSet::owner, true));
    }
    indexSet.endResize();
#else
    static_cast<void>(leaf);
#endif
}

} // namespace Opm::Refinement
