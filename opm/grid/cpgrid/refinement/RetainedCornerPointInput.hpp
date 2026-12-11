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
#ifndef OPM_GRID_REFINEMENT_RETAINEDCORNERPOINTINPUT_HEADER_INCLUDED
#define OPM_GRID_REFINEMENT_RETAINEDCORNERPOINTINPUT_HEADER_INCLUDED

#include <array>
#include <set>
#include <utility>
#include <vector>

namespace Opm
{
namespace Refinement
{

/// The corner-point description a grid was built from, retained only when
/// the deck requests LGRs: the refinement builder needs the post-MINPV COORD/ZCORN that level zero was
/// actually constructed from, and the grid does not otherwise keep them.
struct RetainedCornerPointInput
{
    std::array<int,3> dims{};
    std::vector<double> coord;
    std::vector<double> zcorn;
    std::vector<int> actnum;
    /// True if level zero was built edge-conformal: the refined leaf is then
    /// made edge-conformal too (an edge-conformalization post-pass).
    bool edgeConformal{false};
    /// Level zero's pinch-out connections (Cartesian pairs) and whether PINCH
    /// was active, so a grid rebuilt from this description has them too.
    std::set<std::pair<int,int>> pinchNnc{};
    bool pinchActive{false};
    /// Level zero's numerical aquifer cells (Cartesian indices), retained on rank 0 and not
    /// broadcast: their only reader is the rebuild of the I/O reference grid, on rank 0.
    /// Level zero keeps them even with zero thickness, so a grid rebuilt from this
    /// description must keep them too.
    std::vector<int> aquiferCells{};
    struct LgrPartitionBox
    {
        /// For each direction, the level-zero column (I, J or K, zero-based) of each column of the box.
        std::array<std::vector<int>, 3> levelZeroColumns;
        /// For each direction, the number of refined cells each column of the box is divided into.
        std::array<std::vector<int>, 3> childSubdivisionCounts;
    };
    /// The level-zero ancestor coordinate and subdivision count of each host column,
    /// retained on rank 0 for partitioning before refinement.
    std::vector<LgrPartitionBox> partitionBoxes;
};

} // namespace Refinement
} // namespace Opm

#endif // OPM_GRID_REFINEMENT_RETAINEDCORNERPOINTINPUT_HEADER_INCLUDED
