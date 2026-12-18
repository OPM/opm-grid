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

#include <config.h>

#define BOOST_TEST_MODULE OverlapLayersTest
#define BOOST_TEST_NO_MAIN
#include <boost/test/unit_test.hpp>

#include <dune/common/parallel/mpihelper.hh>

#include <opm/grid/CpGrid.hpp>
#include <opm/grid/common/GridPartitioning.hpp>

#include <opm/input/eclipse/EclipseState/Grid/EclipseGrid.hpp>

#include <functional>
#include <set>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

// loadBalance() always asks addOverlapLayer() for one layer, so these tests call it directly
// to check overlaps of more layers.  The grid is on rank 0, as before a load balance.

namespace
{

/// The cells this rank owns and those it receives as copies, by Cartesian index.
struct Overlap
{
    std::set<int> owned;
    std::set<int> copies;
};

/// Partitions the grid, each active cell on the rank part() gives its Cartesian index, and
/// adds layers of overlap by addOverlapLayer().  byVertex selects corner cells by vertex;
/// addCornerCells false adds face neighbours only.
Overlap overlap(const Opm::EclipseGrid& eclGrid,
                const std::function<int(int)>& part,
                const int layers,
                const bool addCornerCells,
                const bool byVertex)
{
    Dune::CpGrid grid;
    grid.processEclipseFormat(&eclGrid, nullptr, false, false, false, false, false);
    grid.setCornerCellsByVertex(byVertex);

    // The grid's cells are on rank 0 only.
    std::vector<int> parts(grid.size(0));
    for (int cell = 0; cell < grid.size(0); ++cell) {
        parts[cell] = part(grid.globalCell()[cell]);
    }

    auto [cellPart, wells, exportList, importList, connections] =
        Dune::cpgrid::createListsFromParts(grid, /* wells = */ nullptr,
                                           std::unordered_map<std::string, std::set<int>>{},
                                           /* transmissibilities = */ nullptr, parts,
                                           /* allowDistributedWells = */ false);
    const auto numOwned = Dune::addOverlapLayer(grid, cellPart, exportList, importList,
                                                grid.comm(), addCornerCells,
                                                /* trans = */ nullptr,
                                                /* useTransToFilterOverlap = */ false,
                                                layers);

    // The import lists hold global ids, here the active indices of the EclipseGrid.
    Overlap result;
    for (std::size_t i = 0; i < importList.size(); ++i) {
        const int cartIdx = eclGrid.getGlobalIndex(std::get<0>(importList[i]));
        auto& cells = (static_cast<int>(i) < numOwned) ? result.owned : result.copies;
        BOOST_CHECK_MESSAGE(cells.insert(cartIdx).second,
                            "cell " << cartIdx << " imported twice from rank "
                            << std::get<1>(importList[i]));
    }
    return result;
}

/// Checks this rank's overlap: the cells it owns, read off the partition, and those it
/// receives as copies, read off the ACTNUM by hand.  A rank must not receive a copy of a
/// cell it owns.
void checkOverlap(const Overlap& overlap,
                  const std::set<int>& owned,
                  const std::set<int>& copies)
{
    BOOST_CHECK_EQUAL_COLLECTIONS(overlap.owned.begin(), overlap.owned.end(),
                                  owned.begin(), owned.end());
    BOOST_CHECK_EQUAL_COLLECTIONS(overlap.copies.begin(), overlap.copies.end(),
                                  copies.begin(), copies.end());
}

int rank()
{
    return Dune::MPIHelper::getCommunication().rank();
}

bool fourRanks()
{
    return Dune::MPIHelper::getCommunication().size() == 4;
}

} // anonymous namespace

// A row of five cells, the middle two on rank 1, face neighbours only.  Two layers reach two
// cells either way of each rank's cells, and no rank receives a copy of a cell it owns.
BOOST_AUTO_TEST_CASE(RowTwoLayersByFace)
{
    if (!fourRanks()) {
        return;
    }
    const auto partOf = [](const int cartIdx) {
        constexpr int parts[] = {0, 1, 1, 2, 3};
        return parts[cartIdx];
    };
    const auto result = overlap(Opm::EclipseGrid(5, 1, 1), partOf, 2, false, false);
    const std::vector<std::set<int>> owned{{0}, {1, 2}, {3}, {4}};
    const std::vector<std::set<int>> copies{{1, 2}, {0, 3, 4}, {1, 2, 4}, {2, 3}};
    checkOverlap(result, owned[rank()], copies[rank()]);
}

bool
init_unit_test_func()
{
    return true;
}

int main(int argc, char** argv)
{
    Dune::MPIHelper::instance(argc, argv);

    return boost::unit_test::unit_test_main(&init_unit_test_func, argc, argv);
}
