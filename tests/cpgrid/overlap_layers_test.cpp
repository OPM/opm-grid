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

#include <algorithm>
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

/// 2x2x2 grid whose four active cells, 0, 3, 5 and 6, meet only at the centre vertex.
Opm::EclipseGrid checkerboard()
{
    return Opm::EclipseGrid(Opm::EclipseGrid(2, 2, 2),
                            std::vector<int>{1, 0, 0, 1, 0, 1, 1, 0});
}

int checkerboardPart(const int cartIdx)
{
    switch (cartIdx) {
    case 0: return 0;
    case 3: return 1;
    case 5: return 2;
    default: return 3; // 6
    }
}

/// The checkerboard cell on this rank.
int checkerboardCell()
{
    constexpr int cells[] = {0, 3, 5, 6};
    return cells[rank()];
}

/// The checkerboard cells on the other ranks.
std::set<int> otherCheckerboardCells()
{
    std::set<int> others{0, 3, 5, 6};
    others.erase(checkerboardCell());
    return others;
}

} // anonymous namespace

// The control: with one layer, each rank receives the other three cells.
BOOST_AUTO_TEST_CASE(CheckerboardOneLayerByVertex)
{
    if (!fourRanks()) {
        return;
    }
    const auto result = overlap(checkerboard(), checkerboardPart, 1, true, true);
    checkOverlap(result, {checkerboardCell()}, otherCheckerboardCells());
}

// With two layers, the cells share no face, so face neighbours never lead to the vertex
// neighbours: each rank must still receive the other three cells.
BOOST_AUTO_TEST_CASE(CheckerboardTwoLayersByVertex)
{
    if (!fourRanks()) {
        return;
    }
    const auto result = overlap(checkerboard(), checkerboardPart, 2, true, true);
    checkOverlap(result, {checkerboardCell()}, otherCheckerboardCells());
}

// A row of four cells, one per rank: two layers by vertex reach two cells either way, and
// no rank receives a copy of its own cell.
BOOST_AUTO_TEST_CASE(RowTwoLayersByVertex)
{
    if (!fourRanks()) {
        return;
    }
    const auto result = overlap(Opm::EclipseGrid(4, 1, 1),
                                [](const int cartIdx) { return cartIdx; }, 2, true, true);
    const int r = rank();
    std::set<int> copies;
    for (int c = std::max(0, r - 2); c <= std::min(3, r + 2); ++c) {
        if (c != r) {
            copies.insert(c);
        }
    }
    checkOverlap(result, {r}, copies);
}

// The cells on the diagonal of a 4x4x1 grid, one per rank, form a chain through shared
// vertices only.  By vertex, the layers count vertex hops: one layer reaches the next cell
// either way along the chain, two layers the next two, although no cell has a face neighbour.
BOOST_AUTO_TEST_CASE(DiagonalLayersByVertex)
{
    if (!fourRanks()) {
        return;
    }
    std::vector<int> actnum(16, 0);
    for (int d = 0; d < 4; ++d) {
        actnum[d + 4 * d] = 1;
    }
    const auto eclGrid = Opm::EclipseGrid(Opm::EclipseGrid(4, 4, 1), actnum);
    const auto partOf = [](const int cartIdx) { return cartIdx % 4; }; // d + 4d -> d
    const int r = rank();
    const int cell = r + 4 * r;

    for (const int layers : {1, 2}) {
        BOOST_TEST_CONTEXT("layers = " << layers) {
            std::set<int> copies;
            for (int d = std::max(0, r - layers); d <= std::min(3, r + layers); ++d) {
                if (d != r) {
                    copies.insert(d + 4 * d);
                }
            }
            checkOverlap(overlap(eclGrid, partOf, layers, true, true), {cell}, copies);
        }
    }
}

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
