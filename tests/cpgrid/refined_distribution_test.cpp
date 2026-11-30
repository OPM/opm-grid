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

#define BOOST_TEST_MODULE RefinedDistributionTests
#include <boost/test/unit_test.hpp>

#include <opm/grid/CpGrid.hpp>

#include <dune/common/parallel/mpihelper.hh>
#include <dune/grid/common/rangegenerators.hh>

#include <opm/grid/utility/OpmWellType.hpp>

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/EclipseState/Aquifer/NumericalAquifer/NumericalAquifers.hpp>
#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/EclipseState/Runspec.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>
#include <opm/input/eclipse/Python/Python.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/input/eclipse/Schedule/Well/Well.hpp>
#include <opm/input/eclipse/Schedule/Well/WellConnections.hpp>

#include <algorithm>
#include <cmath>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

struct MPIFixture
{
    MPIFixture()
    {
        auto& argc = boost::unit_test::framework::master_test_suite().argc;
        auto& argv = boost::unit_test::framework::master_test_suite().argv;
        Dune::MPIHelper::instance(argc, argv);
    }
};

BOOST_GLOBAL_FIXTURE(MPIFixture);

namespace
{

// Sends each cell's volume and centroid from the global leaf; the receiver compares with its own.
class GeometryCheckHandle
{
public:
    using DataType = double;
    bool contains(int, int codim) const { return codim == 0; }
    bool fixedSize(int, int) const { return true; }
    template <class T> std::size_t size(const T&) const { return 4; }
    template <class B, class T> void gather(B& buffer, const T& e) const
    {
        const auto geometry = e.geometry();
        buffer.write(geometry.volume());
        for (const auto x : geometry.center()) {
            buffer.write(x);
        }
    }
    template <class B, class T> void scatter(B& buffer, const T& e, std::size_t)
    {
        const auto geometry = e.geometry();
        double value = 0.0;
        buffer.read(value);
        double mismatch = std::abs(value - geometry.volume());
        for (const auto x : geometry.center()) {
            buffer.read(value);
            mismatch = std::max(mismatch, std::abs(value - x));
        }
        mismatches += (mismatch > 1e-10) ? 1 : 0;
        ++received;
    }
    int mismatches = 0;
    int received = 0;
};

} // anonymous namespace

// Refined before load balancing, the leaf is distributed whole and balanced by refined cells.
BOOST_AUTO_TEST_CASE(refinedLeafIsDistributedAndBalanced)
{
    // Half the grid refined 2x2x2: 288 coarse + 288*8 refined cells, unit volume each coarse cell.
    const std::string deckString = R"(RUNSPEC
DIMENS
 12 12 4 /
GRID
CARFIN
'LGR1' 1 6 1 12 1 4 12 24 8 /
ENDFIN
DX
 576*1 /
DY
 576*1 /
DZ
 576*1 /
TOPS
 144*0 /
PORO
 576*0.2 /
)";
    const auto deck = Opm::Parser{}.parseString(deckString);
    Opm::EclipseState state(deck);
    auto eclGrid = state.getInputGrid();

    Dune::CpGrid grid;
    grid.setLgrBackend(Opm::Refinement::Backend::Conforming);
    grid.processEclipseFormat(&eclGrid, &state, false, false, false);
    grid.addLgrsUpdateLeafView({{2, 2, 2}}, {{0, 0, 0}}, {{6, 12, 4}}, {"LGR1"});

    GeometryCheckHandle handle;
    if (grid.comm().size() > 1) {
        grid.loadBalance(handle, Dune::EdgeWeightMethod::uniformEdgeWgt, nullptr, {}, /*serialPartitioning=*/false);
    }

    int interior = 0;
    double volume = 0.0;
    for (const auto& element : Dune::elements(grid.leafGridView(), Dune::Partitions::interior)) {
        ++interior;
        volume += element.geometry().volume();
    }
    const auto& comm = grid.comm();
    BOOST_CHECK_EQUAL(comm.sum(interior), 288 + 288*8);
    BOOST_CHECK_CLOSE(comm.sum(volume), 576.0, 1e-10);
    if (comm.size() > 1) {
        BOOST_CHECK_EQUAL(comm.sum(handle.mismatches), 0);
        BOOST_CHECK_EQUAL(handle.received, grid.leafGridView().size(0));
        // Unweighted, the ranks holding the refined half would own about 8 times the cells.
        const double average = (288.0 + 288*8) / comm.size();
        BOOST_CHECK_LT(comm.max(interior), 1.3 * average);
        BOOST_CHECK_GT(comm.min(interior), 0.7 * average);
    }
}

// Refined before load balancing, a box with a host MINPV removes is refined on
// the rank holding the grid like any other, and distributed whole.
BOOST_AUTO_TEST_CASE(boxWithRemovedHostRefinesBeforeLoadBalancing)
{
    const std::string deckString = R"(RUNSPEC
DIMENS
 12 12 4 /
GRID
CARFIN
'LGR1' 1 6 1 12 1 4 12 24 8 /
ENDFIN
DX
 576*1 /
DY
 576*1 /
DZ
 576*1 /
TOPS
 144*0 /
PORO
 576*0.2 /
BOX
 2 2 2 2 2 2 /
PORO
 0.001 /
ENDBOX
MINPV
 0.01 /
)";
    const auto deck = Opm::Parser{}.parseString(deckString);
    Opm::EclipseState state(deck);
    auto eclGrid = state.getInputGrid();

    Dune::CpGrid grid;
    grid.setLgrBackend(Opm::Refinement::Backend::Conforming);
    grid.processEclipseFormat(&eclGrid, &state, false, false, false);
    BOOST_REQUIRE_EQUAL(grid.comm().sum(grid.size(0)), 575);
    grid.addLgrsUpdateLeafView({{2, 2, 2}}, {{0, 0, 0}}, {{6, 12, 4}}, {"LGR1"});

    GeometryCheckHandle handle;
    if (grid.comm().size() > 1) {
        grid.loadBalance(handle, Dune::EdgeWeightMethod::uniformEdgeWgt, nullptr, {}, /*serialPartitioning=*/false);
    }

    int interior = 0;
    double volume = 0.0;
    for (const auto& element : Dune::elements(grid.leafGridView(), Dune::Partitions::interior)) {
        ++interior;
        volume += element.geometry().volume();
    }
    const auto& comm = grid.comm();
    // 288 cells outside the box, 287 hosts left inside it.
    BOOST_CHECK_EQUAL(comm.sum(interior), 288 + 287*8);
    BOOST_CHECK_CLOSE(comm.sum(volume), 575.0, 1e-10);
    if (comm.size() > 1) {
        BOOST_CHECK_EQUAL(comm.sum(handle.mismatches), 0);
    }
}

namespace
{

// 12x12x4, the half I 1-6 refined 2x2x2. Inactive: the column (9,3,*) outside the box and the
// host (3,7,1) inside it by ACTNUM, and the host (2,2,2) inside it by MINPV. So the index of a
// level-zero cell differs from its Cartesian index and from the indices of its leaf cells.
const std::string inactiveCellsDeck = R"(RUNSPEC
DIMENS
 12 12 4 /
GRID
CARFIN
'LGR1' 1 6 1 12 1 4 12 24 8 /
ENDFIN
DX
 576*1 /
DY
 576*1 /
DZ
 576*1 /
TOPS
 144*0 /
PORO
 576*0.2 /
PERMX
 576*100 /
PERMY
 576*100 /
PERMZ
 576*100 /
ACTNUM
 576*1 /
BOX
 9 9 3 3 1 4 /
ACTNUM
 4*0 /
ENDBOX
BOX
 3 3 7 7 1 1 /
ACTNUM
 0 /
ENDBOX
BOX
 2 2 2 2 2 2 /
PORO
 0.001 /
ENDBOX
MINPV
 0.01 /
)";

// 288 - 4 cells outside the box, 288 - 2 hosts inside it.
constexpr int inactiveCellsLeafSize = (288 - 4) + (288 - 2)*8;

// The same grid with three wells: P1 in a column outside the box, I1 in a column of hosts, and P2
// through a host on the box's edge, (6,2,1), and the cell next to it outside the box, (7,2,1).
std::string inactiveCellsWellsDeck()
{
    return std::string(R"(RUNSPEC
OIL
WATER
START
 1 'JAN' 2015 /
WELLDIMS
 3 4 1 3 /
)") + inactiveCellsDeck.substr(std::string("RUNSPEC\n").size()) + R"(SCHEDULE
WELSPECS
 'P1' 'G1' 11 10 1* 'OIL' /
 'P2' 'G1' 6 2 1* 'OIL' /
 'I1' 'G1' 2 5 1* 'WATER' /
/
COMPDAT
 'P1' 11 10 1 4 'OPEN' 1* 1* 0.5 /
 'P2' 6 2 1 1 'OPEN' 1* 1* 0.5 /
 'P2' 7 2 1 1 'OPEN' 1* 1* 0.5 /
 'I1' 2 5 1 4 'OPEN' 1* 1* 0.5 /
/
END
)";
}

std::vector<Dune::cpgrid::OpmWellType> wellsOf(const std::string& deckString)
{
    const auto deck = Opm::Parser{}.parseString(deckString);
    const Opm::EclipseState state(deck);
    const Opm::Schedule schedule(deck, state, std::make_shared<Opm::Python>());
    return schedule.getWellsatEnd();
}

void makeInactiveCellsGrid(Dune::CpGrid& grid, const std::string& deckString = inactiveCellsDeck)
{
    const auto deck = Opm::Parser{}.parseString(deckString);
    Opm::EclipseState state(deck);
    auto eclGrid = state.getInputGrid();
    grid.setLgrBackend(Opm::Refinement::Backend::Conforming);
    grid.processEclipseFormat(&eclGrid, &state, false, false, false);
    BOOST_REQUIRE_EQUAL(grid.comm().sum(grid.size(0)), 576 - 6);
    grid.addLgrsUpdateLeafView({{2, 2, 2}}, {{0, 0, 0}}, {{6, 12, 4}}, {"LGR1"});
}

// Two groups of Cartesian indices with inactive cells in them, one inside the box and one
// outside it.
std::vector<std::set<int>> twoGroups()
{
    std::vector<std::set<int>> groups(2);
    for (int k = 0; k < 4; ++k) {
        for (int j = 6; j < 10; ++j) {
            for (int i = 1; i < 4; ++i) {
                groups[0].insert(i + 12*j + 144*k);
            }
            for (int i = 8; i < 10; ++i) {
                groups[1].insert(i + 12*j + 144*k);
            }
        }
    }
    return groups;
}

// Each cell of the global leaf as rank 0 holds it before load balancing, on every rank: the
// index of its level-zero ancestor, and its Cartesian index.
struct GlobalLeaf
{
    explicit GlobalLeaf(const Dune::CpGrid& grid)
    {
        const auto& comm = grid.comm();
        const int size = comm.max(grid.size(0));
        origin.assign(size, -1);
        cartesian.assign(size, -1);
        for (const auto& element : Dune::elements(grid.leafGridView())) {
            origin[element.index()] = element.getOrigin().index();
            cartesian[element.index()] = grid.globalCell()[element.index()];
        }
        comm.max(origin.data(), size);
        comm.max(cartesian.data(), size);
    }
    std::vector<int> origin;
    std::vector<int> cartesian;
};

// Sends each cell's index in the global leaf; the receiver keeps those of its interior cells.
class LeafIndexHandle
{
public:
    using DataType = int;
    bool contains(int, int codim) const { return codim == 0; }
    bool fixedSize(int, int) const { return true; }
    template <class T> std::size_t size(const T&) const { return 1; }
    template <class B, class T> void gather(B& buffer, const T& e) const { buffer.write(e.index()); }
    template <class B, class T> void scatter(B& buffer, const T& e, std::size_t)
    {
        int index = -1;
        buffer.read(index);
        if (e.partitionType() == Dune::InteriorEntity) {
            interior.push_back(index);
        }
    }
    std::vector<int> interior;
};

// The rank owning each cell of the global leaf, on every rank. Every leaf cell is owned by one
// rank, the leaf cells of a level-zero cell by the same rank, and the cells of each group by one rank.
std::vector<int> checkLeafPartition(const Dune::CpGrid& grid, const GlobalLeaf& leaf,
                                    const LeafIndexHandle& handle, const std::vector<std::set<int>>& groups)
{
    const auto& comm = grid.comm();
    const int size = static_cast<int>(leaf.origin.size());
    std::vector<int> owner(size, -1);
    std::vector<int> owners(size, 0);
    for (const int index : handle.interior) {
        owner[index] = comm.rank();
        ++owners[index];
    }
    comm.max(owner.data(), size);
    comm.sum(owners.data(), size);
    BOOST_CHECK(std::ranges::all_of(owners, [](const int n) { return n == 1; }));

    std::vector<std::set<int>> ranksOfOrigin(size);
    std::vector<std::set<int>> ranksOfGroup(groups.size());
    for (int c = 0; c < size; ++c) {
        ranksOfOrigin[leaf.origin[c]].insert(owner[c]);
        for (std::size_t g = 0; g < groups.size(); ++g) {
            if (groups[g].count(leaf.cartesian[c]) > 0) {
                ranksOfGroup[g].insert(owner[c]);
            }
        }
    }
    BOOST_CHECK(std::ranges::all_of(ranksOfOrigin, [](const auto& ranks) { return ranks.size() <= 1; }));
    BOOST_CHECK(std::ranges::all_of(ranksOfGroup, [](const auto& ranks) { return ranks.size() == 1; }));
    return owner;
}

// The ranks that report a well as theirs are those that own its connected cells; a well that
// may not be distributed is on one rank.
void checkWells(const Dune::CpGrid& grid, const GlobalLeaf& leaf, const std::vector<int>& owner,
                const std::vector<Dune::cpgrid::OpmWellType>& wells,
                const std::vector<std::pair<std::string, bool>>& wellsOnRank, bool distributed)
{
    const auto& comm = grid.comm();
    for (const auto& well : wells) {
        std::set<int> cells;
        for (const auto& connection : well.getConnections()) {
            cells.insert(static_cast<int>(connection.global_index()));
        }
        std::set<int> ranks;
        for (std::size_t c = 0; c < owner.size(); ++c) {
            if (cells.count(leaf.cartesian[c]) > 0) {
                ranks.insert(owner[c]);
            }
        }
        const auto it = std::ranges::find_if(wellsOnRank, [&well](const auto& w) { return w.first == well.name(); });
        BOOST_REQUIRE(it != wellsOnRank.end());
        BOOST_CHECK_EQUAL(it->second, ranks.count(comm.rank()) > 0);
        if (!distributed) {
            BOOST_CHECK_EQUAL(ranks.size(), 1u);
        }
    }
}

} // anonymous namespace

// Serial partitioning partitions level zero as the parallel one does: the leaf cells of a
// level-zero cell, and the groups, stay on one rank, and the leaf is balanced.
BOOST_AUTO_TEST_CASE(serialPartitioningPartitionsLevelZero)
{
    Dune::CpGrid grid;
    makeInactiveCellsGrid(grid);
    const auto groups = twoGroups();
    grid.setPartitionCellGroups(groups);
    const GlobalLeaf leaf(grid);
    BOOST_REQUIRE_EQUAL(static_cast<int>(leaf.origin.size()), inactiveCellsLeafSize);
    if (grid.comm().size() == 1) {
        return;
    }
    LeafIndexHandle handle;
    grid.loadBalance(handle, Dune::EdgeWeightMethod::uniformEdgeWgt, /*wells=*/nullptr,
                     /*possibleFutureConnections=*/{}, /*serialPartitioning=*/true);
    checkLeafPartition(grid, leaf, handle, groups);
    const int most = grid.comm().max(static_cast<int>(handle.interior.size()));
    BOOST_CHECK_LT(most, 1.3 * inactiveCellsLeafSize / grid.comm().size());
}

// The simple partitioner partitions level zero by Cartesian index, and keeps a well whole that
// its partition splits (P2, on two and four ranks) by moving level-zero cells.
BOOST_AUTO_TEST_CASE(simplePartitionerPartitionsLevelZero)
{
    const auto deckString = inactiveCellsWellsDeck();
    Dune::CpGrid grid;
    makeInactiveCellsGrid(grid, deckString);
    const auto wells = wellsOf(deckString);
    const GlobalLeaf leaf(grid);
    if (grid.comm().size() == 1) {
        return;
    }
    LeafIndexHandle handle;
    const auto [distributed, wellsOnRank] =
        grid.loadBalance(handle, Dune::EdgeWeightMethod::uniformEdgeWgt, &wells,
                         /*possibleFutureConnections=*/{}, /*serialPartitioning=*/false,
                         /*transmissibilities=*/nullptr, /*ownersFirst=*/false, /*addCornerCells=*/false,
                         /*overlapLayers=*/1, Dune::PartitionMethod::simple);
    BOOST_REQUIRE(distributed);
    const auto owner = checkLeafPartition(grid, leaf, handle, /*groups=*/{});
    checkWells(grid, leaf, owner, wells, wellsOnRank, /*distributed=*/false);
}
