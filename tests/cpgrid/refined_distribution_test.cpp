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
#include <opm/grid/common/WellConnections.hpp>
#include <opm/grid/cpgrid/refinement/RefinementRequest.hpp>
#include <opm/grid/cpgrid/refinement/conforming/RefinedDistribution.hpp>

#include <tests/cpgrid/lgr/ConformingTestHelpers.hpp>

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
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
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

void makeRefinedGrid(Dune::CpGrid& grid)
{
    const auto deck = Opm::Parser{}.parseString(R"(RUNSPEC
DIMENS
 12 1 1 /
GRID
CARFIN
'LGR1' 3 6 1 1 1 1 8 2 2 /
ENDFIN
DX
 12*1 /
DY
 12*1 /
DZ
 12*1 /
TOPS
 12*0 /
ACTNUM
 1 0 10*1 /
PORO
 12*0.2 /
)");
    Opm::EclipseState state(deck);
    auto eclGrid = state.getInputGrid();
    grid.setLgrBackend(Opm::Refinement::Backend::Conforming);
    grid.processEclipseFormat(&eclGrid, &state, /* periodic_extension = */ false, /* turn_normals = */ false, /* clip_z = */ false);
    grid.addLgrsUpdateLeafView(/* cells_per_dim_vec = */ {{2, 2, 2}},
                               /* startIJK_vec = */      {{2, 0, 0}},
                               /* endIJK_vec = */        {{6, 1, 1}},
                               /* lgr_name_vec = */      {"LGR1"});
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(externalPartitionUsesCompressedLevelZeroIndices)
{
    Dune::CpGrid grid;
    const auto comm = grid.comm();
    if (comm.size() < 2 || comm.size() > 11) {
        return;
    }
    makeRefinedGrid(grid);

    const bool root = comm.rank() == 0;
    const std::vector<int> leafParts(root ? grid.numCells() : 0, 0);
    BOOST_CHECK_THROW(grid.loadBalance(leafParts), std::logic_error);

    std::vector<int> parts(root ? grid.numCells(/* level = */0) : 0);
    for (std::size_t cell = 0; cell < parts.size(); ++cell) {
        parts[cell] = cell % comm.size();
    }
    auto invalidParts = parts;
    if (root) {
        invalidParts.front() = comm.size();
    }
    BOOST_CHECK_THROW(grid.loadBalance(invalidParts), std::logic_error);

    GeometryCheckHandle handle;
    BOOST_REQUIRE(grid.loadBalance(handle, parts));
    BOOST_CHECK_EQUAL(grid.maxLevel(), 0);
    BOOST_CHECK_EQUAL(handle.mismatches, 0);
    // A distributed refined leaf is flat (maxLevel() is 0), so numCells() counts the refined and
    // the coarse cells this rank holds.
    BOOST_CHECK_EQUAL(handle.received, grid.numCells());

    int owned = 0;
    for (const auto& element : Dune::elements(grid.leafGridView(), Dune::Partitions::interior)) {
        ++owned;
        const int cartesian = grid.globalCell()[element.index()];
        BOOST_CHECK_NE(cartesian, 1); // the only inactive cell of the level-zero grid has Cartesian index 1
        const int levelZeroCompressed = cartesian > 1 ? cartesian - 1 : cartesian;
        BOOST_CHECK_EQUAL(levelZeroCompressed % comm.size(), comm.rank());
    }
    BOOST_CHECK_EQUAL(comm.sum(owned), 7 + 4 * 8);
}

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
    grid.processEclipseFormat(&eclGrid, &state, /* periodic_extension = */ false, /* turn_normals = */ false, /* clip_z =*/ false);
    grid.addLgrsUpdateLeafView(/* cells_per_dim_vec = */ {{2, 2, 2}},
                                                          /* startIJK_vec = */            {{0, 0, 0}},
                                                          /* endIJK_vec = */             {{6, 12, 4}},
                                                          /* lgr_name_vec = */        {"LGR1"});

    GeometryCheckHandle handle;
    if (grid.comm().size() > 1) {
        grid.loadBalance(handle, Dune::EdgeWeightMethod::uniformEdgeWgt, /* wells = */ nullptr, /* possibleFutureConnections =*/ {}, /*serialPartitioning=*/false);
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
        Opm::ConformingTest::checkUniqueGlobalIds(grid);
    }

    // Every cell keeps the id it has in the serially refined grid.
    Dune::CpGrid serial(Dune::MPIHelper::getLocalCommunicator());
    serial.setLgrBackend(Opm::Refinement::Backend::Conforming);
    serial.processEclipseFormat(&eclGrid, &state, false, false, false);
    serial.addLgrsUpdateLeafView({{2, 2, 2}}, {{0, 0, 0}}, {{6, 12, 4}}, {"LGR1"});
    const auto byCentre = [](const Dune::CpGrid& g) {
        std::map<std::array<long,3>, long> ids;
        for (const auto& e : Dune::elements(g.leafGridView(), Dune::Partitions::interior)) {
            const auto x = e.geometry().center();
            ids[{std::lround(x[0]*1e6), std::lround(x[1]*1e6), std::lround(x[2]*1e6)}] = g.globalIdSet().id(e);
        }
        return ids;
    };
    const auto reference = byCentre(serial);
    int differ = 0;
    for (const auto& [x, id] : byCentre(grid)) {
        const auto it = reference.find(x);
        differ += it == reference.end() || it->second != id;
    }
    BOOST_CHECK_EQUAL(comm.sum(differ), 0);

    // And every vertex.
    const auto vertexIds = [](const Dune::CpGrid& g) {
        std::map<std::array<long,3>, long> ids;
        for (const auto& v : Dune::vertices(g.leafGridView())) {
            const auto x = v.geometry().center();
            ids[{std::lround(x[0]*1e6), std::lround(x[1]*1e6), std::lround(x[2]*1e6)}] = g.globalIdSet().id(v);
        }
        return ids;
    };
    const auto vertexReference = vertexIds(serial);
    int vertexDiffer = 0;
    for (const auto& [x, id] : vertexIds(grid)) {
        const auto it = vertexReference.find(x);
        vertexDiffer += it == vertexReference.end() || it->second != id;
    }
    BOOST_CHECK_EQUAL(comm.sum(vertexDiffer), 0);

    // So does stableCellId(), although the distributed leaf is flat.
    const auto stableByCentre = [](const Dune::CpGrid& g) {
        const auto sid = g.stableCellId();
        std::map<std::array<long,3>, std::int64_t> ids;
        for (const auto& e : Dune::elements(g.leafGridView(), Dune::Partitions::interior)) {
            const auto x = e.geometry().center();
            ids[{std::lround(x[0]*1e6), std::lround(x[1]*1e6), std::lround(x[2]*1e6)}] = sid[e.index()];
        }
        return ids;
    };
    const auto stableReference = stableByCentre(serial);
    int stableDiffer = 0;
    for (const auto& [x, id] : stableByCentre(grid)) {
        const auto it = stableReference.find(x);
        stableDiffer += it == stableReference.end() || it->second != id;
    }
    BOOST_CHECK_EQUAL(comm.sum(stableDiffer), 0);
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
    grid.processEclipseFormat(&eclGrid, &state, /* periodic_extension = */ false, /* turn_normals = */ false, /* clip_z =*/ false);
    BOOST_REQUIRE_EQUAL(grid.comm().sum(grid.size(0)), 575);
    grid.addLgrsUpdateLeafView(/* cells_per_dim_vec = */ {{2, 2, 2}},
                                                          /* startIJK_vec = */            {{0, 0, 0}},
                                                          /* endIJK_vec = */             {{6, 12, 4}},
                                                          /* lgr_name_vec = */        {"LGR1"});

    GeometryCheckHandle handle;
    if (grid.comm().size() > 1) {
        grid.loadBalance(handle, Dune::EdgeWeightMethod::uniformEdgeWgt, /* wells = */ nullptr, /* possibleFutureConnections =*/ {}, /*serialPartitioning=*/false);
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
        BOOST_CHECK_EQUAL(handle.received, grid.leafGridView().size(0));
        Opm::ConformingTest::checkUniqueGlobalIds(grid);
        // The distributed view holds the refined leaf as one level grid; the global view keeps
        // the levels.
        BOOST_CHECK_EQUAL(grid.maxLevel(), 0);
        grid.switchToGlobalView();
        BOOST_CHECK_EQUAL(grid.maxLevel(), 1);
        grid.switchToDistributedView();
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

// The grid of a deck, refined before load balancing: by default the grid with inactive cells
// above, with its box.
void makeInactiveCellsGrid(Dune::CpGrid& grid, const std::string& deckString = inactiveCellsDeck,
                           int level0Cells = 576 - 6,
                           const std::vector<Opm::Refinement::BlockRefinement>& requests = {})
{
    const auto deck = Opm::Parser{}.parseString(deckString);
    Opm::EclipseState state(deck);
    auto eclGrid = state.getInputGrid();
    grid.setLgrBackend(Opm::Refinement::Backend::Conforming);
    grid.processEclipseFormat(&eclGrid, &state, /* periodic_extension = */ false, /* turn_normals = */ false,
                              /* clip_z = */ false);
    BOOST_REQUIRE_EQUAL(grid.comm().sum(grid.size(0)), level0Cells);
    if (requests.empty()) {
        grid.addLgrsUpdateLeafView(/* cells_per_dim_vec = */ {{2, 2, 2}},
                                   /* startIJK_vec = */      {{0, 0, 0}},
                                   /* endIJK_vec = */        {{6, 12, 4}},
                                   /* lgr_name_vec = */      {"LGR1"});
    } else {
        grid.addLgrsUpdateLeafView(requests);
    }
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

// Refines the grid with inactive cells, three wells and two groups before load balancing, and
// distributes it by a partition method: every leaf cell is on the rank of its level-zero
// ancestor, the wells are whole unless they may be distributed, and the graph partitioner keeps
// the groups whole and balances the leaf.
void distributeAndCheck(int partitionMethod, bool serialPartitioning, bool allowDistributedWells,
                        bool withTransmissibilities = false)
{
    const auto deckString = inactiveCellsWellsDeck();
    Dune::CpGrid grid;
    makeInactiveCellsGrid(grid, deckString);
    const auto wells = wellsOf(deckString);
    const auto groups = twoGroups();
    grid.setPartitionCartesianIdxGroups(groups);
    const GlobalLeaf leaf(grid);
    BOOST_REQUIRE_EQUAL(static_cast<int>(leaf.origin.size()), inactiveCellsLeafSize);
    if (grid.comm().size() == 1) {
        return;
    }
    // Transmissibilities are given per leaf face, as the simulator computes them on the leaf.
    std::vector<double> transmissibilities;
    if (withTransmissibilities) {
        transmissibilities.assign(grid.numFaces(), 0.0);
        for (const auto& element : Dune::elements(grid.leafGridView())) {
            for (const auto& intersection : Dune::intersections(grid.leafGridView(), element)) {
                transmissibilities[intersection.id()] = intersection.geometry().volume();
            }
        }
    }
    LeafIndexHandle handle;
    const auto [distributed, wellsOnRank] =
        grid.loadBalance(handle,
                         withTransmissibilities ? Dune::EdgeWeightMethod::logTransEdgeWgt
                                                : Dune::EdgeWeightMethod::uniformEdgeWgt,
                         &wells, /*possibleFutureConnections=*/{}, serialPartitioning,
                         transmissibilities.empty() ? nullptr : transmissibilities.data(),
                         /*ownersFirst=*/false, /*addCornerCells=*/false,
                         /*overlapLayers=*/1, partitionMethod, /*imbalanceTol=*/1.1, allowDistributedWells);
    BOOST_REQUIRE(distributed);
    const bool graph = (partitionMethod != Dune::PartitionMethod::simple);
    const auto owner = checkLeafPartition(grid, leaf, handle, graph ? groups : std::vector<std::set<int>>{});
    checkWells(grid, leaf, owner, wells, wellsOnRank, allowDistributedWells);
    if (graph) {
        const int most = grid.comm().max(static_cast<int>(handle.interior.size()));
        BOOST_CHECK_LT(most, 1.3 * inactiveCellsLeafSize / grid.comm().size());
    }
}

} // anonymous namespace

// The partition handed to the leaf is indexed by level-zero cell: each leaf cell takes the rank of
// its level-zero ancestor (not the one at its Cartesian index), and every rank throws when the
// partition does not hold a rank for each level-zero cell.
BOOST_AUTO_TEST_CASE(leafTakesTheRankOfItsLevelZeroAncestor)
{
    Dune::CpGrid grid;
    makeInactiveCellsGrid(grid);
    const auto& comm = grid.comm();
    const GlobalLeaf leaf(grid);
    std::vector<int> level0Part(grid.levelGridView(0).size(0));
    for (std::size_t i = 0; i < level0Part.size(); ++i) {
        level0Part[i] = static_cast<int>(i*7) % comm.size();
    }
    const auto leafPart = Opm::Refinement::leafPartitionFromLevelZero(grid, level0Part);
    for (const auto& element : Dune::elements(grid.leafGridView())) {
        BOOST_CHECK_EQUAL(leafPart[element.index()], level0Part[leaf.origin[element.index()]]);
    }
    const std::vector<int> tooShort(comm.rank() == 0 ? level0Part.size() - 1 : 0, 0);
    BOOST_CHECK_THROW(Opm::Refinement::leafPartitionFromLevelZero(grid, tooShort), std::runtime_error);
    std::vector<int> noRank(comm.rank() == 0 ? level0Part.size() : 0, 0);
    if (!noRank.empty()) {
        noRank.back() = comm.size();
    }
    BOOST_CHECK_THROW(Opm::Refinement::leafPartitionFromLevelZero(grid, noRank), std::runtime_error);
}

// Each partition method partitions level zero of a grid refined before load balancing.
BOOST_AUTO_TEST_CASE(graphPartitionerPartitionsLevelZero)
{
    distributeAndCheck(Dune::PartitionMethod::zoltanGoG, /*serialPartitioning=*/false, /*allowDistributedWells=*/false);
    distributeAndCheck(Dune::PartitionMethod::zoltanGoG, /*serialPartitioning=*/false, /*allowDistributedWells=*/true);
}

BOOST_AUTO_TEST_CASE(serialPartitioningPartitionsLevelZero)
{
    distributeAndCheck(Dune::PartitionMethod::zoltanGoG, /*serialPartitioning=*/true, /*allowDistributedWells=*/false);
    distributeAndCheck(Dune::PartitionMethod::zoltanGoG, /*serialPartitioning=*/true, /*allowDistributedWells=*/true);
}

// Zoltan partitions level zero on the graph of GraphOfGrid.
BOOST_AUTO_TEST_CASE(zoltanPartitionsLevelZero)
{
    distributeAndCheck(Dune::PartitionMethod::zoltan, /*serialPartitioning=*/false, /*allowDistributedWells=*/false);
    distributeAndCheck(Dune::PartitionMethod::zoltan, /*serialPartitioning=*/true, /*allowDistributedWells=*/true);
}

// The simple partitioner partitions level zero by Cartesian index, and keeps a well whole that
// its partition splits (P2, on two and four ranks) by moving level-zero cells.
BOOST_AUTO_TEST_CASE(simplePartitionerPartitionsLevelZero)
{
    distributeAndCheck(Dune::PartitionMethod::simple, /*serialPartitioning=*/false, /*allowDistributedWells=*/false);
}

// METIS partitions the graph of the leaf: every rank refuses.
BOOST_AUTO_TEST_CASE(metisIsRefused)
{
    Dune::CpGrid grid;
    makeInactiveCellsGrid(grid);
    if (grid.comm().size() == 1) {
        return;
    }
    LeafIndexHandle handle;
    BOOST_CHECK_THROW(grid.loadBalance(handle, Dune::EdgeWeightMethod::uniformEdgeWgt, /*wells=*/nullptr,
                                       /*possibleFutureConnections=*/{}, /*serialPartitioning=*/true,
                                       /*transmissibilities=*/nullptr, /*ownersFirst=*/false,
                                       /*addCornerCells=*/false, /*overlapLayers=*/1, Dune::PartitionMethod::metis),
                      std::logic_error);
}

// A given partition is one of the compressed level-zero cells; each leaf cell goes where its
// level-zero cell is given.
BOOST_AUTO_TEST_CASE(givenPartitionOfLevelZero)
{
    const auto deckString = inactiveCellsWellsDeck();
    Dune::CpGrid grid;
    makeInactiveCellsGrid(grid, deckString);
    const auto wells = wellsOf(deckString);
    const GlobalLeaf leaf(grid);
    const auto& comm = grid.comm();
    if (comm.size() == 1) {
        return;
    }
    // Slabs in I, by the Cartesian index of each level-zero cell.
    std::vector<int> parts;
    if (comm.rank() == 0) {
        for (const int cartesian : grid.currentData().front()->globalCell()) {
            parts.push_back(std::min(comm.size() - 1, (cartesian % 12) * comm.size() / 12));
        }
    }
    LeafIndexHandle handle;
    const auto [distributed, wellsOnRank] = grid.loadBalance(handle, parts, &wells);
    BOOST_REQUIRE(distributed);
    const auto owner = checkLeafPartition(grid, leaf, handle, /*groups=*/{});
    for (std::size_t c = 0; c < owner.size(); ++c) {
        BOOST_CHECK_EQUAL(owner[c], std::min(comm.size() - 1, (leaf.cartesian[c] % 12) * comm.size() / 12));
    }
    checkWells(grid, leaf, owner, wells, wellsOnRank, /*distributed=*/true);
}

// The graph of level zero weighs each level-zero face with the transmissibilities of the leaf
// faces between the leaf cells of its two cells: with unit leaf transmissibilities, 1 between two
// cells outside the box, and 4 (2x2 leaf faces) on a face of a refined host.
BOOST_AUTO_TEST_CASE(levelZeroGraphSumsTheLeafTransmissibilities)
{
    Dune::CpGrid grid;
    makeInactiveCellsGrid(grid);
    const std::vector<double> unit(grid.numFaces(), 1.0);
    const auto transmissibilities = Opm::Refinement::levelZeroTransmissibilities(grid, unit.data());
    BOOST_REQUIRE_EQUAL(static_cast<int>(transmissibilities.size()), grid.numFaces(0));
    const auto& globalCell = grid.currentData().front()->globalCell();
    const auto inBox = [&globalCell](int cell) { return globalCell[cell] % 12 < 6; };
    for (int face = 0; face < grid.numFaces(0); ++face) {
        const int cell0 = grid.faceCell(face, 0, 0);
        const int cell1 = grid.faceCell(face, 1, 0);
        if (cell0 >= 0 && cell1 >= 0) {
            BOOST_CHECK_EQUAL(transmissibilities[face], (inBox(cell0) || inBox(cell1)) ? 4.0 : 1.0);
        }
    }
    // Distributed with the leaf transmissibilities as edge weights.
    distributeAndCheck(Dune::PartitionMethod::zoltanGoG, /*serialPartitioning=*/false,
                       /*allowDistributedWells=*/false, /*withTransmissibilities=*/true);
    distributeAndCheck(Dune::PartitionMethod::zoltanGoG, /*serialPartitioning=*/true,
                       /*allowDistributedWells=*/false, /*withTransmissibilities=*/true);
}

// A host whose children the box's MINPV all removed has no leaf cell; a given partition of level
// zero is still followed exactly.
BOOST_AUTO_TEST_CASE(givenPartitionWithAHostWithoutLeafCells)
{
    const auto deck = Opm::Parser{}.parseString(R"(RUNSPEC
DIMENS
 6 6 2 /
GRID
CARFIN
'LGR1' 2 4 2 4 1 2 6 6 4 /
ENDFIN
DX
 72*1 /
DY
 72*1 /
DZ
 72*1 /
TOPS
 36*0 /
PORO
 72*0.2 /
)");
    Opm::EclipseState state(deck);
    auto eclGrid = state.getInputGrid();
    Dune::CpGrid grid;
    grid.setLgrBackend(Opm::Refinement::Backend::Conforming);
    grid.processEclipseFormat(&eclGrid, &state, /* periodic_extension = */ false, /* turn_normals = */ false,
                              /* clip_z = */ false);
    // The box I 2-4, J 2-4, K 1-2 (1-based) refined 2x2x2; the 8 children of host (3,3,1) removed.
    Opm::Refinement::BlockRefinement box;
    box.name = "LGR1";
    box.cellsPerDim = {2, 2, 2};
    box.startIJK = {1, 1, 0};
    box.endIJK = {4, 4, 2};
    box.minpvRemoved.assign(6*6*4, 0);
    for (int k = 0; k < 2; ++k) {
        for (int j = 0; j < 2; ++j) {
            for (int i = 0; i < 2; ++i) {
                box.minpvRemoved[(2 + i) + 6*((2 + j) + 6*k)] = 1;
            }
        }
    }
    grid.addLgrsUpdateLeafView({box});
    const auto& comm = grid.comm();
    BOOST_REQUIRE_EQUAL(comm.sum(grid.levelGridView(0).size(0)), 72);
    BOOST_REQUIRE_EQUAL(comm.sum(grid.size(0)), 72 - 18 + 17*8);
    const GlobalLeaf leaf(grid);
    if (comm.size() == 1) {
        return;
    }
    // Slabs in I, by the Cartesian index of each level-zero cell.
    const auto slab = [&comm](int cartesian) { return std::min(comm.size() - 1, (cartesian % 6) * comm.size() / 6); };
    std::vector<int> parts;
    if (comm.rank() == 0) {
        for (const int cartesian : grid.currentData().front()->globalCell()) {
            parts.push_back(slab(cartesian));
        }
    }
    LeafIndexHandle handle;
    BOOST_REQUIRE(grid.loadBalance(handle, parts));
    const auto owner = checkLeafPartition(grid, leaf, handle, /*groups=*/{});
    for (std::size_t c = 0; c < owner.size(); ++c) {
        BOOST_CHECK_EQUAL(owner[c], slab(leaf.cartesian[c]));
    }
}

// A well completed only in LGR cells (COMPDATL) goes to the level-zero cells that hold them:
// its hosts, the columns (1,1) and (6,12) (I,J from 1) of the box, stay on one rank, and that
// rank reports the well, on every partition path that keeps wells whole.
BOOST_AUTO_TEST_CASE(wellInAnLgrStaysWithItsHosts)
{
    const auto deckString = std::string(R"(RUNSPEC
OIL
WATER
START
 1 'JAN' 2015 /
WELLDIMS
 1 16 1 1 /
)") + inactiveCellsDeck.substr(std::string("RUNSPEC\n").size()) + R"(SCHEDULE
WELSPECL
 'Q1' 'G1' 'LGR1' 1 1 1* 'OIL' /
/
COMPDATL
 'Q1' 'LGR1' 1 1 1 8 'OPEN' 1* 1* 0.5 /
 'Q1' 'LGR1' 12 24 1 8 'OPEN' 1* 1* 0.5 /
/
END
)";
    std::set<int> hosts;
    for (int k = 0; k < 4; ++k) {
        hosts.insert(0 + 12*0 + 144*k);
        hosts.insert(5 + 12*11 + 144*k);
    }
    for (const auto& [method, serial, distributedWells] :
             std::vector<std::tuple<int, bool, bool>>{{Dune::PartitionMethod::zoltanGoG, false, false},
                                                      {Dune::PartitionMethod::zoltanGoG, true, false},
                                                      {Dune::PartitionMethod::zoltan, false, false},
                                                      {Dune::PartitionMethod::simple, false, false},
                                                      {Dune::PartitionMethod::zoltanGoG, false, true}}) {
        Dune::CpGrid grid;
        makeInactiveCellsGrid(grid, deckString);
        const auto wells = wellsOf(deckString);
        BOOST_REQUIRE_EQUAL(wells.size(), 1u);
        const GlobalLeaf leaf(grid);
        // The well's cells are its hosts, the level-zero cells.
        const Dune::cpgrid::WellConnections wellCells(wells, /* possibleFutureConnections = */ {}, grid);
        if (grid.comm().rank() == 0) {
            std::set<int> cartesian;
            for (const int cell : wellCells[0]) {
                cartesian.insert(grid.currentData().front()->globalCell()[cell]);
            }
            BOOST_CHECK(cartesian == hosts);
        }
        if (grid.comm().size() == 1) {
            continue;
        }
        LeafIndexHandle handle;
        const auto [distributed, wellsOnRank] =
            grid.loadBalance(handle, Dune::EdgeWeightMethod::uniformEdgeWgt, &wells,
                             /*possibleFutureConnections=*/{}, serial,
                             /*transmissibilities=*/nullptr, /*ownersFirst=*/false, /*addCornerCells=*/false,
                             /*overlapLayers=*/1, method, /*imbalanceTol=*/1.1, distributedWells);
        BOOST_REQUIRE(distributed);
        const auto owner = checkLeafPartition(grid, leaf, handle, /*groups=*/{});
        std::set<int> ranks;
        for (std::size_t c = 0; c < owner.size(); ++c) {
            if (hosts.count(leaf.cartesian[c]) > 0) {
                ranks.insert(owner[c]);
            }
        }
        if (!distributedWells) {
            BOOST_CHECK_EQUAL(ranks.size(), 1u);
        }
        BOOST_REQUIRE_EQUAL(wellsOnRank.size(), 1u);
        BOOST_CHECK_EQUAL(wellsOnRank[0].second, ranks.count(grid.comm().rank()) > 0);
    }
}

namespace
{

// Gathers each distributed cell's volume and centroid. gatherData hands every rank the data
// of the whole global grid; only rank 0 holds that grid, and compares with its own cells.
class GatherCheckHandle
{
public:
    using DataType = double;
    explicit GatherCheckHandle(bool root) : root_(root) {}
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
        std::array<double, 4> value;
        for (auto& v : value) {
            buffer.read(v);
        }
        if (!root_) {
            return;
        }
        const auto geometry = e.geometry();
        double mismatch = std::abs(value[0] - geometry.volume());
        for (int d = 0; d < 3; ++d) {
            mismatch = std::max(mismatch, std::abs(value[1 + d] - geometry.center()[d]));
        }
        mismatches += (mismatch > 1e-10) ? 1 : 0;
        ++received;
    }
    int mismatches = 0;
    int received = 0;
private:
    bool root_;
};

} // anonymous namespace

// Data moves between the global grid that was distributed and the distributed one, both ways:
// for a grid refined before load balancing that is the global leaf; distributed with level = 0
// it is level zero.
BOOST_AUTO_TEST_CASE(dataMovesBetweenTheDistributedGridAndItsGlobalGrid)
{
    for (const int level : {-1, 0}) {
        Dune::CpGrid grid;
        makeInactiveCellsGrid(grid);
        const auto& comm = grid.comm();
        const int globalSize = (level == 0) ? grid.levelGridView(0).size(0) : grid.leafGridView().size(0);
        if (comm.size() == 1) {
            continue;
        }
        GeometryCheckHandle scattered;
        grid.loadBalance(scattered, /*wells=*/nullptr, /*possibleFutureConnections=*/{}, /*transmissibilities=*/nullptr,
                         /*overlapLayers=*/1, Dune::PartitionMethod::zoltanGoG, level);
        BOOST_CHECK_EQUAL(comm.sum(scattered.mismatches), 0);
        BOOST_CHECK_EQUAL(scattered.received, grid.leafGridView().size(0));
        // With cells inactive by ACTNUM inside and outside the box, every cell of the global grid
        // is an interior cell of one rank, the grid keeps its volume, and the ids are unique.
        int interior = 0;
        double volume = 0.0;
        for (const auto& element : Dune::elements(grid.leafGridView(), Dune::Partitions::interior)) {
            ++interior;
            volume += element.geometry().volume();
        }
        BOOST_CHECK_EQUAL(comm.sum(interior), comm.max(globalSize));
        BOOST_CHECK_CLOSE(comm.sum(volume), 570.0, 1e-10);
        Opm::ConformingTest::checkUniqueGlobalIds(grid);

        // Gathered: each global cell gets the data of its distributed copy, once.
        GatherCheckHandle gathered(comm.rank() == 0);
        grid.gatherData(gathered);
        BOOST_CHECK_EQUAL(comm.sum(gathered.mismatches), 0);
        BOOST_CHECK_EQUAL(comm.sum(gathered.received), comm.max(globalSize));
    }
}

namespace
{

// A unit-cell grid of nx x ny x 1 from a deck, with the CARFIN boxes and the schedule given.
std::string unitDeck(int nx, int ny, const std::string& carfin, const std::string& schedule)
{
    const std::string n = std::to_string(nx*ny);
    return "RUNSPEC\nDIMENS\n " + std::to_string(nx) + " " + std::to_string(ny) + " 1 /\nOIL\nWATER\n"
        "START\n 1 'JAN' 2015 /\nWELLDIMS\n 2 8 1 2 /\nGRID\n" + carfin
        + "DX\n " + n + "*1 /\nDY\n " + n + "*1 /\nDZ\n " + n + "*1 /\nTOPS\n " + n + "*0 /\n"
        + "PORO\n " + n + "*0.2 /\nPERMX\n " + n + "*100 /\nPERMY\n " + n + "*100 /\nPERMZ\n " + n + "*100 /\n"
        + "SCHEDULE\n" + schedule + "END\n";
}

// The Cartesian indices of the well cells of the first well.
std::set<int> wellCartesianCells(const Dune::CpGrid& grid, const std::vector<Dune::cpgrid::OpmWellType>& wells)
{
    const Dune::cpgrid::WellConnections cells(wells, /* possibleFutureConnections = */ {}, grid);
    std::set<int> cartesian;
    for (const int cell : cells[0]) {
        cartesian.insert(grid.currentData().front()->globalCell()[cell]);
    }
    return cartesian;
}

Opm::Refinement::BlockRefinement unitBox(const std::string& name, std::array<int,3> start, std::array<int,3> end)
{
    Opm::Refinement::BlockRefinement box;
    box.name = name;
    box.cellsPerDim = {2, 2, 1};
    box.startIJK = start;
    box.endIJK = end;
    return box;
}

} // anonymous namespace

// A well completed in an LGR (COMPDATL) is put on the host of its cell in the LGR of that name,
// whatever the order the LGRs are added in; if the grid does not hold that LGR, the well has no
// cell, as a well whose cells are all inactive.
BOOST_AUTO_TEST_CASE(wellInAnLgrIsFoundByTheLgrName)
{
    // NEAR is LGR 1 of the deck, FAR LGR 2; the well is in FAR's cell (2,2), on host (8,8).
    const auto deckString = unitDeck(/* nx = */ 8, /* ny = */ 8,
        "CARFIN\n'NEAR' 1 1 1 1 1 1 2 2 1 /\nENDFIN\nCARFIN\n'FAR' 8 8 8 8 1 1 2 2 1 /\nENDFIN\n",
        "WELSPECL\n 'W' 'G' 'FAR' 2 2 1* 'OIL' /\n/\nCOMPDATL\n 'W' 'FAR' 2 2 1 1 'OPEN' 1* 1* 0.5 /\n/\n");
    const auto wells = wellsOf(deckString);
    const auto near = unitBox("NEAR", /* start = */ {0, 0, 0}, /* end = */ {1, 1, 1});
    const auto far = unitBox("FAR", /* start = */ {7, 7, 0}, /* end = */ {8, 8, 1});
    for (const auto& [requests, host] :
             std::vector<std::pair<std::vector<Opm::Refinement::BlockRefinement>, std::set<int>>>{
                 {{near, far}, {7 + 8*7}}, {{far, near}, {7 + 8*7}}, {{far}, {7 + 8*7}}, {{near}, {}}}) {
        Dune::CpGrid grid;
        makeInactiveCellsGrid(grid, deckString, /*level0Cells=*/64, requests);
        if (grid.comm().rank() == 0) {
            BOOST_CHECK(wellCartesianCells(grid, wells) == host);
        }
    }
}

// A host whose children the box's MINPV all removed has no leaf cell: a connection there is
// like one in an inactive cell. The rank that reports the well is the one holding its other host.
BOOST_AUTO_TEST_CASE(wellConnectionInAHostWithoutLeafCells)
{
    const auto deckString = unitDeck(/* nx = */ 4, /* ny = */ 4, "CARFIN\n'L1' 1 2 1 1 1 1 4 2 1 /\nENDFIN\n",
        "WELSPECS\n 'W' 'G' 1 1 1* 'OIL' /\n/\nCOMPDAT\n 'W' 1 1 1 1 'OPEN' 1* 1* 0.5 /\n 'W' 4 4 1 1 'OPEN' 1* 1* 0.5 /\n/\n");
    const auto wells = wellsOf(deckString);
    auto box = unitBox("L1", /* start = */ {0, 0, 0}, /* end = */ {2, 1, 1});
    box.minpvRemoved.assign(4*2*1, 0);
    for (const int child : {0, 1, 4, 5}) {   // the children of host (1,1)
        box.minpvRemoved[child] = 1;
    }
    Dune::CpGrid grid;
    makeInactiveCellsGrid(grid, deckString, /*level0Cells=*/16, {box});
    const auto& comm = grid.comm();
    if (comm.rank() == 0) {
        BOOST_CHECK(wellCartesianCells(grid, wells) == std::set<int>{3 + 4*3});
    }
    if (comm.size() == 1 || comm.size() > 4) {
        return;
    }
    // Slabs in I: host (1,1) on rank 0, host (4,4) on the last rank.
    const GlobalLeaf leaf(grid);
    std::vector<int> parts;
    if (comm.rank() == 0) {
        for (const int cartesian : grid.currentData().front()->globalCell()) {
            parts.push_back((cartesian % 4) * comm.size() / 4);
        }
    }
    LeafIndexHandle handle;
    const auto [distributed, wellsOnRank] = grid.loadBalance(handle, parts, &wells);
    BOOST_REQUIRE(distributed);
    BOOST_REQUIRE_EQUAL(wellsOnRank.size(), 1u);
    BOOST_CHECK_EQUAL(wellsOnRank[0].second, comm.rank() == comm.size() - 1);
}

// The distributed leaf of a grid refined before load balancing has every cell on level 0.
// faceCenterEcl() gives each of its faces the centre the face has on the refined grid: on a
// box side that a fault crosses, and between two boxes refined by different factors.
BOOST_AUTO_TEST_CASE(faceCentresOfTheDistributedLeafAreThoseOfTheRefinedGrid)
{
    using namespace Opm::ConformingTest;
    // Layers bent by i*j, so that the faces are not planar; in the first grid the cells
    // i >= 4 are 0.6 deeper.
    const auto faulted = makeGrid({8, 4, 2}, [](int i_, int j_, int k_) {
        return 2.0*nodeOf(k_) + 0.15*nodeOf(i_)*nodeOf(j_) + ((cellOf(i_) >= 4) ? 0.6 : 0.0);
    });
    const auto bent = makeGrid({8, 4, 2}, [](int i_, int j_, int k_) {
        return 2.0*nodeOf(k_) + 0.15*nodeOf(i_)*nodeOf(j_);
    });
    const std::vector<std::pair<TestGrdecl, std::vector<Opm::Refinement::BlockRefinement>>> cases {
        { faulted, { box("LGR1", {2,2,2}, {4,0,0}, {6,4,2}) } },
        { bent, { box("LGR1", {2,2,2}, {1,0,0}, {3,4,2}), box("LGR2", {4,4,4}, {3,0,0}, {5,4,2}) } },
    };
    for (const auto& [g, requests] : cases) {
        std::ostringstream deck;
        deck << "RUNSPEC\nDIMENS\n 8 4 2 /\nGRID\nCOORD\n";
        for (const double x : g.coord) {
            deck << ' ' << x;
        }
        deck << " /\nZCORN\n";
        for (const double z : g.zcorn) {
            deck << ' ' << z;
        }
        deck << " /\nPORO\n 64*0.2 /\n";
        Opm::EclipseState state(Opm::Parser{}.parseString(deck.str()));
        auto eclGrid = state.getInputGrid();
        Dune::CpGrid grid;
        grid.setLgrBackend(Opm::Refinement::Backend::Conforming);
        grid.processEclipseFormat(&eclGrid, &state, /* periodic_extension = */ false, /* turn_normals = */ false,
                                  /* clip_z = */ false);
        useConformingBuilder(grid, g);
        grid.addLgrsUpdateLeafView(requests);
        const auto& comm = grid.comm();

        // Each face of the refined grid on rank 0, by its cell's and its own centre and its
        // side in the cell: the face centre.
        using Key = std::array<long long, 7>;
        auto keyOf = [](const auto& cell, const auto& face, int side) {
            auto round = [](double x) { return std::llround(x*1e7); };
            return Key{ round(cell[0]), round(cell[1]), round(cell[2]),
                        round(face[0]), round(face[1]), round(face[2]), side };
        };
        std::vector<double> refined;
        if (comm.rank() == 0) {
            const auto& view = grid.leafGridView();
            for (const auto& element : Dune::elements(view)) {
                for (const auto& intersection : Dune::intersections(view, element)) {
                    const int side = intersection.indexInInside();
                    const auto c = element.geometry().center();
                    const auto f = intersection.geometry().center();
                    const auto center = grid.faceCenterEcl(view.indexSet().index(element), side, intersection);
                    for (const double v : { c[0], c[1], c[2], f[0], f[1], f[2], double(side),
                                            center[0], center[1], center[2] }) {
                        refined.push_back(v);
                    }
                }
            }
        }
        int size = static_cast<int>(refined.size());
        comm.broadcast(&size, 1, 0);
        refined.resize(size);
        comm.broadcast(refined.data(), size, 0);
        std::map<Key, std::array<double,3>> centreOf;
        for (int i = 0; i + 10 <= size; i += 10) {
            centreOf[keyOf(std::array{refined[i], refined[i+1], refined[i+2]},
                           std::array{refined[i+3], refined[i+4], refined[i+5]},
                           static_cast<int>(refined[i+6]))] = { refined[i+7], refined[i+8], refined[i+9] };
        }

        if (comm.size() > 1) {
            grid.loadBalance(Dune::EdgeWeightMethod::uniformEdgeWgt, /* wells = */ nullptr);
            BOOST_CHECK_EQUAL(grid.maxLevel(), 0);
        }
        int missing = 0;
        int differing = 0;
        const auto& view = grid.leafGridView();
        for (const auto& element : Dune::elements(view, Dune::Partitions::interior)) {
            for (const auto& intersection : Dune::intersections(view, element)) {
                const int side = intersection.indexInInside();
                const auto it = centreOf.find(keyOf(element.geometry().center(), intersection.geometry().center(), side));
                if (it == centreOf.end()) {
                    ++missing;
                    continue;
                }
                const auto center = grid.faceCenterEcl(view.indexSet().index(element), side, intersection);
                for (int d = 0; d < 3; ++d) {
                    if (std::abs(center[d] - it->second[d]) > 1e-12) {
                        ++differing;
                        break;
                    }
                }
            }
        }
        BOOST_CHECK_EQUAL(comm.sum(missing), 0);
        BOOST_CHECK_EQUAL(comm.sum(differing), 0);
    }
}

// The distributed leaf of a grid refined before load balancing is refined: globalRefine()
// refuses it on every rank as it refuses a grid with levels, also with a builder set.
BOOST_AUTO_TEST_CASE(theDistributedLeafIsNotRefinedAgain)
{
    using namespace Opm::ConformingTest;
    Dune::CpGrid grid;
    const auto& comm = grid.comm();
    if (comm.size() == 1) {
        return;
    }
    makeRefinedGrid(grid);
    grid.loadBalance(Dune::EdgeWeightMethod::uniformEdgeWgt, /* wells = */ nullptr);
    BOOST_REQUIRE_EQUAL(grid.maxLevel(), 0);
    BOOST_REQUIRE(grid.leafHasParentCellIndices());
    const auto cells = grid.size(0);
    const auto g = makeGrid({12, 1, 1}, flat);
    useConformingBuilder(grid, g);
    BOOST_CHECK_EXCEPTION(grid.globalRefine(1), std::logic_error, [](const std::logic_error& e) {
        return std::string(e.what()).find("refines an unrefined grid once") != std::string::npos;
    });
    BOOST_CHECK_EQUAL(grid.size(0), cells);
}

// globalRefine(1) on a distributed grid that is not refined: the whole-grid box would span
// the ranks, so the Conforming backend refuses it on every rank, and says why.
BOOST_AUTO_TEST_CASE(aDistributedGridIsNotRefinedGlobally)
{
    using namespace Opm::ConformingTest;
    Dune::CpGrid grid;
    const auto& comm = grid.comm();
    if (comm.size() == 1) {
        return;
    }
    const std::array<int,3> dims = {8, 2, 2};
    const auto g = makeGrid(dims, [](int, int, int k_) { return double(nodeOf(k_)); });
    grid.createCartesian(dims, /* cellSize = */ {1.0, 1.0, 1.0}); // unit cells, matching g
    // Columns of cells, one block of them per rank.
    std::vector<int> parts(static_cast<std::size_t>(dims[0])*dims[1]*dims[2]);
    for (std::size_t cell = 0; cell < parts.size(); ++cell) {
        parts[cell] = static_cast<int>(cell % dims[0]) * comm.size() / dims[0];
    }
    grid.loadBalance(parts, /* ownersFirst = */ false, /* addCornerCells = */ true, /* overlapLayers = */ 1);
    useConformingBuilder(grid, g);
    BOOST_REQUIRE_EQUAL(grid.maxLevel(), 0);
    const auto cells = grid.size(0);
    BOOST_CHECK_EXCEPTION(grid.globalRefine(1), std::logic_error, [](const std::logic_error& e) {
        return std::string(e.what()).find("cannot refine a distributed grid globally") != std::string::npos;
    });
    BOOST_CHECK_EQUAL(grid.size(0), cells);
}

// leafHasParentCellIndices(): false on a grid without refinement; on a refined grid that is
// not distributed, on either backend, true on the rank that holds it and false on the ranks
// that hold none of its cells; on the distributed leaf of a grid refined before load
// balancing, whose maxLevel() is 0, true on every rank.
BOOST_AUTO_TEST_CASE(leafHasParentCellIndicesOnPlainRefinedAndDistributedGrids)
{
    Dune::CpGrid plain;
    plain.createCartesian({12, 1, 1}, {1.0, 1.0, 1.0});
    BOOST_CHECK(!plain.leafHasParentCellIndices());

    Dune::CpGrid trilinear;
    trilinear.createCartesian({12, 1, 1}, {1.0, 1.0, 1.0});
    trilinear.addLgrsUpdateLeafView(/* cells_per_dim_vec = */ {{2, 2, 2}},
                                    /* startIJK_vec = */      {{2, 0, 0}},
                                    /* endIJK_vec = */        {{6, 1, 1}},
                                    /* lgr_name_vec = */      {"LGR1"});
    BOOST_CHECK_EQUAL(trilinear.leafHasParentCellIndices(), trilinear.size(0) > 0);

    Dune::CpGrid grid;
    makeRefinedGrid(grid);
    BOOST_CHECK_EQUAL(grid.leafHasParentCellIndices(), grid.size(0) > 0);
    if (grid.comm().size() > 1) {
        grid.loadBalance(Dune::EdgeWeightMethod::uniformEdgeWgt, /* wells = */ nullptr);
        BOOST_REQUIRE_EQUAL(grid.maxLevel(), 0);
        BOOST_CHECK(grid.leafHasParentCellIndices());
    }
}
