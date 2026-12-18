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

  Tests CpGrid::setPartitionCartesianIdxGroups - the API that asks load balancing
  to keep groups of cells (e.g. LGR refinement boxes) on one rank, by
  contracting each group into a single partition-graph vertex.
*/
#include <config.h>

#define BOOST_TEST_MODULE PartitionCellGroupsTest
#include <boost/test/unit_test.hpp>

#include <opm/grid/CpGrid.hpp>
#include <opm/grid/GraphOfGridWrappers.hpp>
#include <opm/grid/cpgpreprocess/preprocess.h>

#include <tests/cpgrid/lgr/ConformingTestHelpers.hpp>

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>

#include <opm/input/eclipse/Schedule/Well/Well.hpp>
#include <opm/input/eclipse/Schedule/Well/WellConnections.hpp>

#include <dune/common/parallel/mpihelper.hh>

#include <array>
#include <set>
#include <vector>

struct MPIFixture
{
    MPIFixture()
    {
        auto& argv = boost::unit_test::framework::master_test_suite().argv;
        auto& argc = boost::unit_test::framework::master_test_suite().argc;
        Dune::MPIHelper::instance(argc, argv);
    }
};
BOOST_GLOBAL_FIXTURE(MPIFixture);

BOOST_AUTO_TEST_CASE(roundTrip)
{
    Dune::CpGrid grid;
    grid.createCartesian(/* dims = */ {{8, 8, 4}}, /* cellSize = */ {{8.0, 8.0, 4.0}});

    BOOST_CHECK(grid.partitionCartesianIdxGroups().empty());

    std::set<int> box;
    for (int k = 1; k < 3; ++k) {
        for (int j = 2; j < 5; ++j) {
            for (int i = 2; i < 5; ++i) {
                box.insert(i + 8*j + 64*k);
            }
        }
    }
    grid.setPartitionCartesianIdxGroups({box});
    BOOST_REQUIRE_EQUAL(grid.partitionCartesianIdxGroups().size(), 1u);
    BOOST_CHECK(grid.partitionCartesianIdxGroups()[0] == box);
}

namespace
{

std::set<int> cartesianOf(const Dune::CpGrid& grid, const std::set<int>& compressed)
{
    std::set<int> out;
    for (const int c : compressed) {
        out.insert(grid.currentData().front()->globalCell()[c]);
    }
    return out;
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(haloGrowsGroupByLayers)
{
    Dune::CpGrid grid(Dune::MPIHelper::getLocalCommunicator());
    const std::array<int, 3> dims = {{12, 12, 4}};
    grid.createCartesian(dims, /* cellSize = */ {{12.0, 12.0, 4.0}});
    // The box has 3x3x2 = 18 Cartesian indices.
    std::set<int> box;
    for (int k = 1; k < 3; ++k) {
        for (int j = 4; j < 7; ++j) {
            for (int i = 4; i < 7; ++i) {
                box.insert(i + dims[0]*j + dims[0]*dims[1]*k);
            }
        }
    }
    for (const auto& [halo, expected] : std::vector<std::pair<int,std::size_t>>{{0, 18}, {1, 5*5*4}, {2, 7*7*4}}) {
        grid.setPartitionCartesianIdxGroups({box}, halo);
        const auto groups = Opm::partitionCellGroupsWithHalo(grid);
        BOOST_REQUIRE_EQUAL(groups.size(), 1u);
        BOOST_CHECK_EQUAL(groups[0].size(), expected);
    }
}

// The same box with the column (5,5) through it inactive: each halo loses that column's cells.
BOOST_AUTO_TEST_CASE(haloSkipsAnInactiveColumn)
{
    const std::array<int, 3> dims = {{12, 12, 4}};
    auto g = Opm::ConformingTest::makeGrid(dims, [](int, int, int k_) { return double(Opm::ConformingTest::nodeOf(k_)); });
    g.actnum.assign(dims[0]*dims[1]*dims[2], 1);
    for (int k = 0; k < dims[2]; ++k) {
        g.actnum[5 + dims[0]*5 + dims[0]*dims[1]*k] = 0;
    }
    Dune::CpGrid grid(Dune::MPIHelper::getLocalCommunicator());
    grid.processEclipseFormat(g.raw(), /* remove_ij_boundary = */ false);
    // The box has 3x3x2 = 18 Cartesian indices, 2 of them in the inactive column.
    std::set<int> box;
    for (int k = 1; k < 3; ++k) {
        for (int j = 4; j < 7; ++j) {
            for (int i = 4; i < 7; ++i) {
                box.insert(i + dims[0]*j + dims[0]*dims[1]*k);
            }
        }
    }
    for (const auto& [halo, expected] :
             std::vector<std::pair<int,std::size_t>>{{0, 18 - 2}, {1, 5*5*4 - 4}, {2, 7*7*4 - 4}}) {
        grid.setPartitionCartesianIdxGroups({box}, halo);
        const auto groups = Opm::partitionCellGroupsWithHalo(grid);
        BOOST_REQUIRE_EQUAL(groups.size(), 1u);
        BOOST_CHECK_EQUAL(groups[0].size(), expected);
    }
}

BOOST_AUTO_TEST_CASE(weightsGradedAndNestedBoxesBeforeContraction)
{
    const auto deck = Opm::Parser{}.parseString(R"(RUNSPEC
DIMENS
 6 3 3 /
GRID
DX
 54*1 /
DY
 54*1 /
DZ
 54*1 /
BOX
 1 6 1 3 1 1 /
TOPS
 18*0 /
ENDBOX
PORO
 54*0.2 /
ACTNUM
 0 53*1 /
CARFIN
'OUTER' 3 4 2 2 2 2 7 3 3 /
NXFIN
 3 4 /
ENDFIN
CARFIN
'NESTED' 3 4 2 2 2 2 4 2 2 0 'OUTER' /
ENDFIN
)");
    Opm::EclipseState state(deck);
    auto eclGrid = state.getInputGrid();
    Dune::CpGrid grid(Dune::MPIHelper::getLocalCommunicator());
    grid.setLgrBackend(Opm::Refinement::Backend::Conforming);
    grid.processEclipseFormat(&eclGrid, &state, /* periodic_extension = */ false, /* turn_normals = */ false, /* clip_z = */ false);
    BOOST_REQUIRE_EQUAL(grid.size(0), 53);
    BOOST_REQUIRE_EQUAL(grid.maxLevel(), 0);

    // The two hosts' compressed indices are one less than their Cartesian indices.
    const int firstHost = 25;
    const int secondHost = 26;
    Opm::GraphOfGrid graph(grid);
    Opm::addRefinedCellWeights(graph);
    BOOST_CHECK_EQUAL(graph.getVertex(firstHost).weight, 1);

    grid.setPartitionCartesianIdxGroups({{26, 27}}, 1);
    Opm::addRefinedCellWeights(graph);
    // The nested box replaces one child in each graded host with eight children.
    BOOST_CHECK_EQUAL(graph.getVertex(firstHost).weight, 27 + 7);
    BOOST_CHECK_EQUAL(graph.getVertex(secondHost).weight, 36 + 7);
    BOOST_CHECK_EQUAL(graph.getVertex(0).weight, 1);

    Opm::addPartitionCellGroups(graph);
    // The 4x3x3 group contains two refined hosts and 34 unrefined halo cells.
    BOOST_CHECK_EQUAL(graph.getVertex(firstHost).weight, (27 + 7) + (36 + 7) + 34);
    BOOST_CHECK_EQUAL(graph.getVertex(secondHost).weight, graph.getVertex(firstHost).weight);
}

// The halo follows real connections: across a fault thrown 3.5 layers, a box
// cell's neighbours are several layers away in k, out of reach of an IJK halo.
BOOST_AUTO_TEST_CASE(haloReachesAcrossFault)
{
    const int nx = 2, ny = 1, nz = 8;
    const auto g = Opm::ConformingTest::makeGrid({{nx, ny, nz}}, [](int i_, int, int k_) {
        return Opm::ConformingTest::nodeOf(k_) + ((Opm::ConformingTest::cellOf(i_) == 1) ? 3.5 : 0.0);
    });

    Dune::CpGrid grid(Dune::MPIHelper::getLocalCommunicator());
    grid.processEclipseFormat(g.raw(), /* remove_ij_boundary = */ false);
    // Box cell (0,0,5), depth 5-6: across the fault it meets (1,0,1) and (1,0,2).
    grid.setPartitionCartesianIdxGroups({{0 + nx*5}}, /* haloLayers = */ 1);
    const auto groups = Opm::partitionCellGroupsWithHalo(grid);
    BOOST_REQUIRE_EQUAL(groups.size(), 1u);
    const auto cells = cartesianOf(grid, groups[0]);
    BOOST_CHECK(cells.count(1 + nx*1) == 1);
    BOOST_CHECK(cells.count(1 + nx*2) == 1);
}

BOOST_AUTO_TEST_CASE(emptyGroupsDoNotPerturbLoadBalance)
{
    // With no groups set, load balancing must behave exactly as before:
    // the contraction hook is a no-op. (Regression guard for the
    // GraphOfGridWrappers change.)
    Dune::CpGrid grid;
    grid.createCartesian(/* dims = */{{8, 8, 4}}, /* cellSize =*/ {{8.0, 8.0, 4.0}});
    BOOST_CHECK(grid.partitionCartesianIdxGroups().empty());
#if HAVE_MPI
    grid.loadBalance(/*overlapLayers=*/1, Dune::PartitionMethod::zoltanGoG);
#endif
    int local = 0;
    for (const auto& element : Dune::elements(grid.leafGridView())) {
        if (element.partitionType() == Dune::InteriorEntity) {
            ++local;
        }
    }
    const int total = grid.comm().sum(local);
    BOOST_CHECK_EQUAL(total, 8*8*4);
}

#if HAVE_MPI
BOOST_AUTO_TEST_CASE(boxStaysWholeOnOneRank)
{
    Dune::CpGrid grid;
    const std::array<int, 3> dims = {{12, 12, 4}};
    grid.createCartesian(dims, /* cellSize = */ {{12.0, 12.0, 4.0}});

    // A fully-interior 3x3x2 box that must stay whole on one rank, also when that
    // rank is not rank 0 (on four ranks it is rank 1).
    std::set<int> box;
    for (int k = 1; k < 3; ++k) {
        for (int j = 4; j < 7; ++j) {
            for (int i = 4; i < 7; ++i) {
                box.insert(i + dims[0]*j + dims[0]*dims[1]*k);
            }
        }
    }
    grid.setPartitionCartesianIdxGroups({box});

    // zoltanGoG is the method that honors cell groups.
    grid.loadBalance(/*overlapLayers=*/2, Dune::PartitionMethod::zoltanGoG);

    int ownedBoxCells = 0;
    for (const auto& element : Dune::elements(grid.leafGridView())) {
        if (element.partitionType() == Dune::InteriorEntity
            && box.count(grid.globalCell()[element.index()])) {
            ++ownedBoxCells;
        }
    }
    // Exactly one rank owns all the box cells; no cell is lost or split.
    BOOST_CHECK_EQUAL(grid.comm().sum(ownedBoxCells > 0 ? 1 : 0), 1);
    BOOST_CHECK_EQUAL(grid.comm().sum(ownedBoxCells), static_cast<int>(box.size()));
}


namespace {
// create Wells, we only use well name and cell locations
auto createConnection (int i, int j, int k)
{
    return Opm::Connection(i,j,k, 0, 0, Opm::Connection::State::OPEN,
                           Opm::Connection::Direction::Z,
                           Opm::Connection::CTFKind::DeckValue, 0,
                           5.,Opm::Connection::CTFProperties(),0,false);
}
auto createWell (const std::string& name)
{
    using namespace Opm;
    return Dune::cpgrid::OpmWellType(name,name,0,0,0,0,0.,WellType(),
                                     Well::ProducerCMode(),Connection::Order(),UnitSystem(),
                                     0.,false,false,0,Well::GasInflowEquation());
};
} // end anonymous namespace

namespace
{

// Sends nothing; the load balancing that allows distributed wells takes a data handle.
struct NoDataHandle
{
    using DataType = int;
    bool contains(int, int) const { return false; }
    bool fixedSize(int, int) const { return true; }
    template <class T> std::size_t size(const T&) const { return 0; }
    template <class B, class T> void gather(B&, const T&) const {}
    template <class B, class T> void scatter(B&, const T&, std::size_t) {}
};

} // anonymous namespace

// Wells that may be distributed are not contracted, the partition cell groups still are:
// two boxes stay whole, also one placed on a rank other than 0.
BOOST_AUTO_TEST_CASE(boxesStayWholeWithDistributedWells)
{
    Dune::CpGrid grid;
    const std::array<int, 3> dims = {{12, 12, 4}};
    grid.createCartesian(dims, /* cellSize = */ {{12.0, 12.0, 4.0}});
    std::vector<std::set<int>> boxes(2);
    for (int k = 0; k < 2; ++k) {
        for (int j = 1; j < 3; ++j) {
            for (int i = 1; i < 3; ++i) {
                boxes[0].insert(i + dims[0]*j + dims[0]*dims[1]*k);
                boxes[1].insert(i + 8 + dims[0]*(j + 8) + dims[0]*dims[1]*k);
            }
        }
    }
    grid.setPartitionCartesianIdxGroups(boxes);

    // Add wells in level zero grid
    std::vector<Dune::cpgrid::OpmWellType> wells;
    auto wellCon = std::make_shared<Opm::WellConnections>();

    wellCon->add(createConnection(1,1,0)); // {level 0, cart idx 1 + dims[0]*1}
    wellCon->add(createConnection(1,1,1)); // {level 0, cart idx 1 + dims[0]*1 + dims[0]*dims[1]*1}
    wellCon->add(createConnection(1,1,2)); // {level 0, cart idx 1 + dims[0]*1 + dims[0]*dims[1]*2}
    wells.push_back(createWell("first"));
    wells[0].updateConnections(wellCon,true);

    wellCon = std::make_shared<Opm::WellConnections>(); // reset
    wellCon->add(createConnection(10,10,0)); // {level 0, cell idx 10 + dims[0]*10}
    wellCon->add(createConnection(10,10,1)); // {level 0, cart idx 10 + dims[0]*10 + dims[0]*dims[1]*1}
    wells.push_back(createWell("second"));
    wells[1].updateConnections(wellCon,true);

    wells.push_back(createWell("third"));
    std::unordered_map<std::string, std::set<int>> futureConnections;
    futureConnections.emplace("third", std::set<int>{0,12});
    Dune::cpgrid::WellConnections wellConnections(wells, futureConnections, grid);
    
    NoDataHandle handle;
    grid.loadBalance(handle, Dune::EdgeWeightMethod::uniformEdgeWgt, &wells,
                     futureConnections, /*serialPartitioning=*/false,
                     /*transmissibilities=*/nullptr, /*ownersFirst=*/false, /*addCornerCells=*/false,
                     /*overlapLayers=*/1, Dune::PartitionMethod::zoltanGoG, /*imbalanceTol=*/1.1,
                     /*allowDistributedWells=*/true);

    int interior = 0;
    std::vector<int> ownedBoxCells(boxes.size(), 0);
    for (const auto& element : Dune::elements(grid.leafGridView(), Dune::Partitions::interior)) {
        ++interior;
        for (std::size_t b = 0; b < boxes.size(); ++b) {
            ownedBoxCells[b] += boxes[b].count(grid.globalCell()[element.index()]);
        }
    }
    BOOST_CHECK_EQUAL(grid.comm().sum(interior), dims[0]*dims[1]*dims[2]);
    for (std::size_t b = 0; b < boxes.size(); ++b) {
        BOOST_CHECK_EQUAL(grid.comm().sum(ownedBoxCells[b] > 0 ? 1 : 0), 1);
        BOOST_CHECK_EQUAL(grid.comm().sum(ownedBoxCells[b]), static_cast<int>(boxes[b].size()));
    }
}
#endif // HAVE_MPI

// A group index that is not a Cartesian index of the grid is refused: by the lookup of the
// groups, and by load balancing on every rank.
BOOST_AUTO_TEST_CASE(groupsWithIndicesOutsideTheGridAreRefused)
{
    for (const auto& group : std::vector<std::set<int>>{{3, -2}, {576, 577, 10000}}) {
        Dune::CpGrid grid;
        grid.createCartesian(/* dims = */ {{12, 12, 4}}, /* cellSize = */ {{12.0, 12.0, 4.0}});
        grid.setPartitionCartesianIdxGroups({group});
        BOOST_CHECK_THROW(Opm::partitionCellGroupsWithHalo(grid), std::invalid_argument);
#if HAVE_MPI
        if (grid.comm().size() > 1) {
            BOOST_CHECK_THROW(grid.loadBalance(/*overlapLayers=*/1, Dune::PartitionMethod::zoltanGoG),
                              std::invalid_argument);
        }
#endif
    }
}
