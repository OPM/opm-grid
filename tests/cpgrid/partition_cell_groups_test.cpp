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

// Box A is the cell (1,1,1) and box B the cell (2,2,2): they share only a corner.
// Without a halo they are two disjoint groups, contracted into two vertices with no edge
// between them. A halo of one layer also grows over corner neighbours, so each halo takes in
// the other box; the overlapping groups are merged into one vertex, which load balancing
// keeps whole on one rank.
BOOST_AUTO_TEST_CASE(boxesSharingACorner)
{
    Dune::CpGrid grid;
    const std::array<int, 3> dims = {{12, 12, 4}};
    grid.createCartesian(dims, /* cellSize = */ {{12.0, 12.0, 4.0}});

    int cellA = 1 + dims[0]*1 + dims[0]*dims[1]*1;
    int cellB = 2 + dims[0]*2 + dims[0]*dims[1]*2;
    // Box A is cell (1,1,1), box B cell (2,2,2): they share a corner.
    std::set<int> boxA = {cellA};
    std::set<int> boxB = {cellB};


#if HAVE_MPI
    if (grid.comm().size() == 1 ) { // serial
        
        BOOST_REQUIRE_EQUAL(grid.size(0), dims[0]*dims[1]*dims[2]); // every cell is active 

        // No halo: two disjoint groups, two vertices, not neighbours.
        {
            grid.setPartitionCartesianIdxGroups({boxA, boxB});
            const auto groups = Opm::partitionCellGroupsWithHalo(grid);

            BOOST_REQUIRE_EQUAL(groups.size(), 2u); 

            BOOST_CHECK(groups[0] == boxA);
            BOOST_CHECK(groups[1] == boxB);

            Opm::GraphOfGrid graph(grid);
            Opm::addPartitionCellGroups(graph);

            BOOST_CHECK(graph.getWells().empty());
            BOOST_CHECK_EQUAL(graph.size(), dims[0]*dims[1]*dims[2]);

            const int vertexA = graph.find(cellA)->first;
            const int vertexB = graph.find(cellB)->first;
            BOOST_CHECK_EQUAL(graph.getVertex(vertexA).weight, 1);
            BOOST_CHECK_EQUAL(graph.getVertex(vertexB).weight, 1);

            BOOST_CHECK(graph.edgeList(vertexA).count(vertexB) == 0);
            BOOST_CHECK(graph.edgeList(vertexB).count(vertexA) == 0);
        }
        // One halo layer: box A grows to ijk in [0,2]x[0,2]x[0,2] and
        // box B to [1,3]x[1,3]x[1,3], 3x3x3 = 27 cells each,
        // sharing the 8 cells of ijk in [1,2]x[1,2]x[1,2].
        // The groups merge into one vertex of 46 = (27x2 - 8) cells.
        {
            grid.setPartitionCartesianIdxGroups({boxA, boxB}, /* haloLayers = */ 1);
            const auto groups = Opm::partitionCellGroupsWithHalo(grid);

            BOOST_REQUIRE_EQUAL(groups.size(), 2u);

            BOOST_CHECK_EQUAL(groups[0].size(), 27u); // 3x3x3
            BOOST_CHECK_EQUAL(groups[1].size(), 27u); // 3x3x3

            BOOST_CHECK(groups[0].count(cellB) == 1);
            BOOST_CHECK(groups[1].count(cellA) == 1);
            
            Opm::GraphOfGrid graph(grid);
            Opm::addPartitionCellGroups(graph);

            BOOST_REQUIRE_EQUAL(graph.getWells().size(), 1u);
            BOOST_CHECK_EQUAL(graph.getWells().front().size(), 46u); // 27*2 - 8
            BOOST_CHECK_EQUAL(graph.size(), dims[0]*dims[1]*dims[2] - (46 - 1));

            BOOST_CHECK_EQUAL(graph.find(cellA)->first, graph.find(cellB)->first);
            BOOST_CHECK_EQUAL(graph.getVertex(cellA).weight, 46);
        }
    
    }
    else { // parallel
        // One halo layer: box A grows to ijk in [0,2]x[0,2]x[0,2] and
        // box B to [1,3]x[1,3]x[1,3], 3x3x3 = 27 cells each,
        // sharing the 8 cells of ijk in [1,2]x[1,2]x[1,2].
        grid.setPartitionCartesianIdxGroups({boxA, boxB}, /* haloLayers = */ 1);
        grid.loadBalance(/*overlapLayers=*/2, Dune::PartitionMethod::zoltanGoG);

        int interior = 0;
        int ownsA = 0;
        int ownsB = 0;
        for (const auto& element : Dune::elements(grid.leafGridView(), Dune::Partitions::interior)) {
            ++interior;
            const int cell = grid.globalCell()[element.index()];
            ownsA += (cell == cellA);
            ownsB += (cell == cellB);
        }
           
        BOOST_CHECK_EQUAL(grid.comm().sum(interior), dims[0]*dims[1]*dims[2]); // no cell is lost
        BOOST_CHECK_EQUAL(grid.comm().sum(ownsA), 1); // only one rank owns A
        BOOST_CHECK_EQUAL(grid.comm().sum(ownsB), 1); // only one rank owns B
        BOOST_CHECK_EQUAL(ownsA, ownsB); // the same rank either owns both A and B, or neither of them
    }
#endif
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
    NoDataHandle handle;
    grid.loadBalance(handle, Dune::EdgeWeightMethod::uniformEdgeWgt, /*wells=*/nullptr,
                     /*possibleFutureConnections=*/{}, /*serialPartitioning=*/false,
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
