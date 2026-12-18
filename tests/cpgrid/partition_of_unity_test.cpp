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

#define BOOST_TEST_MODULE PartitionOfUnityTest
#define BOOST_TEST_NO_MAIN
#include <boost/test/unit_test.hpp>

#include <dune/common/parallel/mpihelper.hh>

#include <opm/grid/CpGrid.hpp>
#include <opm/grid/cpgrid/refinement/conforming/ConformingBlockBuilder.hpp>

#include <opm/input/eclipse/EclipseState/Grid/EclipseGrid.hpp>

#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <memory>
#include <set>
#include <vector>

namespace
{

/// Build a faulted 4x4x2 corner-point grid: the right half (i >= 2) is
/// shifted down by half a cell.  Face processing along the fault then
/// produces nodes that are NOT among the eight canonical corners of the
/// neighbouring cells (hanging nodes) -- the situation in which point
/// (codim 3) communication interfaces built from cell_to_point_ miss
/// nodes entirely.
Opm::EclipseGrid faultedGrid(const int nx, const int ny, const int nz)
{
    const double shift = 0.5;

    // Straight vertical pillars on the unit lattice.
    std::vector<double> coord;
    coord.reserve((nx + 1) * (ny + 1) * 6);
    for (int j = 0; j <= ny; ++j) {
        for (int i = 0; i <= nx; ++i) {
            coord.push_back(i);      // x top
            coord.push_back(j);      // y top
            coord.push_back(0.0);    // z top
            coord.push_back(i);      // x bottom
            coord.push_back(j);      // y bottom
            coord.push_back(nz + 1.0); // z bottom
        }
    }

    // ZCORN ordering: per layer, top surface then bottom surface,
    // each surface row-wise with two entries per cell in each direction.
    std::vector<double> zcorn;
    zcorn.reserve(8 * nx * ny * nz);
    for (int k = 0; k < nz; ++k) {
        for (int face = 0; face < 2; ++face) {          // 0 = top, 1 = bottom
            for (int j = 0; j < ny; ++j) {
                for (int jj = 0; jj < 2; ++jj) {
                    (void) jj;
                    for (int i = 0; i < nx; ++i) {
                        const double dz = (i >= nx / 2) ? shift : 0.0;
                        const double z = k + face + dz;
                        zcorn.push_back(z);
                        zcorn.push_back(z);
                    }
                }
            }
        }
    }

    return Opm::EclipseGrid(std::array<int, 3>{nx, ny, nz}, coord, zcorn);
}

/// Codim-3 data handle: senders write the coordinates of every vertex in the
/// communication interface; receivers count the messages per vertex, and the
/// messages that do not hold the receiving vertex's own coordinates.
class VertexCoordinatesHandle
{
public:
    using DataType = double;

    VertexCoordinatesHandle(const Dune::CpGrid& grid,
                            std::vector<int>& received,
                            int& wrong)
        : grid_(grid), received_(received), wrong_(wrong)
    {}

    bool fixedSize(int /*dim*/, int /*codim*/)
    {
        return true;
    }
    bool contains(int dim, int codim)
    {
        return dim == 3 && codim == 3;
    }
    template<class T>
    std::size_t size(const T&)
    {
        return 3;
    }
    template<class B, class T>
    void gather(B& buffer, const T& t)
    {
        for (const double x : t.geometry().center()) {
            buffer.write(x);
        }
    }
    template<class B, class T>
    void scatter(B& buffer, const T& t, std::size_t)
    {
        bool own = true;
        for (const double x : t.geometry().center()) {
            double sent = 0.0;
            buffer.read(sent);
            own = own && (std::abs(sent - x) <= 1e-10);
        }
        if (!own) {
            ++wrong_;
        }
        ++received_[grid_.leafIndexSet().index(t)];
    }

private:
    const Dune::CpGrid& grid_;
    std::vector<int>& received_;
    int& wrong_;
};

/// This rank's counts of a codim-3 communication of the vertices' coordinates.
struct PointCommunication
{
    int nonInterior = 0; ///< vertices that are not interior
    int unreached = 0;   ///< of those, the ones no message reached
    int wrong = 0;       ///< messages that held another vertex's coordinates
};

/// Sends each vertex's coordinates by codim-3 communication and counts, on this rank,
/// the non-interior vertices no message reaches and the messages that do not hold the
/// receiving vertex's own coordinates.
PointCommunication communicateCoordinates(const Dune::CpGrid& grid)
{
    const int numVertices = grid.leafIndexSet().size(3);
    std::vector<int> received(numVertices, 0);
    PointCommunication counts;

    // All_All_Interface ignores the partition types (see the review remark on it in
    // https://github.com/OPM/opm-grid/pull/1056#discussion_r4072251908): this checks
    // that every point shared between ranks is in the point interface, not which
    // partition types each interface holds.
    VertexCoordinatesHandle handle(grid, received, counts.wrong);
    grid.communicate(handle, Dune::All_All_Interface,
                     Dune::ForwardCommunication);

    for (const auto& vertex : vertices(grid.leafGridView())) {
        const int idx = grid.leafIndexSet().index(vertex);
        if (vertex.partitionType() != Dune::InteriorEntity) {
            ++counts.nonInterior;
            if (received[idx] == 0) {
                ++counts.unreached;
            }
        }
    }
    return counts;
}

/// Checks, by communicateCoordinates(), that every non-interior vertex receives a
/// message and that every message holds the receiving vertex's own coordinates.
void checkPointCommunication(const Dune::CpGrid& grid, const int rank)
{
    // Every non-interior vertex sits on a processor boundary and is shared
    // with at least one other rank, so it must have received at least one
    // message.  Hanging nodes on the fault violate this if the interface was
    // built from the canonical corners only.
    const auto [nonInterior, unreached, wrong] = communicateCoordinates(grid);

    BOOST_CHECK_MESSAGE(nonInterior > 0,
                        "rank " << rank << ": no non-interior vertices to test");

    // The counts are summed over the ranks, so that every rank stops together.
    const auto& comm = grid.comm();
    const int unreachedOnAllRanks = comm.sum(unreached);
    BOOST_REQUIRE_MESSAGE(unreachedOnAllRanks == 0,
                          unreachedOnAllRanks << " non-interior vertices (" << unreached
                          << " on rank " << rank << ") were not reached by codim-3"
                          " communication (hanging nodes missing from the point"
                          " interface)");

    const int wrongOnAllRanks = comm.sum(wrong);
    BOOST_REQUIRE_MESSAGE(wrongOnAllRanks == 0,
                          wrongOnAllRanks << " codim-3 messages (" << wrong << " on rank " << rank
                          << ") held another vertex's coordinates");

    BOOST_CHECK_EQUAL(comm.sum(grid.currentLeafData().pointsLeftOutOfInterfaces()), 0);
}

} // anonymous namespace

// Every point shared between ranks must be in the point interface: codim-3
// communication over All_All_Interface must reach every vertex that is not
// interior (the test does not check which partition types each interface
// holds).  On a faulted grid the fault-face hanging nodes are not canonical
// corners of the neighbouring cells; interfaces built from the canonical
// corners only never include them, so they receive no message and their
// ownership cannot be made consistent across ranks (the "Owner is not a
// partition of unity" failure seen in vertex-based mechanics).  Each message
// must also hold the coordinates of the vertex that receives it.
BOOST_AUTO_TEST_CASE(FaultedGridVerticesReached)
{
    const auto& helper = Dune::MPIHelper::instance(
        boost::unit_test::framework::master_test_suite().argc,
        boost::unit_test::framework::master_test_suite().argv);
    const int size = helper.size();
    const int rank = helper.rank();

    if (size < 2) {
        return; // needs at least two processes to have processor boundaries
    }
    if (size > 4) {
        // The split below has at most four parts, and loadBalance() refuses a
        // rank without cells.
        BOOST_TEST_MESSAGE("The grid is split in at most 4 parts; skipped on "
                           << size << " ranks.");
        return;
    }

    const int nx = 4, ny = 4, nz = 2;
    const auto eclGrid = faultedGrid(nx, ny, nz);

    Dune::CpGrid grid;
    grid.processEclipseFormat(&eclGrid, nullptr,
                              /* periodic_extension = */ false,
                              /* turn_normals = */ false,
                              /* clip_z = */ false,
                              /* pinchActive = */ false,
                              /* edge_conformal = */ false);

    // Partition in vertical slabs of columns so the fault plane (i == nx/2)
    // coincides with a processor boundary.
    std::vector<int> parts(grid.size(0));
    const auto& gv = grid.leafGridView();
    for (const auto& element : elements(gv)) {
        const int cell = gv.indexSet().index(element);
        const auto center = element.geometry().center();
        const int i = static_cast<int>(center[0]); // unit lattice
        const int j = static_cast<int>(center[1]);
        if (size >= 4) {
            parts[cell] = (i >= nx / 2) + 2 * (j >= ny / 2);
        } else {
            // Two parts along the fault; on 3 ranks the right one is split along j.
            parts[cell] = (i >= nx / 2) ? 1 + (size == 3 && j >= ny / 2) : 0;
        }
    }

    grid.setCornerCellsByVertex(true);
    grid.loadBalance(parts, /* ownersFirst = */ false,
                     /* addCornerCells = */ true, /* overlapLayers = */ 1);

    checkPointCommunication(grid, rank);
}

// A refinement done after load balancing splits, on the rank that refines, the
// faces of a coarse cell next to the LGR, while a rank that holds that cell as an
// overlap copy keeps its eight corners.  The LGR lies on one rank, so the ranks
// agree on the global ids of the points they share, on either backend, and every
// vertex must still receive its own vertex's coordinates.
BOOST_AUTO_TEST_CASE(GridRefinedAfterLoadBalancingVerticesReached)
{
    const auto& helper = Dune::MPIHelper::instance(
        boost::unit_test::framework::master_test_suite().argc,
        boost::unit_test::framework::master_test_suite().argv);
    const int size = helper.size();
    const int rank = helper.rank();

    if (size < 2) {
        return; // needs at least two processes to have processor boundaries
    }
    const int nx = 12, ny = 4, nz = 2;
    if (size > nx / 2 + 1) {
        // The split below gives the nx/2 right columns to the ranks but rank 0.
        BOOST_TEST_MESSAGE("The grid is split in at most " << nx / 2 + 1
                           << " parts; skipped on " << size << " ranks.");
        return;
    }

    // Unit cells as corner-point input, for the Conforming builder.
    std::vector<double> coord;
    for (int j = 0; j <= ny; ++j) {
        for (int i = 0; i <= nx; ++i) {
            coord.insert(coord.end(), {double(i), double(j), 0.0, double(i), double(j), double(nz)});
        }
    }
    std::vector<double> zcorn(8 * nx * ny * nz);
    for (int k = 0; k < 2 * nz; ++k) {
        for (int j = 0; j < 2 * ny; ++j) {
            for (int i = 0; i < 2 * nx; ++i) {
                zcorn[i + 2 * nx * j + 4 * nx * ny * k] = (k + 1) / 2;
            }
        }
    }

    for (const bool conforming : {false, true}) {
        BOOST_TEST_CONTEXT((conforming ? "Conforming" : "Trilinear")) {
            Dune::CpGrid grid;
            grid.createCartesian({nx, ny, nz}, {1.0, 1.0, 1.0});

            // Columns i < nx/2 on rank 0, the others dealt to the other ranks.
            std::vector<int> parts(grid.size(0));
            for (const auto& element : elements(grid.leafGridView())) {
                const int i = static_cast<int>(element.geometry().center()[0]);
                parts[grid.leafIndexSet().index(element)] = (i < nx / 2) ? 0 : 1 + (i - nx / 2) % (size - 1);
            }
            grid.loadBalance(parts, /* ownersFirst = */ false,
                             /* addCornerCells = */ true, /* overlapLayers = */ 1);

            if (conforming) {
                grid.setLgrBackend(Opm::Refinement::Backend::Conforming);
                grid.setRefinementBuilder(std::make_shared<Opm::Refinement::ConformingBlockBuilder>(
                    std::array{nx, ny, nz}, coord, zcorn, std::vector<int>{}));
            }
            // A box on rank 0 whose neighbour column i = nx/2 - 1 is held as an
            // overlap copy by rank 1.
            grid.addLgrsUpdateLeafView(/* cells_per_dim_vec = */ {{2, 2, 2}},
                                       /* startIJK_vec = */      {{nx / 2 - 3, 1, 0}},
                                       /* endIJK_vec = */        {{nx / 2 - 1, 3, nz}},
                                       /* lgr_name_vec = */      {"LGR1"});

            checkPointCommunication(grid, rank);
        }
    }
}

// A grid the Conforming backend refines before load balancing is distributed as one flat
// leaf, each refined cell on the rank of its parent. The box lies across the rank boundary,
// so the ranks share refined points; they agree on the global ids of those points, which do
// not depend on the partition, and every vertex must receive its own vertex's coordinates.
BOOST_AUTO_TEST_CASE(GridRefinedBeforeLoadBalancingVerticesReached)
{
    const auto& helper = Dune::MPIHelper::instance(
        boost::unit_test::framework::master_test_suite().argc,
        boost::unit_test::framework::master_test_suite().argv);
    const int size = helper.size();
    const int rank = helper.rank();

    if (size < 2) {
        return; // needs at least two processes to have processor boundaries
    }
    const int nx = 12, ny = 4, nz = 2;
    if (size > nx / 2 + 1) {
        // The split below gives the nx/2 right columns to the ranks but rank 0.
        BOOST_TEST_MESSAGE("The grid is split in at most " << nx / 2 + 1
                           << " parts; skipped on " << size << " ranks.");
        return;
    }

    const Opm::EclipseGrid eclGrid(nx, ny, nz);
    Dune::CpGrid grid;
    grid.processEclipseFormat(&eclGrid, nullptr,
                              /* periodic_extension = */ false,
                              /* turn_normals = */ false,
                              /* clip_z = */ false);
    grid.setLgrBackend(Opm::Refinement::Backend::Conforming);
    grid.setRefinementBuilder(std::make_shared<Opm::Refinement::ConformingBlockBuilder>(
        std::array{nx, ny, nz}, eclGrid.getCOORD(), eclGrid.getZCORN(), std::vector<int>{}));
    // A box over the columns nx/2 - 1 and nx/2, on either side of the rank boundary below.
    grid.addLgrsUpdateLeafView(/* cells_per_dim_vec = */ {{2, 2, 2}},
                               /* startIJK_vec = */      {{nx / 2 - 1, 1, 0}},
                               /* endIJK_vec = */        {{nx / 2 + 1, 3, nz}},
                               /* lgr_name_vec = */      {"LGR1"});

    // Columns i < nx/2 of level zero on rank 0, the others dealt to the other ranks; the
    // refined cells go with their parents.
    const auto levelZero = grid.levelGridView(0);
    std::vector<int> parts(levelZero.size(0));
    for (const auto& element : elements(levelZero)) {
        const int i = static_cast<int>(element.geometry().center()[0]);
        parts[levelZero.indexSet().index(element)] = (i < nx / 2) ? 0 : 1 + (i - nx / 2) % (size - 1);
    }
    grid.loadBalance(parts, /* ownersFirst = */ false,
                     /* addCornerCells = */ true, /* overlapLayers = */ 1);

    checkPointCommunication(grid, rank);
}

// The LGRs and partition of addLgrsOnDistributedGrid_test's
// interiorLgrWithOverlapNeighbor... case, refined on four ranks by the Trilinear
// backend: there two ranks number the points they share in different orders.
BOOST_AUTO_TEST_CASE(LgrsNextToTheOverlapVerticesReached)
{
    const auto& helper = Dune::MPIHelper::instance(
        boost::unit_test::framework::master_test_suite().argc,
        boost::unit_test::framework::master_test_suite().argv);
    if (helper.size() != 4) {
        return; // the partition below is for four ranks
    }

    Dune::CpGrid grid;
    grid.createCartesian({4, 3, 3}, {1.0, 1.0, 1.0});
    std::vector<int> parts(36);
    const std::vector<std::vector<int>> cellsPerRank = { {0, 1, 4, 5, 8, 9, 16, 20, 21},
                                                         {12, 13, 17, 24, 25, 28, 29, 32, 33},
                                                         {2, 3, 6, 7, 10, 11, 18, 22, 23},
                                                         {14, 15, 19, 26, 27, 30, 31, 34, 35} };
    for (int rank = 0; rank < 4; ++rank) {
        for (const int cell : cellsPerRank[rank]) {
            parts[cell] = rank;
        }
    }
    grid.loadBalance(parts, /* ownersFirst = */ false, /* addCornerCells = */ true);
    grid.addLgrsUpdateLeafView(/* cells_per_dim_vec = */ {{2, 2, 2}, {3, 3, 3}, {4, 4, 4}, {2, 2, 2}},
                               /* startIJK_vec = */      {{0, 1, 0}, {0, 0, 2}, {3, 1, 0}, {3, 0, 2}},
                               /* endIJK_vec = */        {{1, 3, 1}, {1, 1, 3}, {4, 2, 1}, {4, 2, 3}},
                               /* lgr_name_vec = */      {"LGR1", "LGR2", "LGR3", "LGR4"});

    checkPointCommunication(grid, helper.rank());
}

// A refined cell can share a faulted face with a coarse cell. The Conforming backend refines
// the column next to the fault before load balancing, and the fault is the rank boundary: the
// split faces along the fault carry points that are no corner of the coarse cell on the other
// side. Every vertex must still receive its own vertex's coordinates, and none is left out.
BOOST_AUTO_TEST_CASE(GridRefinedNextToAFaultVerticesReached)
{
    const auto& helper = Dune::MPIHelper::instance(
        boost::unit_test::framework::master_test_suite().argc,
        boost::unit_test::framework::master_test_suite().argv);
    const int size = helper.size();
    const int rank = helper.rank();

    if (size < 2) {
        return; // needs at least two processes to have processor boundaries
    }
    const int nx = 8, ny = 4, nz = 2;
    if (size > nx / 2 + 1) {
        // The split below gives the nx/2 right columns to the ranks but rank 0.
        BOOST_TEST_MESSAGE("The grid is split in at most " << nx / 2 + 1
                           << " parts; skipped on " << size << " ranks.");
        return;
    }

    const auto eclGrid = faultedGrid(nx, ny, nz);
    Dune::CpGrid grid;
    grid.processEclipseFormat(&eclGrid, nullptr,
                              /* periodic_extension = */ false,
                              /* turn_normals = */ false,
                              /* clip_z = */ false);
    grid.setLgrBackend(Opm::Refinement::Backend::Conforming);
    grid.setRefinementBuilder(std::make_shared<Opm::Refinement::ConformingBlockBuilder>(
        std::array{nx, ny, nz}, eclGrid.getCOORD(), eclGrid.getZCORN(), std::vector<int>{}));
    // The column nx/2 - 1, against the fault at i == nx/2.
    grid.addLgrsUpdateLeafView(/* cells_per_dim_vec = */ {{2, 2, 2}},
                               /* startIJK_vec = */      {{nx / 2 - 1, 1, 0}},
                               /* endIJK_vec = */        {{nx / 2, 3, nz}},
                               /* lgr_name_vec = */      {"LGR1"});

    // Columns i < nx/2 of level zero on rank 0, the others dealt to the other ranks: the
    // fault is the rank boundary, and the refined cells go with their parents.
    const auto levelZero = grid.levelGridView(0);
    std::vector<int> parts(levelZero.size(0));
    for (const auto& element : elements(levelZero)) {
        const int i = static_cast<int>(element.geometry().center()[0]);
        parts[levelZero.indexSet().index(element)] = (i < nx / 2) ? 0 : 1 + (i - nx / 2) % (size - 1);
    }
    grid.loadBalance(parts, /* ownersFirst = */ false,
                     /* addCornerCells = */ true, /* overlapLayers = */ 1);

    checkPointCommunication(grid, rank);
}

// The Trilinear backend refines LGRs that span the ranks after load balancing. There the
// global id of a shared point can differ between the ranks that hold it, or repeat on a
// rank (see the warning in CpGrid::globalIdsPartitionTypesLgrAndLeafGrids()); such points are left out of
// the point interfaces and counted by pointsLeftOutOfInterfaces(). This records the case
// as it is: no vertex receives another vertex's coordinates, and the vertices that no
// message reaches are the counted ones.
BOOST_AUTO_TEST_CASE(TrilinearLgrsAcrossRanksVerticesNotMispaired)
{
    const auto& helper = Dune::MPIHelper::instance(
        boost::unit_test::framework::master_test_suite().argc,
        boost::unit_test::framework::master_test_suite().argv);
    const int size = helper.size();
    if (size != 4) {
        return; // the case below is the one recorded on four ranks
    }

    const int nx = 8, ny = 8, nz = 3;
    Dune::CpGrid grid;
    grid.createCartesian({nx, ny, nz}, {1.0, 1.0, 1.0});
    // Diagonal stripes of columns: the cells (i, j, k) on rank (i + j) % 4.
    std::vector<int> parts(grid.size(0));
    for (const auto& element : elements(grid.leafGridView())) {
        const auto center = element.geometry().center();
        parts[grid.leafIndexSet().index(element)] =
            (static_cast<int>(center[0]) + static_cast<int>(center[1])) % size;
    }
    grid.loadBalance(parts, /* ownersFirst = */ false,
                     /* addCornerCells = */ true, /* overlapLayers = */ 1);
    grid.addLgrsUpdateLeafView(/* cells_per_dim_vec = */ {{2, 2, 2}, {3, 3, 3}},
                               /* startIJK_vec = */      {{0, 0, 0}, {5, 5, 1}},
                               /* endIJK_vec = */        {{2, 2, 1}, {8, 8, 3}},
                               /* lgr_name_vec = */      {"LGR1", "LGR2"});

    const auto counts = communicateCoordinates(grid);
    const auto& comm = grid.comm();
    const int wrong = comm.sum(counts.wrong);
    const int unreached = comm.sum(counts.unreached);
    const int leftOut = comm.sum(grid.currentLeafData().pointsLeftOutOfInterfaces());
    BOOST_TEST_MESSAGE("vertices left out of the point interfaces: " << leftOut);
    BOOST_REQUIRE_EQUAL(wrong, 0);
    BOOST_CHECK_EQUAL(unreached, leftOut);
    // 13 vertices over the four ranks, whose ids differ between the ranks that hold them.
    BOOST_CHECK_EQUAL(leftOut, 13);
}

namespace
{

/// Loads the grid with corner cells, each cell on the rank part() gives its Cartesian index,
/// and counts, over all ranks, the cells sharing a vertex with an interior cell that are not
/// on its rank.  byVertex selects corner cells by vertex rather than two faces away.
struct CornerCells
{
    int missing = 0;       ///< vertex neighbours of interior cells not on their rank, all ranks
    std::set<int> present; ///< Cartesian indices of the cells on this rank
};

CornerCells loadBalanceWithCornerCells(const Opm::EclipseGrid& eclGrid,
                                       const std::function<int(int)>& part,
                                       const bool byVertex)
{
    const auto process = [&eclGrid](Dune::CpGrid& grid) {
        grid.processEclipseFormat(&eclGrid, nullptr, false, false, false, false, false);
    };

    // Vertex neighbours of each cell in the serial grid, by Cartesian index.
    Dune::CpGrid serial(MPI_COMM_SELF);
    process(serial);
    const auto adjacency = serial.vertexCell();
    std::map<int, std::set<int>> neighbours;
    for (int cell = 0; cell < serial.size(0); ++cell) {
        for (const int vertex : adjacency[1][cell]) {
            for (const int other : adjacency[0][vertex]) {
                neighbours[serial.globalCell()[cell]].insert(serial.globalCell()[other]);
            }
        }
    }

    Dune::CpGrid grid;
    process(grid);
    std::vector<int> parts(grid.size(0));
    for (int cell = 0; cell < grid.size(0); ++cell) {
        parts[cell] = part(grid.globalCell()[cell]);
    }
    grid.setCornerCellsByVertex(byVertex);
    grid.loadBalance(parts, false, /* addCornerCells = */ true, /* overlapLayers = */ 1);

    CornerCells result;
    result.present.insert(grid.globalCell().begin(), grid.globalCell().end());
    for (const auto& element : elements(grid.leafGridView(), Dune::Partitions::interior)) {
        for (const int n : neighbours.at(grid.globalCell()[element.index()])) {
            result.missing += result.present.count(n) == 0;
        }
    }
    result.missing = grid.comm().sum(result.missing);
    return result;
}

/// Checks the cells on this rank against those expected, read off the ACTNUM by hand, so
/// that the check does not depend on vertexCell().
void checkCellsOnRank(const std::set<int>& present, const std::set<int>& expected)
{
    BOOST_CHECK_EQUAL_COLLECTIONS(present.begin(), present.end(),
                                  expected.begin(), expected.end());
}

} // anonymous namespace

// With corner cells by vertex, every interior cell has all cells sharing a vertex with it on
// its rank, hanging nodes on the fault included; corner cells two faces away miss some where
// four ranks meet on the fault.
BOOST_AUTO_TEST_CASE(CornerCellsByVertexAcrossFault)
{
    const auto& helper = Dune::MPIHelper::instance(
        boost::unit_test::framework::master_test_suite().argc,
        boost::unit_test::framework::master_test_suite().argv);
    if (helper.size() != 4) {
        return; // one quadrant per rank
    }

    const int nx = 4, ny = 4, nz = 2;
    const auto eclGrid = faultedGrid(nx, ny, nz);
    const auto quadrant = [](const int cartIdx) {
        const int i = cartIdx % nx;
        const int j = (cartIdx / nx) % ny;
        return (i >= nx / 2) + 2 * (j >= ny / 2);
    };

    const int byVertex = loadBalanceWithCornerCells(eclGrid, quadrant, true).missing;
    const int twoFacesAway = loadBalanceWithCornerCells(eclGrid, quadrant, false).missing;
    BOOST_TEST_MESSAGE("vertex neighbours missing: by vertex " << byVertex
                       << ", two faces away " << twoFacesAway);
    BOOST_CHECK_EQUAL(byVertex, 0);
    BOOST_CHECK_GT(twoFacesAway, 0);
}

// Cells that share only a vertex with a cell on another rank, and have no face neighbour on
// another rank, must still get that cell as a copy.  Four active cells of a 2x2x2 grid meet
// only at the centre vertex, one per rank.
BOOST_AUTO_TEST_CASE(CornerCellsByVertexWithoutFaceNeighbourOnAnotherRank)
{
    const auto& helper = Dune::MPIHelper::instance(
        boost::unit_test::framework::master_test_suite().argc,
        boost::unit_test::framework::master_test_suite().argv);
    if (helper.size() != 4) {
        return; // one cell per rank
    }

    const auto eclGrid = Opm::EclipseGrid(Opm::EclipseGrid(2, 2, 2),
                                          std::vector<int>{1, 0, 0, 1, 0, 1, 1, 0});
    BOOST_REQUIRE_EQUAL(eclGrid.getNumActive(), 4);

    const auto own = [](const int cartIdx) {
        switch (cartIdx) {
        case 0: return 0;
        case 3: return 1;
        case 5: return 2;
        default: return 3; // 6
        }
    };
    const auto cells = loadBalanceWithCornerCells(eclGrid, own, true);
    BOOST_CHECK_EQUAL(cells.missing, 0);
    // Every rank needs all four cells for the stencil at the centre vertex.
    checkCellsOnRank(cells.present, {0, 3, 5, 6});
}

// As above, in a connected grid.  In a 2x2x3 grid, columns (0,0) and (1,1) are active, on
// ranks 0 and 1, and meet only at the centre pillar; the top layer is all active and joins
// them through (1,0,2) on rank 2 and (0,1,2) on rank 3.  Only the top cells of the two
// columns have a face neighbour on another rank, and they share no vertex with the bottom
// cell of the other column.
BOOST_AUTO_TEST_CASE(CornerCellsByVertexConnectedWithInactiveCells)
{
    const auto& helper = Dune::MPIHelper::instance(
        boost::unit_test::framework::master_test_suite().argc,
        boost::unit_test::framework::master_test_suite().argv);
    if (helper.size() != 4) {
        return;
    }

    const auto eclGrid = Opm::EclipseGrid(Opm::EclipseGrid(2, 2, 3),
                                          std::vector<int>{1, 0, 0, 1,
                                                           1, 0, 0, 1,
                                                           1, 1, 1, 1});
    BOOST_REQUIRE_EQUAL(eclGrid.getNumActive(), 8);

    // Cartesian index i + 2*j + 4*k.
    const auto part = [](const int cartIdx) {
        switch (cartIdx % 4) {
        case 0: return 0;  // (0,0,*)
        case 3: return 1;  // (1,1,*)
        case 1: return 2;  // (1,0,2)
        default: return 3; // (0,1,2)
        }
    };
    const auto cells = loadBalanceWithCornerCells(eclGrid, part, true);
    BOOST_CHECK_EQUAL(cells.missing, 0);
    // Ranks 0 and 1 share a vertex with every active cell.  The top cells on ranks 2 and 3
    // share an edge at z = 2 with the middle cells of both columns, but no vertex with the
    // bottom cells (0 and 3).
    if (helper.rank() < 2) {
        checkCellsOnRank(cells.present, {0, 3, 4, 7, 8, 9, 10, 11});
    }
    else {
        checkCellsOnRank(cells.present, {4, 7, 8, 9, 10, 11});
    }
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
