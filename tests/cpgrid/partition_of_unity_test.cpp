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
#include <memory>
#include <stdexcept>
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

/// Data handle of one codim: senders write the coordinates of every vertex (codim 3)
/// or cell centre (codim 0) in the communication interface; receivers count the
/// messages per entity, and the messages that do not hold the receiving entity's own
/// coordinates.
template<int entityCodim>
class CoordinatesHandle
{
public:
    using DataType = double;

    CoordinatesHandle(const Dune::CpGrid& grid,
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
        return dim == 3 && codim == entityCodim;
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

/// This rank's counts of a communication of the coordinates of the vertices or cells.
struct CoordinatesCommunication
{
    int nonInterior = 0; ///< entities that are not interior
    int unreached = 0;   ///< of those, the ones no message reached
    int wrong = 0;       ///< messages that held another entity's coordinates
};

/// Sends each entity's coordinates by communication of its codim and counts, on this rank,
/// the non-interior entities no message reaches and the messages that do not hold the
/// receiving entity's own coordinates.
template<int codim>
CoordinatesCommunication communicateCoordinates(const Dune::CpGrid& grid)
{
    std::vector<int> received(grid.leafIndexSet().size(codim), 0);
    CoordinatesCommunication counts;

    // All_All_Interface ignores the partition types (see the review remark on it in
    // https://github.com/OPM/opm-grid/pull/1056#discussion_r4072251908): this checks
    // that every point shared between ranks is in the point interface, not which
    // partition types each interface holds.
    CoordinatesHandle<codim> handle(grid, received, counts.wrong);
    grid.communicate(handle, Dune::All_All_Interface,
                     Dune::ForwardCommunication);

    for (const auto& entity : entities(grid.leafGridView(), Dune::Codim<codim>{})) {
        const int idx = grid.leafIndexSet().index(entity);
        if (entity.partitionType() != Dune::InteriorEntity) {
            ++counts.nonInterior;
            if (received[idx] == 0) {
                ++counts.unreached;
            }
        }
    }
    return counts;
}

/// Checks that no point is left out of the point interfaces and, by
/// communicateCoordinates(), that every non-interior vertex receives a message and that
/// every message holds the receiving vertex's own coordinates.
void checkPointCommunication(const Dune::CpGrid& grid, const int rank)
{
    BOOST_REQUIRE_EQUAL(grid.currentLeafData().pointsLeftOutOfInterfaces(), 0);

    // Every non-interior vertex sits on a processor boundary and is shared
    // with at least one other rank, so it must have received at least one
    // message.  Hanging nodes on the fault violate this if the interface was
    // built from the canonical corners only.
    const auto [nonInterior, unreached, wrong] = communicateCoordinates<3>(grid);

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
}

/// Checks that point communication throws on every rank, and that the cells of the same
/// grid communicate.
void checkPointCommunicationThrows(const Dune::CpGrid& grid)
{
    // Every rank has the count, also a rank that holds none of the points.
    BOOST_REQUIRE_GT(grid.comm().min(grid.currentLeafData().pointsLeftOutOfInterfaces()), 0);
    BOOST_CHECK_THROW(communicateCoordinates<3>(grid), std::runtime_error);

    const auto [nonInterior, unreached, wrong] = communicateCoordinates<0>(grid);
    BOOST_CHECK_GT(nonInterior, 0);
    BOOST_CHECK_EQUAL(unreached, 0);
    BOOST_CHECK_EQUAL(wrong, 0);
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

// A coarse cell between two LGRs, owned by a third rank: each rank that refines holds it as a
// copy, with the points of its own LGR only. The two copies have equally many points, but not
// the same, and the ranks agree on the ids of all points they share.
BOOST_AUTO_TEST_CASE(CellBetweenTheLgrsOfTwoRanksVerticesReached)
{
    const auto& helper = Dune::MPIHelper::instance(
        boost::unit_test::framework::master_test_suite().argc,
        boost::unit_test::framework::master_test_suite().argv);
    const int size = helper.size();
    if (size < 3) {
        return; // needs the two ranks that refine and the one between them
    }

    // A row of cells on the ranks 0 0 1 2 2 3 4 ..., with the second and the fourth refined.
    std::vector<int> parts = {0, 0, 1, 2, 2};
    for (int rank = 3; rank < size; ++rank) {
        parts.push_back(rank);
    }
    Dune::CpGrid grid;
    grid.createCartesian({static_cast<int>(parts.size()), 1, 1}, {1.0, 1.0, 1.0});
    grid.loadBalance(parts);
    grid.addLgrsUpdateLeafView(/* cells_per_dim_vec = */ {{2, 2, 2}, {2, 2, 2}},
                               /* startIJK_vec = */      {{1, 0, 0}, {3, 0, 0}},
                               /* endIJK_vec = */        {{2, 1, 1}, {4, 1, 1}},
                               /* lgr_name_vec = */      {"LGR1", "LGR2"});

    checkPointCommunication(grid, helper.rank());
}

// The Trilinear backend refines LGRs that span the ranks after load balancing. There the
// global id of a shared point can differ between the ranks that hold it, or repeat on a
// rank (see the warning in CpGrid::globalIdsPartitionTypesLgrAndLeafGrids()), and messages would miss
// such points. The grid is built and its cells communicate, but point communication throws.
BOOST_AUTO_TEST_CASE(TrilinearLgrsAcrossRanksPointCommunicationThrows)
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

    checkPointCommunicationThrows(grid);
}

// A row of four cells, one per rank, with the last two refined: rank 2 holds the points on the
// face between the two under another id than ranks 0 and 1. Rank 3 holds no refined cell, and
// throws too.
BOOST_AUTO_TEST_CASE(RankWithoutPointsLeftOutThrowsToo)
{
    const auto& helper = Dune::MPIHelper::instance(
        boost::unit_test::framework::master_test_suite().argc,
        boost::unit_test::framework::master_test_suite().argv);
    if (helper.size() != 4) {
        return; // the partition below is for four ranks
    }

    Dune::CpGrid grid;
    grid.createCartesian({1, 4, 1}, {1.0, 1.0, 1.0});
    grid.loadBalance(std::vector<int>{3, 2, 1, 0});
    grid.addLgrsUpdateLeafView(/* cells_per_dim_vec = */ {{2, 2, 1}},
                               /* startIJK_vec = */      {{0, 2, 0}},
                               /* endIJK_vec = */        {{1, 4, 1}},
                               /* lgr_name_vec = */      {"LGR1"});

    checkPointCommunicationThrows(grid);
}

// As above, but every point would get a message from some rank: the points at x = 0.5, y = 2,
// on the face between the two refined cells, have one id on ranks 0 and 1, which own these
// cells, and another id on ranks 2 and 3, which hold only the cell of rank 1, as a copy.
BOOST_AUTO_TEST_CASE(PointsMatchedWithOnlySomeOfTheirRanksThrows)
{
    const auto& helper = Dune::MPIHelper::instance(
        boost::unit_test::framework::master_test_suite().argc,
        boost::unit_test::framework::master_test_suite().argv);
    if (helper.size() != 4) {
        return; // the partition below is for four ranks
    }

    Dune::CpGrid grid;
    grid.createCartesian({2, 3, 1}, {1.0, 1.0, 1.0});
    const std::vector<int> parts = {2, 3,
                                    1, 1,
                                    0, 0};
    grid.loadBalance(parts, /* ownersFirst = */ false, /* addCornerCells = */ true);
    grid.addLgrsUpdateLeafView(/* cells_per_dim_vec = */ {{2, 2, 1}},
                               /* startIJK_vec = */      {{0, 1, 0}},
                               /* endIJK_vec = */        {{1, 3, 1}},
                               /* lgr_name_vec = */      {"LGR1"});

    checkPointCommunicationThrows(grid);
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
