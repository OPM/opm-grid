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

  Distributed (MPI) refinement of a rank-interior LGR box: the box lives
  entirely inside one rank's interior. Only that rank
  refines it; other ranks carry an empty placeholder level grid and a
  purely coarse leaf. Verifies per-rank cell structure and that the
  distributed leaf conserves the total (refined) volume and cell count.
*/
#include <config.h>

#define BOOST_TEST_MODULE DistributedBuilderTest
#include <boost/test/unit_test.hpp>

#include <opm/grid/CpGrid.hpp>
#include <opm/grid/common/CommunicationUtils.hpp>
#include <opm/grid/cpgrid/refinement/conforming/ConformingBlockBuilder.hpp>
#include <opm/grid/cpgrid/refinement/conforming/RefinedIds.hpp>
#include <opm/grid/cpgrid/refinement/RefinementBuilder.hpp>
#include <opm/grid/cpgpreprocess/preprocess.h>

#include <tests/cpgrid/lgr/ConformingTestHelpers.hpp>

#include <dune/common/parallel/mpihelper.hh>

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/EclipseState/Grid/EclipseGrid.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>

#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <cmath>
#include <map>
#include <functional>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

using namespace Opm::ConformingTest;

BOOST_GLOBAL_FIXTURE(MPIFixture);

#if HAVE_MPI
namespace
{

// Interior leaf cell ids keyed by cell centre (distinct on a unit grid).
std::map<std::array<long,3>, long> leafIdsByCentre(const Dune::CpGrid& grid)
{
    std::map<std::array<long,3>, long> ids;
    for (const auto& e : Dune::elements(grid.leafGridView(), Dune::Partitions::interior)) {
        const auto x = e.geometry().center();
        ids[{std::lround(x[0]*1e6), std::lround(x[1]*1e6), std::lround(x[2]*1e6)}] = grid.globalIdSet().id(e);
    }
    return ids;
}

// Leaf vertex ids keyed by position.
std::map<std::array<long,3>, long> leafVertexIdsByPosition(const Dune::CpGrid& grid)
{
    std::map<std::array<long,3>, long> ids;
    for (const auto& v : Dune::vertices(grid.leafGridView())) {
        const auto x = v.geometry().center();
        ids[{std::lround(x[0]*1e6), std::lround(x[1]*1e6), std::lround(x[2]*1e6)}] = grid.globalIdSet().id(v);
    }
    return ids;
}

// Number of entries of mine that are missing from, or differ in, reference; summed over ranks.
int mismatches(const Dune::CpGrid& grid, const std::map<std::array<long,3>, long>& mine,
               const std::map<std::array<long,3>, long>& reference)
{
    int bad = 0;
    for (const auto& [x, id] : mine) {
        const auto it = reference.find(x);
        bad += it == reference.end() || it->second != id;
    }
    return grid.comm().sum(bad);
}

} // anonymous namespace

// A box inside rank 0's interior, refined after loadBalance(): only rank 0 refines it, and
// the other ranks keep a coarse leaf. Exactly one rank holds the 18*8 refined cells, and the
// interior cells of the distributed leaf hold the volume of the grid.
BOOST_AUTO_TEST_CASE(rankInteriorBoxRefinedInParallel)
{
    const std::array<int,3> dims = {{12, 12, 4}};
    const auto g = makeGrid(dims, [](int, int, int k_) { return double(nodeOf(k_)); });

    Dune::CpGrid grid;
    grid.createCartesian(dims, /* cellSize = */ {{1.0, 1.0, 1.0}}); // unit cells, matching g
    if (grid.comm().size() < 2) {
        return;
    }

    std::vector<int> parts(static_cast<std::size_t>(dims[0])*dims[1]*dims[2]);
    const int np = grid.comm().size();
    for (int k = 0; k < dims[2]; ++k) {
        for (int j = 0; j < dims[1]; ++j) {
            for (int i = 0; i < dims[0]; ++i) {
                parts[i + dims[0]*j + dims[0]*dims[1]*k] = (i < 8) ? 0 : (1 + ((i - 8) % (np - 1)));
            }
        }
    }
    grid.loadBalance(parts, /* ownersFirst = */ false, /* addCornerCells =*/ true, /* overlapLayers = */ 2);

    useConformingBuilder(grid, g);
    grid.addLgrsUpdateLeafView(/* cells_per_dim_vec =*/ {{2,2,2}},
    /* startIJK_vec = */ {{2,2,1}},
    /* endIJK_vec =*/ {{5,5,3}},
    /* lgr_name_vec = */ {"LGR1"});
    BOOST_CHECK_EQUAL(grid.maxLevel(), 1);

    int refined = 0;
    double interiorVolume = 0.0;
    for (const auto& element : Dune::elements(grid.leafGridView(), Dune::Partitions::interior)) {
        interiorVolume += element.geometry().volume();
        if (element.hasFather()) {
            ++refined;
        }
    }
    BOOST_CHECK_EQUAL(grid.comm().sum(refined > 0 ? 1 : 0), 1);
    BOOST_CHECK_EQUAL(grid.comm().sum(refined), 18*8);
    BOOST_CHECK_CLOSE(grid.comm().sum(interiorVolume), 12.0*12.0*4.0, 1e-8);
    checkUniqueGlobalIds(grid);
}

// Mechanics assembles on vertices, so leaf vertices need what flow never asks
// for: one global id per vertex on every rank, and exactly one owner.
BOOST_AUTO_TEST_CASE(rankInteriorLeafVerticesConsistent)
{
    const std::array<int,3> dims = {{12, 12, 4}};
    const auto g = makeGrid(dims, [](int, int, int k_) { return double(nodeOf(k_)); });

    Dune::CpGrid grid;
    grid.createCartesian(dims, /* cellSize = */ {{1.0, 1.0, 1.0}});
    if (grid.comm().size() < 2) {
        return;
    }
    std::vector<int> parts(static_cast<std::size_t>(dims[0])*dims[1]*dims[2]);
    const int np = grid.comm().size();
    for (int k = 0; k < dims[2]; ++k) {
        for (int j = 0; j < dims[1]; ++j) {
            for (int i = 0; i < dims[0]; ++i) {
                parts[i + dims[0]*j + dims[0]*dims[1]*k] = (i < 8) ? 0 : (1 + ((i - 8) % (np - 1)));
            }
        }
    }
    grid.loadBalance(parts, /* ownersFirst =*/ false, /* addCornerCells = */ true, /* overlapLayers = */ 2);
    useConformingBuilder(grid, g);
    grid.addLgrsUpdateLeafView(/* cells_per_dim_vec = */ {{2,2,2}},
    /* startIJK_vec = */ {{2,2,1}},
    /* endIJK_vec = */ {{5,5,3}},
    /* lgr_name_vec = */ {"LGR1"});

    // id, x, y, z, partition type, rank
    std::vector<double> mine;
    const auto& gv = grid.leafGridView();
    const auto& ids = grid.globalIdSet();
    for (const auto& v : Dune::vertices(gv)) {
        const auto x = v.geometry().center();
        mine.insert(mine.end(), {static_cast<double>(ids.id(v)), x[0], x[1], x[2],
                                 static_cast<double>(v.partitionType()),
                                 static_cast<double>(grid.comm().rank())});
    }
    const int n = static_cast<int>(mine.size());
    std::vector<int> counts(np);
    grid.comm().allgather(&n, /* count = */ 1, counts.data());
    std::vector<int> displ(np + 1, 0);
    for (int r = 0; r < np; ++r) {
        displ[r + 1] = displ[r] + counts[r];
    }
    std::vector<double> all(displ[np]);
    grid.comm().allgatherv(mine.data(), n, all.data(), counts.data(), displ.data());

    std::map<long, std::array<double,3>> posOfId;
    std::map<std::array<long,3>, long> idOfPos;
    std::map<long, std::array<int,2>> owners; // interior count, border count
    int idClash = 0, posClash = 0;
    for (std::size_t e = 0; e < all.size(); e += 6) {
        const long id = static_cast<long>(all[e]);
        const std::array<double,3> x {all[e+1], all[e+2], all[e+3]};
        const std::array<long,3> key {std::lround(x[0]*1e6), std::lround(x[1]*1e6), std::lround(x[2]*1e6)};
        const auto [it, fresh] = posOfId.emplace(id, x);
        if (!fresh && (std::abs(it->second[0]-x[0]) + std::abs(it->second[1]-x[1])
                       + std::abs(it->second[2]-x[2])) > 1e-9) {
            ++idClash;
        }
        const auto [pit, pfresh] = idOfPos.emplace(key, id);
        if (!pfresh && pit->second != id) {
            ++posClash;
        }
        const auto type = static_cast<Dune::PartitionType>(static_cast<int>(all[e+4]));
        auto& o = owners[id];
        o[0] += (type == Dune::InteriorEntity);
        o[1] += (type == Dune::BorderEntity);
    }
    int badOwner = 0;
    for (const auto& [id, o] : owners) {
        const bool ok = (o[0] == 1 && o[1] == 0) || (o[0] == 0 && o[1] >= 1);
        badOwner += !ok;
    }
    if (grid.comm().rank() == 0) {
        std::cout << "leaf vertices: " << owners.size() << " ids, " << idOfPos.size()
                  << " positions; one id at two positions " << idClash
                  << ", one position under two ids " << posClash
                  << ", ids without a single owner " << badOwner << std::endl;
    }
    BOOST_CHECK_EQUAL(idClash, 0);
    BOOST_CHECK_EQUAL(posClash, 0);
    BOOST_CHECK_EQUAL(badOwner, 0);
    checkUniqueGlobalIds(grid);
}

// Refined cell ids depend on the LGR and the cell's place in it, not on the partition.
BOOST_AUTO_TEST_CASE(refinedCellIdsIndependentOfPartition)
{
    const std::array<int,3> dims = {{16, 16, 2}};
    const auto g = makeGrid(dims, [](int, int, int k_) { return double(nodeOf(k_)); });
    const auto refine = [&g](Dune::CpGrid& grid) {
        useConformingBuilder(grid, g);
        grid.addLgrsUpdateLeafView({{2,2,2}, {3,3,1}, {2,2,1}},
                                   {{2,2,0}, {11,11,0}, {1,1,1}},
                                   {{5,5,2}, {14,14,1}, {3,3,3}},
                                   {"LGR1", "LGR2", "NEST1"},
                                   {"GLOBAL", "GLOBAL", "LGR1"});
    };

    Dune::CpGrid serial(MPI_COMM_SELF);
    serial.createCartesian(dims, {{1.0, 1.0, 1.0}});
    refine(serial);
    BOOST_REQUIRE_EQUAL(serial.maxLevel(), 3);
    const auto& ids = serial.globalIdSet();

    long offset = 0; // one above every level-zero id, then past each LGR's Cartesian box
    for (const auto& e : Dune::elements(serial.levelGridView(0))) {
        offset = std::max(offset, static_cast<long>(ids.id(e)) + 1);
    }
    for (const auto& v : Dune::vertices(serial.levelGridView(0))) {
        offset = std::max(offset, static_cast<long>(ids.id(v)) + 1);
    }
    for (int level = 1; level <= serial.maxLevel(); ++level) {
        int wrong = 0;
        for (const auto& e : Dune::elements(serial.levelGridView(level))) {
            wrong += ids.id(e) != offset + e.getLevelCartesianIdx();
        }
        BOOST_CHECK_EQUAL(wrong, 0);
        const auto& d = serial.currentData()[level]->logicalCartesianSize();
        offset += static_cast<long>(d[0])*d[1]*d[2];
    }
    std::set<long> cellIds, pointIds;
    int leafDiffers = 0;
    for (const auto& e : Dune::elements(serial.leafGridView())) {
        cellIds.insert(ids.id(e));
        leafDiffers += ids.id(e) != ids.id(e.getLevelElem());
    }
    for (const auto& v : Dune::vertices(serial.leafGridView())) {
        pointIds.insert(ids.id(v));
    }
    BOOST_CHECK_EQUAL(leafDiffers, 0);
    BOOST_CHECK_EQUAL(cellIds.size(), static_cast<std::size_t>(serial.size(0)));
    BOOST_CHECK_EQUAL(pointIds.size(), static_cast<std::size_t>(serial.size(3)));
    BOOST_CHECK(std::ranges::none_of(pointIds, [&cellIds](long id) { return cellIds.count(id) > 0; }));

    Dune::CpGrid grid;
    grid.createCartesian(dims, {{1.0, 1.0, 1.0}});
    const int np = grid.comm().size();
    if (np < 2 || np > 4) {
        return; // four quadrants below; loadBalance() refuses a rank without cells
    }
    // 8x8 quadrants: LGR1 (and NEST1) on rank 0, LGR2 on rank 3 % np.
    std::vector<int> parts(static_cast<std::size_t>(dims[0])*dims[1]*dims[2]);
    for (std::size_t c = 0; c < parts.size(); ++c) {
        const int i = static_cast<int>(c % dims[0]);
        const int j = static_cast<int>((c / dims[0]) % dims[1]);
        parts[c] = (i/8 + 2*(j/8)) % np;
    }
    grid.loadBalance(parts, false, true, 2);
    refine(grid);

    const auto reference = leafIdsByCentre(serial);
    const auto mine = leafIdsByCentre(grid);
    BOOST_CHECK_EQUAL(mismatches(grid, mine, reference), 0);
    BOOST_CHECK_EQUAL(grid.comm().sum(static_cast<int>(mine.size())), static_cast<int>(reference.size()));
    BOOST_CHECK_EQUAL(mismatches(grid, leafVertexIdsByPosition(grid), leafVertexIdsByPosition(serial)), 0);
}

// Corners of the split faces on a faulted box boundary exist only on the leaf; their ids
// must not depend on the partition either.
BOOST_AUTO_TEST_CASE(splitCornerIdsIndependentOfPartition)
{
    const std::array<int,3> dims = {{8, 8, 2}};
    // Unit cells; the columns i >= 4 are 0.6 deeper, a fault between i = 3 and i = 4.
    const auto g = makeGrid(dims, [](int i_, int, int k_) {
        return nodeOf(k_) + ((cellOf(i_) >= 4) ? 0.6 : 0.0);
    });
    std::ostringstream deckString;
    deckString << "RUNSPEC\nDIMENS\n 8 8 2 /\nGRID\nCOORD\n";
    for (const double v : g.coord) {
        deckString << ' ' << v;
    }
    deckString << " /\nZCORN\n";
    for (const double v : g.zcorn) {
        deckString << ' ' << v;
    }
    deckString << " /\nPORO\n 128*0.2 /\nCARFIN\n'LGR1' 2 4 1 2 1 2 6 4 4 /\nENDFIN\n";
    const auto deck = Opm::Parser{}.parseString(deckString.str());
    Opm::EclipseState state(deck);
    auto eclGrid = state.getInputGrid();
    const auto build = [&](Dune::CpGrid& grid) {
        grid.setLgrBackend(Opm::Refinement::Backend::Conforming);
        grid.processEclipseFormat(&eclGrid, &state, false, false, false);
    };
    const auto refine = [](Dune::CpGrid& grid) {
        grid.addLgrsUpdateLeafView({{2,2,2}}, {{1,0,0}}, {{4,2,2}}, {"LGR1"}); // high side on the fault
    };

    Dune::CpGrid serial(MPI_COMM_SELF);
    build(serial);
    refine(serial);
    BOOST_REQUIRE_GT(static_cast<std::size_t>(serial.size(3)),
                     serial.currentData().back()->cornerHistorySize()); // split corners exist

    Dune::CpGrid grid;
    const int np = grid.comm().size();
    if (np < 2) {
        return;
    }
    build(grid);
    std::vector<int> parts(static_cast<std::size_t>(dims[0])*dims[1]*dims[2]);
    for (std::size_t c = 0; c < parts.size(); ++c) {
        const int j = static_cast<int>((c / dims[0]) % dims[1]);
        parts[c] = (j < 4) ? 0 : 1 + (j - 4) % (np - 1);
    }
    grid.loadBalance(parts, false, true, 2);
    refine(grid);

    BOOST_CHECK_EQUAL(mismatches(grid, leafIdsByCentre(grid), leafIdsByCentre(serial)), 0);
    BOOST_CHECK_EQUAL(mismatches(grid, leafVertexIdsByPosition(grid), leafVertexIdsByPosition(serial)), 0);
}

BOOST_AUTO_TEST_CASE(boxTouchingOverlapThrows)
{
    const std::array<int,3> dims = {{12, 4, 2}};
    const auto g = makeGrid(dims, [](int, int, int k_) { return double(nodeOf(k_)); });

    Dune::CpGrid grid;
    grid.createCartesian(dims, /* cellSize = */ {{1.0, 1.0, 1.0}}); // unit cells, matching g

    const int np = grid.comm().size();
    if (np != 2) {
        return;
    }

    // Split exactly at i=6; a box straddling i=6 crosses the rank boundary.
    std::vector<int> parts(static_cast<std::size_t>(dims[0])*dims[1]*dims[2]);
    for (int k = 0; k < dims[2]; ++k) {
        for (int j = 0; j < dims[1]; ++j) {
            for (int i = 0; i < dims[0]; ++i) {
                parts[i + dims[0]*j + dims[0]*dims[1]*k] = (i < 6) ? 0 : 1;
            }
        }
    }
    grid.loadBalance(parts, /* ownersFirst =*/ false, /* addCornerCells =*/ true, /* overlapLayers = */ 2);

    useConformingBuilder(grid, g);

    // Box i in [5,8) straddles the i=6 partition boundary -> must throw.
    BOOST_CHECK_THROW(grid.addLgrsUpdateLeafView(/* cells_per_dim_vec = */ {{2,2,2}},
                                                 /* startIJK_vec = */      {{5,1,0}},
                                                 /* endIJK_vec = */        {{8,3,2}},
                                                 /* lgr_name_vec = */      {"LGR1"}),
                      std::runtime_error);  // rethrown collectively on every rank
}

// A refusal of the leaf assembly fires only on the rank that holds the box. Every rank
// throws, so that none waits in the collective operations after the refusal.
BOOST_AUTO_TEST_CASE(leafAssemblyRefusalThrowsOnEveryRank)
{
    // Unit cells; the columns i >= 2 are 0.6 deeper, a fault between i = 1 and i = 2.
    const std::array<int,3> dims = {{12, 3, 2}};
    const auto g = makeGrid(dims, [](int i_, int, int k_) {
        return nodeOf(k_) + ((cellOf(i_) >= 2) ? 0.6 : 0.0);
    });

    // Through an EclipseGrid, which rank 0 processes and the other ranks wait for.
    const Opm::EclipseGrid eclGrid(dims, g.coord, g.zcorn);
    Dune::CpGrid grid;
    grid.processEclipseFormat(&eclGrid, /* ecl_state = */ nullptr, /* periodic_extension = */ false,
                              /* turn_normals = */ false, /* clip_z = */ false, /* pinchActive = */ false,
                              /* edge_conformal = */ false);
    const int np = grid.comm().size();
    if (np < 2) {
        return;
    }
    // Rank 0 holds the columns i < 6, the boxes among them; the other ranks hold the rest.
    std::vector<int> parts(static_cast<std::size_t>(dims[0])*dims[1]*dims[2]);
    for (std::size_t c = 0; c < parts.size(); ++c) {
        const int i = static_cast<int>(c % dims[0]);
        parts[c] = (i < 6) ? 0 : 1 + (i - 6) % (np - 1);
    }
    grid.loadBalance(parts, /* ownersFirst = */ false, /* addCornerCells = */ true, /* overlapLayers = */ 2);
    useConformingBuilder(grid, g);

    // LGR1 refines the columns i = 0..3 into 12x3x6 cells, the fault between its i = 5
    // and i = 6. NEST refines its cells i = 4..7, j = 1, k = 1..4: across the throw its
    // cells face LGR1 cells outside it, k = 0 or 5. The leaf assembly refuses that nested
    // box on rank 0. Each rank checks its own exception: a check that communicates would
    // meet the collective operations a rank without the refusal is in.
    const int rank = grid.comm().rank();
    BOOST_CHECK_EXCEPTION(grid.addLgrsUpdateLeafView(/* cells_per_dim_vec = */        {{3,1,3}, {2,2,2}},
                                                     /* startIJK_vec = */             {{0,0,0}, {4,1,1}},
                                                     /* endIJK_vec = */               {{4,3,2}, {8,2,5}},
                                                     /* lgr_name_vec = */             {"LGR1", "NEST"},
                                                     /* lgr_parent_grid_name_vec = */ {"GLOBAL", "LGR1"}),
                          std::runtime_error,
                          [rank](const std::runtime_error& e) {
                              const std::string what = e.what();
                              return (rank == 0)
                                  ? ((what.find("failed on rank 0") != std::string::npos)
                                     && (what.find("must cover every layer") != std::string::npos))
                                  : (what.find("because rank 0 failed") != std::string::npos);
                          });
}
#endif // HAVE_MPI

// A deck-built Conforming grid refines after loadBalance() from the input rank 0 retained.
// A split-face corner that no refined box holds has no id. The process that has it and the
// processes that do not stop together, so that none waits in the reductions of the id
// assignment.
BOOST_AUTO_TEST_CASE(splitCornerWithoutBoxStopsEveryRank)
{
    Dune::CpGrid grid(Dune::MPIHelper::getLocalCommunicator());
    const auto g = makeGrid({2, 1, 1}, flat);
    grid.processEclipseFormat(g.raw(), false);
    const auto comm = Dune::MPIHelper::getCommunicator();
    const bool hasCorner = (Dune::MPIHelper::instance().rank() == 0);
    const std::vector<std::array<int,2>> splitKeys = hasCorner
        ? std::vector<std::array<int,2>>{{-1, -1}} : std::vector<std::array<int,2>>{};
    BOOST_CHECK_THROW(Opm::Refinement::assignRefinedIds(grid.currentData(), /* numBoxes = */ 0,
                                                        /* leafToLevel = */ {}, /* leafCornerHistory = */ {},
                                                        splitKeys, comm),
                      std::logic_error);
}

BOOST_AUTO_TEST_CASE(retainedInputReachesEveryRank)
{
    const std::string deckString = R"(RUNSPEC
DIMENS
 10 6 3 /
GRID
CARFIN
'LGR1' 2 3 3 3 1 1 4 1 1 /
ENDFIN
DX
 180*1 /
DY
 180*1 /
DZ
 180*1 /
BOX
 1 10 1 6 1 1 /
TOPS
 60*0 /
ENDBOX
PORO
 180*0.2 /
)";
    const auto deck = Opm::Parser{}.parseString(deckString);
    Opm::EclipseState state(deck);
    auto eclGrid = state.getInputGrid();

    Dune::CpGrid grid;
    if (grid.comm().size() < 2) {
        return;
    }
    grid.setLgrBackend(Opm::Refinement::Backend::Conforming);
    grid.processEclipseFormat(&eclGrid, &state, /* periodic_extension = */ false, /* turn_normals = */ false, /* clip_z = */ false);
    // The box (i = 1..2) stays inside rank 0's block i < 6, clear of its overlap.
    const int np = grid.comm().size();
    std::vector<int> parts(10*6*3);
    for (std::size_t c = 0; c < parts.size(); ++c) {
        const int i = static_cast<int>(c % 10);
        parts[c] = (i < 6) ? 0 : 1 + (i - 6) % (np - 1);
    }
    grid.loadBalance(parts, /* ownersFirst =*/ false, /* addCornerCells =*/ true, /* overlapLayers = */ 2);
    grid.addLgrsUpdateLeafView(/* cells_per_dim_vec = */ {{2, 1, 1}},
                                                         /* startIJK_vec = */             {{1, 2, 0}},
                                                         /* endIJK_vec =*/                {{3, 3, 1}},
                                                         /* lgr_name_vec = */          {"LGR1"});

    int interior = 0;
    int refined = 0;
    for (const auto& element : Dune::elements(grid.leafGridView(), Dune::Partitions::interior)) {
        ++interior;
        refined += element.hasFather() ? 1 : 0;
    }
    BOOST_CHECK_EQUAL(grid.comm().sum(interior), 180 - 2 + 4);
    BOOST_CHECK_EQUAL(grid.comm().sum(refined), 4);
    checkUniqueGlobalIds(grid);
}

namespace
{

// A deck-built 12x12x3 grid of unit cells with the CARFIN boxes given, distributed with rank 0
// holding the columns i < 6 and the other ranks the columns i >= 6, split by j, and then
// refined: two boxes of two hosts in one layer, each host refined 2x1x1. Checks the cells of
// the distributed leaf, the number of ranks that hold refined cells, and the global ids.
void refineTwoBoxesAfterLoadBalancing(const std::string& carfin,
                                      const std::vector<std::array<int,3>>& startIJK,
                                      const std::vector<std::array<int,3>>& endIJK,
                                      int ranksWithRefinedCells)
{
    const std::string deckString = "RUNSPEC\nDIMENS\n 12 12 3 /\nGRID\n" + carfin
        + "DX\n 432*1 /\nDY\n 432*1 /\nDZ\n 432*1 /\n"
          "BOX\n 1 12 1 12 1 1 /\nTOPS\n 144*0 /\nENDBOX\nPORO\n 432*0.2 /\n";
    const auto deck = Opm::Parser{}.parseString(deckString);
    Opm::EclipseState state(deck);
    auto eclGrid = state.getInputGrid();

    Dune::CpGrid grid;
    if (grid.comm().size() < 2) {
        return;
    }
    grid.setLgrBackend(Opm::Refinement::Backend::Conforming);
    grid.processEclipseFormat(&eclGrid, &state, /* periodic_extension = */ false, /* turn_normals = */ false,
                              /* clip_z = */ false);
    const int np = grid.comm().size();
    std::vector<int> parts(12*12*3);
    for (std::size_t c = 0; c < parts.size(); ++c) {
        const int i = static_cast<int>(c % 12);
        const int j = static_cast<int>((c / 12) % 12);
        parts[c] = (i < 6) ? 0 : 1 + (j*(np - 1)) / 12;
    }
    grid.loadBalance(parts, /* ownersFirst = */ false, /* addCornerCells = */ true, /* overlapLayers = */ 2);
    grid.addLgrsUpdateLeafView(/* cells_per_dim_vec = */ {{2, 1, 1}, {2, 1, 1}},
                               /* startIJK_vec = */      startIJK,
                               /* endIJK_vec = */        endIJK,
                               /* lgr_name_vec = */      {"LGR1", "LGR2"});

    int interior = 0;
    int refined = 0;
    for (const auto& element : Dune::elements(grid.leafGridView(), Dune::Partitions::interior)) {
        ++interior;
        refined += element.hasFather() ? 1 : 0;
    }
    BOOST_CHECK_EQUAL(grid.comm().sum(interior), 432 - 4 + 8);
    BOOST_CHECK_EQUAL(grid.comm().sum(refined), 8);
    BOOST_CHECK_EQUAL(grid.comm().sum(refined > 0 ? 1 : 0), ranksWithRefinedCells);
    checkUniqueGlobalIds(grid);
}

} // anonymous namespace

// Two LGRs on one rank: both boxes are in rank 0's columns, clear of its overlap, and rank 0
// refines both.
BOOST_AUTO_TEST_CASE(twoLgrsOnOneRank)
{
    refineTwoBoxesAfterLoadBalancing("CARFIN\n'LGR1' 2 3 2 2 1 1 4 1 1 /\nENDFIN\n"
                                     "CARFIN\n'LGR2' 2 3 5 5 1 1 4 1 1 /\nENDFIN\n",
                                     /* startIJK = */ {{1, 1, 0}, {1, 4, 0}},
                                     /* endIJK = */ {{3, 2, 1}, {3, 5, 1}},
                                     /* ranksWithRefinedCells = */ 1);
}

// LGR1 on rank 0 and LGR2 on rank 1: each rank refines its own box.
BOOST_AUTO_TEST_CASE(twoLgrsOnTwoRanks)
{
    refineTwoBoxesAfterLoadBalancing("CARFIN\n'LGR1' 2 3 2 2 1 1 4 1 1 /\nENDFIN\n"
                                     "CARFIN\n'LGR2' 9 10 1 1 1 1 4 1 1 /\nENDFIN\n",
                                     /* startIJK = */ {{1, 1, 0}, {8, 0, 0}},
                                     /* endIJK = */ {{3, 2, 1}, {10, 1, 1}},
                                     /* ranksWithRefinedCells = */ 2);
}

#if HAVE_MPI
// The simulator's protocol: the grid is distributed with the box kept on one rank, refined in
// the distributed view, then in the global view (rank 0's whole grid, used for output), and the
// ids synchronised. Both views are refined, and the ids of the distributed leaf stay unique.
BOOST_AUTO_TEST_CASE(distributedAndGlobalViewsAreBothRefined)
{
    const std::string deckString = R"(RUNSPEC
DIMENS
 12 12 4 /
GRID
CARFIN
'LGR1' 3 4 3 4 1 2 4 4 4 /
ENDFIN
DX
 576*1 /
DY
 576*1 /
DZ
 576*1 /
BOX
 1 12 1 12 1 1 /
TOPS
 144*0 /
ENDBOX
PORO
 576*0.2 /
)";
    const auto deck = Opm::Parser{}.parseString(deckString);
    Opm::EclipseState state(deck);
    auto eclGrid = state.getInputGrid();

    Dune::CpGrid grid;
    if (grid.comm().size() < 2) {
        return;
    }
    grid.setLgrBackend(Opm::Refinement::Backend::Conforming);
    grid.processEclipseFormat(&eclGrid, &state, /* periodic_extension = */ false, /* turn_normals = */ false,
                              /* clip_z = */ false);
    std::set<int> box;
    for (int k = 0; k < 2; ++k) {
        for (int j = 2; j < 4; ++j) {
            for (int i = 2; i < 4; ++i) {
                box.insert(i + 12*j + 144*k);
            }
        }
    }
    grid.setPartitionCartesianIdxGroups({box}, /*haloLayers=*/1);
    grid.loadBalance(/*overlapLayers=*/1, Dune::PartitionMethod::zoltanGoG);
    grid.addLgrsUpdateLeafView(/* cells_per_dim_vec = */ {{2, 2, 2}},
                               /* startIJK_vec = */      {{2, 2, 0}},
                               /* endIJK_vec = */        {{4, 4, 2}},
                               /* lgr_name_vec = */      {"LGR1"});

    grid.switchToGlobalView();
    grid.addLgrsUpdateLeafView(/* cells_per_dim_vec = */ {{2, 2, 2}},
                               /* startIJK_vec = */      {{2, 2, 0}},
                               /* endIJK_vec = */        {{4, 4, 2}},
                               /* lgr_name_vec = */      {"LGR1"});
    BOOST_CHECK_EQUAL(grid.maxLevel(), 1);
    // Only rank 0 holds the global view.
    BOOST_CHECK_EQUAL(grid.comm().sum(grid.size(0)), 576 - 8 + 64);
    grid.switchToDistributedView();
    grid.syncDistributedGlobalCellIds();

    int interior = 0;
    int refined = 0;
    std::vector<std::int64_t> ids;
    for (const auto& element : Dune::elements(grid.leafGridView(), Dune::Partitions::interior)) {
        ++interior;
        refined += element.hasFather() ? 1 : 0;
        ids.push_back(grid.globalIdSet().id(element));
    }
    BOOST_CHECK_EQUAL(grid.comm().sum(interior), 576 - 8 + 64);
    BOOST_CHECK_EQUAL(grid.comm().sum(refined), 64);
    std::vector<std::int64_t> allIds;
    std::tie(allIds, std::ignore) = Opm::gatherv(ids, grid.comm(), /* root = */ 0);
    if (grid.comm().rank() == 0) {
        BOOST_CHECK_EQUAL(std::set<std::int64_t>(allIds.begin(), allIds.end()).size(), allIds.size());
    }
    checkUniqueGlobalIds(grid);
}
#endif // HAVE_MPI

#if HAVE_MPI
namespace
{
// Each cell of a view as its centre, its volume, and the centre and area of each of its faces,
// rounded, so that cells of two grids can be compared.
template <class View>
std::vector<double> describeCells(const View& view, bool interiorOnly)
{
    std::vector<double> cells; // per cell: centre, volume, number of faces, (face centre, area)*
    for (const auto& element : Dune::elements(view)) {
        if (interiorOnly && element.partitionType() != Dune::InteriorEntity) {
            continue;
        }
        const auto centre = element.geometry().center();
        cells.insert(cells.end(), {centre[0], centre[1], centre[2], element.geometry().volume()});
        std::vector<double> faces;
        for (const auto& intersection : Dune::intersections(view, element)) {
            const auto faceCentre = intersection.geometry().center();
            faces.insert(faces.end(), {faceCentre[0], faceCentre[1], faceCentre[2], intersection.geometry().volume()});
        }
        cells.push_back(static_cast<double>(faces.size() / 4));
        cells.insert(cells.end(), faces.begin(), faces.end());
    }
    return cells;
}

std::map<std::array<long,3>, std::vector<long>> cellsByCentre(const std::vector<double>& cells)
{
    const auto round = [](double x) { return std::lround(x * 1e6); };
    std::map<std::array<long,3>, std::vector<long>> byCentre;
    for (std::size_t i = 0; i < cells.size(); ) {
        const std::array<long,3> centre{round(cells[i]), round(cells[i + 1]), round(cells[i + 2])};
        std::vector<std::array<long,4>> faces(static_cast<std::size_t>(cells[i + 4]));
        const long volume = round(cells[i + 3]);
        i += 5;
        for (auto& face : faces) {
            face = {round(cells[i]), round(cells[i + 1]), round(cells[i + 2]), round(cells[i + 3])};
            i += 4;
        }
        std::sort(faces.begin(), faces.end());
        auto& description = byCentre[centre];
        description.push_back(volume);
        for (const auto& face : faces) {
            description.insert(description.end(), face.begin(), face.end());
        }
    }
    return byCentre;
}
} // anonymous namespace

// A box over a pinched-out layer, refined after loadBalance() on a rank other than 0, has the
// cells and faces of the one-rank leaf: every rank refines with level zero's PINCH state.
BOOST_AUTO_TEST_CASE(pinchedBoxRefinedOnAnotherRankAsOnOneRank)
{
    // 6x6x3 unit columns. Layer 2 has no thickness, and PINCH joins layers 1 and 3 across it.
    std::string deckString = "RUNSPEC\nDIMENS\n 6 6 3 /\nGRID\nCARFIN\n'A' 3 4 3 4 1 3 4 4 3 /\nENDFIN\nCOORD\n";
    for (int j = 0; j <= 6; ++j) {
        for (int i = 0; i <= 6; ++i) {
            deckString += " " + std::to_string(i) + " " + std::to_string(j) + " 0 "
                        + std::to_string(i) + " " + std::to_string(j) + " 8\n";
        }
    }
    deckString += "/\nZCORN\n 144*0 576*1 144*2 /\nPORO\n 108*0.2 /\nPINCH\n 0.001 GAP 1* TOPBOT TOP /\n";
    const auto deck = Opm::Parser{}.parseString(deckString);
    Opm::EclipseState state(deck);
    auto eclGrid = state.getInputGrid();

    Dune::CpGrid grid;
    if (grid.comm().size() < 2) {
        return;
    }
    const int rank = grid.comm().rank();
    std::vector<double> reference;
    if (rank == 0) {
        Dune::CpGrid oneRank(Dune::MPIHelper::getLocalCommunicator());
        oneRank.setLgrBackend(Opm::Refinement::Backend::Conforming);
        oneRank.processEclipseFormat(&eclGrid, &state, /* periodic_extension = */ false, /* turn_normals = */ false,
                                     /* clip_z = */ false);
        oneRank.addLgrsUpdateLeafView(/* cells_per_dim_vec = */ {{2, 2, 1}},
                                      /* startIJK_vec = */      {{2, 2, 0}},
                                      /* endIJK_vec = */        {{4, 4, 3}},
                                      /* lgr_name_vec = */      {"A"});
        reference = describeCells(oneRank.leafGridView(), /* interiorOnly = */ false);
    }

    grid.setLgrBackend(Opm::Refinement::Backend::Conforming);
    grid.processEclipseFormat(&eclGrid, &state, /* periodic_extension = */ false, /* turn_normals = */ false,
                              /* clip_z = */ false);
    // The box (i, j = 2..3) and a layer of cells around it on rank 1, clear of its overlap; the
    // other cells on the other ranks. One part per active cell (the pinched layer is inactive).
    const int np = grid.comm().size();
    std::vector<int> parts;
    for (const int cartesian : grid.globalCell()) {
        const int i = cartesian % 6;
        const int j = (cartesian / 6) % 6;
        const bool aroundBox = (i >= 1) && (i <= 4) && (j >= 1) && (j <= 4);
        parts.push_back(aroundBox ? 1 : ((np == 2) ? 0 : std::vector<int>{0, 2, 3}[(i + j) % std::min(np - 1, 3)]));
    }
    grid.loadBalance(parts, /* ownersFirst = */ false, /* addCornerCells = */ false, /* overlapLayers = */ 1);
    grid.addLgrsUpdateLeafView(/* cells_per_dim_vec = */ {{2, 2, 1}},
                               /* startIJK_vec = */      {{2, 2, 0}},
                               /* endIJK_vec = */        {{4, 4, 3}},
                               /* lgr_name_vec = */      {"A"});

    std::vector<double> distributed;
    std::tie(distributed, std::ignore) = Opm::gatherv(describeCells(grid.leafGridView(), /* interiorOnly = */ true),
                                                      grid.comm(), /* root = */ 0);
    if (rank == 0) {
        const auto expected = cellsByCentre(reference);
        const auto got = cellsByCentre(distributed);
        int missing = 0;
        int differ = 0;
        for (const auto& [centre, description] : expected) {
            const auto it = got.find(centre);
            missing += (it == got.end()) ? 1 : 0;
            differ += (it != got.end() && it->second != description) ? 1 : 0;
        }
        BOOST_CHECK_EQUAL(got.size(), expected.size());
        BOOST_CHECK_EQUAL(missing, 0);
        BOOST_CHECK_EQUAL(differ, 0);
    }
    checkUniqueGlobalIds(grid);
}
#endif // HAVE_MPI
