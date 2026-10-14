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

#define BOOST_TEST_MODULE ConformingBeforeLoadBalancingTests
#include <boost/test/unit_test.hpp>

#include <opm/grid/CpGrid.hpp>
#include <opm/grid/cpgrid/refinement/conforming/ConformingBlockBuilder.hpp>
#include <opm/grid/cpgrid/refinement/RefinementBuilder.hpp>

#include <tests/cpgrid/lgr/ConformingTestHelpers.hpp>

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>

#include <array>
#include <exception>
#include <memory>
#include <sstream>
#include <string>

// The conforming refinement of a grid that is not yet load balanced. Run on one rank and
// on several: before load balancing the whole grid is on rank 0, and the other ranks hold
// no cells.

using namespace Opm::ConformingTest;

BOOST_GLOBAL_FIXTURE(MPIFixture);

// A box with an inactive host cell is refined on rank 0 like any other box.
BOOST_AUTO_TEST_CASE(boxWithInactiveHostRefinesBeforeLoadBalancing)
{
    // 12x12x4 unit cells; cell (2,2,2) (I,J,K from 1), inside the box, is inactive.
    const std::string deckString = R"(RUNSPEC
DIMENS
 12 12 4 /
GRID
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
ACTNUM
 157*1 0 418*1 /
PORO
 576*0.2 /
)";
    const auto deck = Opm::Parser{}.parseString(deckString);
    Opm::EclipseState state(deck);
    auto eclGrid = state.getInputGrid();

    Dune::CpGrid grid;
    grid.setLgrBackend(Opm::Refinement::Backend::Conforming);
    grid.processEclipseFormat(&eclGrid, &state, false, false, false);
    const auto comm = grid.comm();
    BOOST_REQUIRE_EQUAL(grid.size(0), (comm.rank() == 0) ? 575 : 0);

    // Every rank refines from the same corner-point input.
    grid.setRefinementBuilder(std::make_shared<Opm::Refinement::ConformingBlockBuilder>(
        std::array<int,3>{12, 12, 4}, eclGrid.getCOORD(), eclGrid.getZCORN(), eclGrid.getACTNUM()));

    // The box is I = 1..6 (all J and K). A rank that refuses it throws; the ranks agree
    // on the outcome before the grid is checked.
    int refused = 0;
    try {
        grid.addLgrsUpdateLeafView(/* cells_per_dim_vec = */ {{2, 2, 2}},
                                   /* startIJK_vec = */      {{0, 0, 0}},
                                   /* endIJK_vec = */        {{6, 12, 4}},
                                   /* lgr_name_vec = */      {"LGR1"});
    }
    catch (const std::exception& e) {
        refused = 1;
        BOOST_ERROR("Rank " << comm.rank() << " refused the box: " << e.what());
    }
    BOOST_REQUIRE_EQUAL(comm.max(refused), 0);

    // Rank 0 holds the refined grid: the 288 cells outside the box, and 8 children
    // of each of the 287 active cells inside it.
    BOOST_CHECK_EQUAL(grid.maxLevel(), 1);
    BOOST_CHECK_EQUAL(grid.size(0), (comm.rank() == 0) ? 288 + 287*8 : 0);
    BOOST_CHECK_CLOSE(comm.sum(totalVolume(grid)), 575.0, 1e-10);
    // The refined grid keeps level zero's communicator, so load balancing sees every rank.
    BOOST_CHECK_EQUAL(grid.comm().size(), comm.size());
}

// A box that a fault joins to a cell outside it is refused. Before load balancing only rank 0
// refines, and every rank throws: no rank goes on to wait for the others in the next
// collective operation. The grid is left unrefined.
BOOST_AUTO_TEST_CASE(refusedBoxIsRefusedOnEveryRank)
{
    // 8x8x2 unit cells; the cells I >= 5 (I from 1) are half a layer deeper. LGR1, over
    // I 3-6, J 2-4 and both layers, refines into 12x3x6 cells, the fault between its i = 5
    // and i = 6. NEST refines its cells i = 4..7, j = 1, k = 1..4: across the throw its
    // cells face LGR1 cells outside it, k = 0. The leaf assembly refuses that nested box.
    const auto g = makeGrid({8, 8, 2}, [](int i_, int, int k_) {
        return double(nodeOf(k_)) + ((cellOf(i_) >= 4) ? 0.5 : 0.0);
    });
    std::ostringstream deck;
    deck << "RUNSPEC\nDIMENS\n 8 8 2 /\nGRID\nCOORD\n";
    for (const double x : g.coord) {
        deck << ' ' << x;
    }
    deck << " /\nZCORN\n";
    for (const double z : g.zcorn) {
        deck << ' ' << z;
    }
    deck << " /\nPORO\n 128*0.2 /\n";
    const auto parsed = Opm::Parser{}.parseString(deck.str());
    Opm::EclipseState state(parsed);
    auto eclGrid = state.getInputGrid();

    Dune::CpGrid grid;
    grid.setLgrBackend(Opm::Refinement::Backend::Conforming);
    grid.processEclipseFormat(&eclGrid, &state, false, false, false);
    const auto comm = grid.comm();
    BOOST_REQUIRE_EQUAL(comm.sum(grid.size(0)), 128);
    grid.setRefinementBuilder(std::make_shared<Opm::Refinement::ConformingBlockBuilder>(
        std::array<int,3>{8, 8, 2}, eclGrid.getCOORD(), eclGrid.getZCORN(), eclGrid.getACTNUM()));

    std::string message;
    try {
        grid.addLgrsUpdateLeafView(/* cells_per_dim_vec = */        {{3, 1, 3}, {2, 2, 2}},
                                   /* startIJK_vec = */             {{2, 1, 0}, {4, 1, 1}},
                                   /* endIJK_vec = */               {{6, 4, 2}, {8, 2, 5}},
                                   /* lgr_name_vec = */             {"LGR1", "NEST"},
                                   /* lgr_parent_grid_name_vec = */ {"GLOBAL", "LGR1"});
    }
    catch (const std::exception& e) {
        message = e.what();
    }
    // Every rank throws; rank 0, which refines, names the fault.
    BOOST_CHECK(!message.empty());
    const bool namesFault = (message.find("fault or a pinch-out") != std::string::npos);
    BOOST_CHECK_EQUAL(comm.max(namesFault ? 1 : 0), 1);
    BOOST_CHECK_EQUAL(grid.maxLevel(), 0);
    BOOST_CHECK_EQUAL(comm.sum(grid.size(0)), 128);
}
