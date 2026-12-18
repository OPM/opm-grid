/*
  Copyright 2019 SINTEF Digital, Mathematics and Cybernetics.
  Copyright 2021 Equinor ASA.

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

#define NVERBOSE

#define BOOST_TEST_MODULE CpGridPINCH

#include <boost/test/unit_test.hpp>

#include <dune/common/version.hh>
#include <dune/grid/common/mcmgmapper.hh>
#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/EclipseState/Grid/EclipseGrid.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>
#include <opm/grid/CpGrid.hpp>
#include <string>
#include <utility>
#include <vector>

struct Fixture
{
    Fixture()
    {
        int m_argc = boost::unit_test::framework::master_test_suite().argc;
        char** m_argv = boost::unit_test::framework::master_test_suite().argv;
        Dune::MPIHelper::instance(m_argc, m_argv);
        Opm::OpmLog::setupSimpleDefaultLogging();
    }

    static int rank()
    {
        int m_argc = boost::unit_test::framework::master_test_suite().argc;
        char** m_argv = boost::unit_test::framework::master_test_suite().argv;
        return Dune::MPIHelper::instance(m_argc, m_argv).rank();
    }
};

BOOST_GLOBAL_FIXTURE(Fixture);

BOOST_AUTO_TEST_CASE(NoPinchWithThickness)
{
    BOOST_TEST_MESSAGE("Testing that pinch thickness does not create NNCs");
    // Specify a stack of three cells where the middle
    // cells is less thick than the PINCH thickness
    // Should still result in a grid with 3 cells.
    const std::string deckString =
        R"(RUNSPEC
        DIMENS
        1  1  3 /
        GRID
        COORD
        0 0 0  0 0 3
        1 0 0  1 0 3
        0 1 0  0 1 3
        1 1 0  1 1 3
        /
        ZCORN
        4*0
        8*1
        8*1.1
        4*2.1
        /
        PINCH
        0.02   NOGAP   1*   1*
        /
        )";

    Opm::Parser parser;
    const auto deck = parser.parseString(deckString);

    Dune::CpGrid grid;
    Opm::EclipseGrid ecl_grid(deck);

    grid.processEclipseFormat(&ecl_grid, nullptr, false, false, false);

    if(Fixture::rank() == 0)
    {
        BOOST_CHECK(grid.size(0)==3);
    }
}


BOOST_AUTO_TEST_CASE(PinchZeroVolumeNoBarrier)
{
    BOOST_TEST_MESSAGE("Testing that cells with zero volume present no barriers"
                       " with PINCH.");
    // Specify a stack of five cells where the middle
    // where two will present a barrier because of zero
    // value
    // cells is less thick than the PINCH thickness
    // Should still result in a grid with 3 cells.
    const std::string deckString =
        R"(RUNSPEC
        DIMENS
        1  1  5 /
        GRID
        COORD
        0 0 0  0 0 3
        1 0 0  1 0 3
        0 1 0  0 1 3
        1 1 0  1 1 3
        /
        ZCORN
        4*0
        8*1
        8*1
        8*1.1
        8*1.1
        4*2.1
        /
        PINCH
        0.01   NOGAP   1*   1*
        /
        )";

    Opm::Parser parser;
    const auto deck = parser.parseString(deckString);

    Dune::CpGrid grid;
    Opm::EclipseGrid ecl_grid(deck);

    grid.processEclipseFormat(&ecl_grid, nullptr, false, false, false);

    if(Fixture::rank() == 0)
    {
        BOOST_CHECK(grid.size(0)==3);
    }

    // Check that cells 2 and 4 present no barriers
    // i.d. each cell has neighbors
    const auto& gridView = grid.leafGridView();
    for(const auto& element : elements(gridView))
    {
        std::size_t neighbors = 0;
        for(auto it = gridView.ibegin(element), endIt = gridView.iend(element);
            it != endIt; ++it)
        {
            neighbors += it.neighbor();
        }
        BOOST_CHECK(neighbors > 0);
    }
}


BOOST_AUTO_TEST_CASE(NoPinchZeroVolumeBarrier)
{
    BOOST_TEST_MESSAGE("Testing that cells with zero volume present barriers"
                       " without PINCH.");
    // Specify a stack of five cells where the middle
    // where two will present a barrier because of zero
    // value
    // cells is less thick than the PINCH thickness
    // Should still result in a grid with 3 cells.
    const std::string deckString =
        R"(RUNSPEC
        DIMENS
        1  1  5 /
        GRID
        COORD
        0 0 0  0 0 3
        1 0 0  1 0 3
        0 1 0  0 1 3
        1 1 0  1 1 3
        /
        ZCORN
        4*0
        8*1
        8*1
        8*1.1
        8*1.1
        4*2.1
        /
        )";

    Opm::Parser parser;
    const auto deck = parser.parseString(deckString);

    Dune::CpGrid grid;
    Opm::EclipseGrid ecl_grid(deck);

    grid.processEclipseFormat(&ecl_grid, nullptr, false, false, false);

    if(Fixture::rank() == 0)
    {
        BOOST_CHECK(grid.size(0)==3);
    }

    // Check that cells 2 and 4 present no barriers
    // i.d. each cell has neighbors
    const auto& gridView = grid.leafGridView();
    for(const auto& element : elements(gridView))
    {
        for(auto it = gridView.ibegin(element), endIt = gridView.iend(element);
            it != endIt; ++it)
        {
            BOOST_CHECK(!it.neighbor());
        }
    }
}

BOOST_AUTO_TEST_CASE(PinchAllExcludesBothNumericalAquiferEndpoints)
{
    // Both columns have an inactive thin middle cell. Only column 2 should
    // have a PINCH connection. AQUCON goes to a different column.
    const std::string input = R"(RUNSPEC
OIL
WATER
DIMENS
 2 1 3 /
GRID
DX
 6*100 /
DY
 6*100 /
DZ
 2*10 2*0.1 2*10 /
TOPS
 2*2000 2*2010 2*2010.1 /
ACTNUM
 1 1 0 0 1 1 /
PINCH
 0.5 GAP 1* ALL /
PORO
 6*0.2 /
PERMX
 6*1000 /
PERMY
 6*200 /
PERMZ
 6*10 /
AQUNUM
 1 1 1 )";

    for (const auto layer : {1, 3}) {
        for (const auto edit : {false, true}) {
            BOOST_TEST_CONTEXT("AQUNUM layer " << layer << ", edit TRANZ " << edit) {
                const auto other = std::to_string(4 - layer);
                const auto deck = Opm::Parser{}.parseString(
                    input + std::to_string(layer) + " 1000 100 0.25 400 2010 200 /\n/\n"
                    + "AQUCON\n 1 2 2 1 1 " + other + " " + other + " 'I+' 1 1 /\n/\n"
                    + (edit ? "EDIT\nEQUALS\n TRANZ 11 /\n/\n" : "") + "END\n");
                Opm::EclipseState state(deck);
                Dune::CpGrid grid;
                grid.processEclipseFormat(&state.getInputGrid(), &state, false, false, false);

                if (Fixture::rank() == 0) {
                    const auto& pinch = state.getPinchNNC();
                    BOOST_CHECK_EQUAL(pinch.size(), 1u);
                    BOOST_REQUIRE(!pinch.empty());
                    BOOST_CHECK_EQUAL(pinch.front().cell1, 1u);
                    BOOST_CHECK_EQUAL(pinch.front().cell2, 5u);
                    BOOST_CHECK_GT(pinch.front().trans, 0.0);
                    const auto& aqucon = state.getInputNNC().input();
                    BOOST_REQUIRE_EQUAL(aqucon.size(), 1u);
                    BOOST_CHECK_GT(aqucon.front().trans, 0.0);
                }
            }
        }
    }
}
