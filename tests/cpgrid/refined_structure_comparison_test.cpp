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

  Structural-equivalence tests for the refinement builder: the refined
  result must match a grid built *directly* from the refined corner-point
  description (the upstream LgrChecks methodology). Faulted parents are
  the interesting case: the directly processed grid is the oracle for how
  the fault must look after refinement.
*/
#include <config.h>

#define BOOST_TEST_MODULE RefinedStructureComparisonTests
#include <boost/test/unit_test.hpp>

#include <opm/grid/CpGrid.hpp>
#include <opm/grid/cpgrid/refinement/conforming/GrdeclRefinement.hpp>
#include <opm/grid/cpgpreprocess/preprocess.h>

#include <tests/cpgrid/lgr/ConformingTestHelpers.hpp>

#include <array>
#include <cmath>
#include <map>
#include <set>
#include <vector>

using namespace Opm::ConformingTest;

namespace
{

// The corner-point processor's input for a refined block.
grdecl rawOf(const Opm::Refinement::RefinedBlockGrdecl& refined)
{
    const auto dims = refined.intDims();
    return grdecl{ {dims[0], dims[1], dims[2]},
                   refined.coord.data(), refined.zcorn.data(), refined.actnum.data() };
}

// Faulted, distorted, vertical-pillar test grid: fault plane between
// i-columns (faultI-1 | faultI) with the given throw.
TestGrdecl makeFaultedGrid(const std::array<int,3>& dims, int faultI, double throwZ)
{
    return makeGrid(dims, [faultI, throwZ](int i_, int j_, int k_) {
        const double y = cellOf(j_) + sideOf(j_);
        const double base = 2.0*(cellOf(k_) + sideOf(k_)) + 0.15*std::cos(0.7*y);
        return (cellOf(i_) >= faultI) ? base + throwZ : base;
    });
}

// Map from refined-local Cartesian index to (volume, centroid) of a grid
// built directly from a refined description.
std::map<int, std::pair<double, Dune::FieldVector<double,3>>>
cellGeometryByCartesian(const Dune::CpGrid& grid)
{
    std::map<int, std::pair<double, Dune::FieldVector<double,3>>> result;
    for (const auto& element : Dune::elements(grid.leafGridView())) {
        result[grid.globalCell()[element.index()]] =
            { element.geometry().volume(), element.geometry().center() };
    }
    return result;
}

// Interior faces of the leaf: facesPerPair() counts each face once.
int interiorFaces(const Dune::CpGrid& grid)
{
    int faces = 0;
    for (const auto& [cells, count] : facesPerPair(grid)) {
        faces += count;
    }
    return faces;
}

} // anonymous namespace

BOOST_GLOBAL_FIXTURE(MPIFixture);

// Whole-grid box on a faulted grid. There is no LGR boundary: level 1 is the
// refined description processed by the corner-point processor, the same input
// gridB is built from, and the leaf is that level. So this checks that the leaf
// keeps the level grid, not how the leaf assembler handles a box boundary
// (localFaultedBoxMatchesDirectBlockGrid has one).
BOOST_AUTO_TEST_CASE(globalBoxLeafMatchesLevelGrid)
{
    auto parent = makeFaultedGrid({4, 2, 2}, 2, 0.6);

    // A: refinement through the builder, one box covering everything.
    Dune::CpGrid gridA;
    auto rawParent = parent.raw();
    gridA.processEclipseFormat(rawParent, false);

    useConformingBuilder(gridA, parent);

    Opm::Refinement::BlockRefinement req;
    req.name = "GR";
    req.cellsPerDim = {2, 2, 2};
    req.startIJK = {0, 0, 0};
    req.endIJK = parent.dims;
    gridA.addLgrsUpdateLeafView({req.cellsPerDim}, {req.startIJK}, {req.endIJK}, {req.name});

    // B: the oracle - process the refined description directly.
    const auto refined = Opm::Refinement::refineBlock(parent.dims, parent.coord.data(),
                                                      parent.zcorn.data(), nullptr, req);
    Dune::CpGrid gridB;
    const auto rawRefined = rawOf(refined);
    gridB.processEclipseFormat(rawRefined, false);

    BOOST_REQUIRE_EQUAL(gridA.size(0), gridB.size(0));
    BOOST_CHECK_EQUAL(gridA.size(3), gridB.size(3));
    BOOST_CHECK_EQUAL(interiorFaces(gridA), interiorFaces(gridB));

    // Per-cell match through the refined-local Cartesian index: every leaf
    // cell of A corresponds to exactly one cell of B with the same volume
    // and centroid - including the cells along the refined fault.
    const auto oracle = cellGeometryByCartesian(gridB);
    int matched = 0;
    for (const auto& element : Dune::elements(gridA.leafGridView())) {
        BOOST_REQUIRE(element.hasFather());
        const int levelIdx = element.getLevelElem().index();
        const int refinedCart = gridA.currentData()[1]->globalCell()[levelIdx];
        const auto it = oracle.find(refinedCart);
        BOOST_REQUIRE(it != oracle.end());
        BOOST_CHECK_CLOSE(element.geometry().volume(), it->second.first, 1e-10);
        for (int c = 0; c < 3; ++c) {
            BOOST_CHECK_SMALL(element.geometry().center()[c] - it->second.second[c], 1e-10);
        }
        ++matched;
    }
    BOOST_CHECK_EQUAL(matched, gridB.size(0));
}

// Local box containing a fault: the refined region of the leaf must match
// the directly processed block description cell by cell, and the interior
// connectivity of the refined region (including the refined fault
// connections) must agree with the oracle's.
BOOST_AUTO_TEST_CASE(localFaultedBoxMatchesDirectBlockGrid)
{
    auto parent = makeFaultedGrid({5, 3, 2}, 2, 0.6);

    Dune::CpGrid gridA;
    auto rawParent = parent.raw();
    gridA.processEclipseFormat(rawParent, false);

    useConformingBuilder(gridA, parent);

    // Box {1..4} x {0..3} x {0..2}: fault plane i=2 strictly inside.
    Opm::Refinement::BlockRefinement req;
    req.name = "LGR1";
    req.cellsPerDim = {3, 2, 2};
    req.startIJK = {1, 0, 0};
    req.endIJK = {4, 3, 2};
    gridA.addLgrsUpdateLeafView({req.cellsPerDim}, {req.startIJK}, {req.endIJK}, {req.name});

    const auto refined = Opm::Refinement::refineBlock(parent.dims, parent.coord.data(),
                                                      parent.zcorn.data(), nullptr, req);
    Dune::CpGrid gridB;
    const auto rawRefined = rawOf(refined);
    gridB.processEclipseFormat(rawRefined, false);

    // Cell-by-cell match of the refined region.
    const auto oracle = cellGeometryByCartesian(gridB);
    int refinedCells = 0;
    for (const auto& element : Dune::elements(gridA.leafGridView())) {
        if (!element.hasFather()) {
            continue;
        }
        ++refinedCells;
        const int levelIdx = element.getLevelElem().index();
        const int refinedCart = gridA.currentData()[1]->globalCell()[levelIdx];
        const auto it = oracle.find(refinedCart);
        BOOST_REQUIRE(it != oracle.end());
        BOOST_CHECK_CLOSE(element.geometry().volume(), it->second.first, 1e-10);
        for (int c = 0; c < 3; ++c) {
            BOOST_CHECK_SMALL(element.geometry().center()[c] - it->second.second[c], 1e-10);
        }
    }
    BOOST_REQUIRE_EQUAL(refinedCells, gridB.size(0));

    // Interior connectivity of the refined region: refined-refined leaf
    // face pairs (including refined fault connections) must equal the
    // oracle's interior face pairs.
    int refinedPairsTwice = 0;
    for (const auto& element : Dune::elements(gridA.leafGridView())) {
        if (!element.hasFather()) {
            continue;
        }
        for (const auto& intersection : Dune::intersections(gridA.leafGridView(), element)) {
            if (intersection.neighbor() && intersection.outside().hasFather()) {
                ++refinedPairsTwice;
            }
        }
    }
    BOOST_REQUIRE_EQUAL(refinedPairsTwice % 2, 0);
    BOOST_CHECK_EQUAL(refinedPairsTwice / 2, interiorFaces(gridB));

    // The refined fault on the leaf. The box holds the parent columns i = 1, 2, 3,
    // three children wide each, and the fault lies between the parent columns 1
    // and 2, so between the refined columns 2 and 3 of the box. On either side the
    // two parent layers, 2 thick, give 4 refined layers 1 thick, and the pillars
    // are vertical with the right side 0.6 deeper all along the fault. On each of
    // the 6 refined rows j, the left layer k > 0 then touches the right layers
    // k - 1 and k, and the left layer 0 the right layer 0 only: 7 faces per row.
    const auto refinedDims = refined.intDims();
    const auto refinedIjk = [&](const auto& element) {
        const int cart = gridA.currentData()[1]->globalCell()[element.getLevelElem().index()];
        return std::array<int,3>{ cart % refinedDims[0],
                                  (cart / refinedDims[0]) % refinedDims[1],
                                  cart / (refinedDims[0]*refinedDims[1]) };
    };
    int faultFaces = 0;
    // A refined cell left of the fault -> the layers of the cells right of it it touches.
    std::map<std::array<int,3>, std::set<int>> acrossFault;
    for (const auto& element : Dune::elements(gridA.leafGridView())) {
        if (!element.hasFather() || refinedIjk(element)[0] != 2) {
            continue;
        }
        for (const auto& intersection : Dune::intersections(gridA.leafGridView(), element)) {
            if (intersection.neighbor() && intersection.outside().hasFather()
                && refinedIjk(intersection.outside())[0] == 3) {
                ++faultFaces;
                const auto left = refinedIjk(element);
                const auto right = refinedIjk(intersection.outside());
                BOOST_CHECK_EQUAL(right[1], left[1]);
                acrossFault[left].insert(right[2]);
            }
        }
    }
    BOOST_CHECK_EQUAL(faultFaces, 6*7);
    // A few cells next to the fault, on the row j = 0.
    const auto checkAcross = [&acrossFault](const std::array<int,3>& left, const std::set<int>& layers) {
        const auto& touched = acrossFault[left];
        BOOST_CHECK_EQUAL_COLLECTIONS(touched.begin(), touched.end(), layers.begin(), layers.end());
    };
    checkAcross({2, 0, 0}, {0});
    checkAcross({2, 0, 1}, {0, 1});
    checkAcross({2, 0, 3}, {2, 3});
}

// processEclipseFormat orders a cell's corners differently on a left-handed
// grid; the leaf's children must still carry their own corners.
BOOST_AUTO_TEST_CASE(childCornersMatchOnBothHandednesses)
{
    for (const double ySign : {1.0, -1.0}) {
        auto parent = makeFaultedGrid({5, 3, 2}, 2, 0.6);
        for (std::size_t p = 0; p < parent.coord.size(); p += 3) {
            parent.coord[p + 1] *= ySign;
        }

        Dune::CpGrid gridA;
        auto rawParent = parent.raw();
        gridA.processEclipseFormat(rawParent, false);

        useConformingBuilder(gridA, parent);

        Opm::Refinement::BlockRefinement req;
        req.name = "LGR1";
        req.cellsPerDim = {3, 2, 2};
        req.startIJK = {1, 0, 0};
        req.endIJK = {4, 3, 2};
        gridA.addLgrsUpdateLeafView({req.cellsPerDim}, {req.startIJK}, {req.endIJK}, {req.name});

        const auto refined = Opm::Refinement::refineBlock(parent.dims, parent.coord.data(),
                                                          parent.zcorn.data(), nullptr, req);
        Dune::CpGrid gridB;
        const auto rawRefined = rawOf(refined);
        gridB.processEclipseFormat(rawRefined, false);
        std::map<int, std::array<double,3>> oracle;
        std::map<int, int> cellOfB; // refined Cartesian index -> cell of gridB
        for (const auto& element : Dune::elements(gridB.leafGridView())) {
            oracle[gridB.globalCell()[element.index()]] = gridB.getEclCentroid(element.index());
            cellOfB[gridB.globalCell()[element.index()]] = element.index();
        }

        // The centroid is the mean of the 8 corners: it catches a wrong corner,
        // not two corners swapped. So two children, one on each side of the fault,
        // are also compared corner by corner, in cellToPoint() order.
        const auto refinedDims = refined.intDims();
        const auto cartesian = [&refinedDims](int i, int j, int k) {
            return i + refinedDims[0]*(j + refinedDims[1]*k);
        };
        const std::set<int> cornerChecked = { cartesian(2, 0, 1), cartesian(3, 0, 1) };
        int cornerCheckedChildren = 0;

        for (const auto& element : Dune::elements(gridA.leafGridView())) {
            if (!element.hasFather()) {
                continue;
            }
            const int levelIdx = element.getLevelElem().index();
            const int refinedCart = gridA.currentData()[1]->globalCell()[levelIdx];
            const auto it = oracle.find(refinedCart);
            BOOST_REQUIRE(it != oracle.end());
            const auto centroid = gridA.getEclCentroid(element.index());
            for (int c = 0; c < 3; ++c) {
                BOOST_CHECK_SMALL(centroid[c] - it->second[c], 1e-10);
            }
            if (cornerChecked.count(refinedCart) > 0) {
                ++cornerCheckedChildren;
                const auto& cornersA = gridA.currentLeafData().cellToPoint(element.index());
                const auto& cornersB = gridB.currentLeafData().cellToPoint(cellOfB.at(refinedCart));
                for (int corner = 0; corner < 8; ++corner) {
                    const auto& a = gridA.vertexPosition(cornersA[corner]);
                    const auto& b = gridB.vertexPosition(cornersB[corner]);
                    for (int c = 0; c < 3; ++c) {
                        BOOST_CHECK_SMALL(a[c] - b[c], 1e-10);
                    }
                }
            }
        }
        BOOST_CHECK_EQUAL(cornerCheckedChildren, 2);
    }
}
