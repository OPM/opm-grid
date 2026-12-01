/*
  Copyright 2015 Dr. Blatt - HPC-Simulation-Software & Services.
  Copyright 2015 NTNU
  Copyright 2015 Statoil AS

  This file is part of The Open Porous Media project  (OPM).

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
#ifdef HAVE_CONFIG_H
#include <config.h>
#endif
#include <limits>


#if defined(HAVE_ZOLTAN) && defined(HAVE_MPI)
#include <opm/grid/utility/OpmWellType.hpp>

#include <opm/grid/common/ZoltanGraphFunctions.hpp>
#include <dune/common/parallel/indexset.hh>

namespace Dune
{
namespace cpgrid
{

void getNullVertexList(void* cpGridPointer, int numGlobalIdEntries,
                       int numLocalIdEntries, ZOLTAN_ID_PTR gids,
                       ZOLTAN_ID_PTR lids, int wgtDim,
                       float *objWgts, int *err)
{
    (void) cpGridPointer; (void) numGlobalIdEntries;
    (void) numLocalIdEntries; (void) gids; (void) lids; (void) objWgts;
    (void) wgtDim;
    // We do nothing as we pretend to not have any grid cells.
    *err = ZOLTAN_OK;
}

void getCpGridVertexList(void* cpGridPointer, int numGlobalIdEntries,
                         int numLocalIdEntries, ZOLTAN_ID_PTR gids,
                         ZOLTAN_ID_PTR lids, int wgtDim,
                         float *objWgts, int *err)
{
    (void) wgtDim; (void) objWgts;
    const Dune::CpGrid&  grid = *static_cast<const Dune::CpGrid*>(cpGridPointer);
    auto& globalIdSet         =  grid.globalIdSet();
    auto& localIdSet          =  grid.localIdSet();

    if ( numGlobalIdEntries != numLocalIdEntries || numGlobalIdEntries != 1 )
    {
        std::cerr<<"numGlobalIdEntries="<<numGlobalIdEntries<<" numLocalIdEntries="<<numLocalIdEntries<<" grid cells="
                 <<grid.numCells()<<std::endl;
        *err = ZOLTAN_FATAL;
        return;
    }
    int idx = 0;
    for (auto cell = grid.leafbegin<0>(), cellEnd = grid.leafend<0>();
         cell != cellEnd; ++cell)
    {
        gids[idx]   = globalIdSet.id(*cell);
        lids[idx++] = localIdSet.id(*cell);
    }
    *err = ZOLTAN_OK;
}

void getNullNumEdgesList(void *cpGridPointer, int sizeGID, int sizeLID,
                           int numCells,
                           ZOLTAN_ID_PTR globalID, ZOLTAN_ID_PTR localID,
                           int *numEdges, int *err)
{
    (void) sizeGID; (void) sizeLID; (void) numCells; (void) globalID;
    (void) localID; (void) numEdges; (void) cpGridPointer;
    // Pretend that there are no edges
    if (numCells!=0)
        *err = ZOLTAN_FATAL;
    else
        *err = ZOLTAN_OK;
}

int getNumberOfEdgesForSpecificCell(const Dune::CpGrid& grid, int localCellId) {
    // For the graph there is an edge only if the face has two neighbors.
    // Therefore we need to check each face
    int edges = 0;
    for ( int local_face = 0; local_face < grid.numCellFaces(localCellId); ++local_face )
    {
        const int face = grid.cellFace(localCellId, local_face);
        if ( grid.faceCell(face, 0) != -1 && grid.faceCell(face, 1) != -1 )
        {
            ++edges;
        }
    }
    return edges;
}

void getCpGridNumEdgesList(void *cpGridPointer, int sizeGID, int sizeLID,
                           int numCells,
                           ZOLTAN_ID_PTR globalID, ZOLTAN_ID_PTR localID,
                           int *numEdges, int *err)
{
    (void) globalID;
    const Dune::CpGrid&  grid = *static_cast<const Dune::CpGrid*>(cpGridPointer);
    if ( sizeGID != 1 || sizeLID != 1 || numCells != grid.numCells() )
    {
        *err = ZOLTAN_FATAL;
        return;
    }
    for( int i = 0; i < numCells;  i++ )
    {
        numEdges[i] = getNumberOfEdgesForSpecificCell(grid, localID[i]);
    }

    *err = ZOLTAN_OK;
}

int getNumberOfEdgesForSpecificCellForGridWithWells(const CombinedGridWellGraph& graph, int localCellId) {
    const Dune::CpGrid&  grid = graph.getGrid();
    // Initial set of faces is the ones of the well completions
    auto edges = graph.getWellsGraph()[localCellId];
    // For the graph there is an edge only if the face has two neighbors.
    // Therefore we need to check each face
    for ( int local_face = 0; local_face < grid.numCellFaces(localCellId); ++local_face )
    {
        const int face  = grid.cellFace(localCellId, local_face); //Get the index of the face of the cell with the local index local_face
        const int face0 = grid.faceCell(face, 0);
        const int face1 = grid.faceCell(face, 1);

        if ( face0 != -1 && face1 != -1 )
        {
            if ( face0 != localCellId )
                edges.insert(face0);
            else
                edges.insert(face1);
        }
    }
    return edges.size();
}

void getCpGridWellsNumEdgesList(void *graphPointer, int sizeGID, int sizeLID,
                           int numCells,
                           ZOLTAN_ID_PTR globalID, ZOLTAN_ID_PTR localID,
                           int *numEdges, int *err)
{
    (void) globalID;
    const CombinedGridWellGraph& graph =
        *static_cast<CombinedGridWellGraph*>(graphPointer);
    const Dune::CpGrid&  grid = graph.getGrid();
    if ( sizeGID != 1 || sizeLID != 1 || numCells != grid.numCells() )
    {
        *err = ZOLTAN_FATAL;
        return;
    }
    for( int i = 0; i < numCells;  i++ )
    {
        numEdges[i] = getNumberOfEdgesForSpecificCellForGridWithWells(graph, localID[i]);
    }
    *err = ZOLTAN_OK;
}

void getNullEdgeList(void *cpGridPointer, int sizeGID, int sizeLID,
                       int numCells, ZOLTAN_ID_PTR globalID, ZOLTAN_ID_PTR localID,
                       int *numEdges,
                       ZOLTAN_ID_PTR nborGID, int *nborProc,
                       int wgtDim, float *ewgts, int *err)
{
    (void) cpGridPointer; (void) sizeGID; (void) sizeLID; (void) numCells;
    (void) globalID; (void) localID; (void) numEdges; (void) nborGID;
    (void) nborProc; (void) wgtDim; (void) ewgts;
    *err = ZOLTAN_OK;
}

template <typename EdgeWeightType>
EdgeWeightType sumOfGridEdges(const Dune::CpGrid& grid,
                              const CombinedGridWellGraph& graph)
{
    double total = 0.0;
    for (int edge = 0; edge < grid.numFaces(); ++edge) {
        total += graph.edgeWeight(edge);
    }
    const double maxVal = static_cast<double>(std::numeric_limits<EdgeWeightType>::max());
    if (total > maxVal) {
        return std::numeric_limits<EdgeWeightType>::max();
    }
    return static_cast<EdgeWeightType>(total);
}

template<typename ID>
void fillNBORGIDForSpecificCellAndIncrementNeighborCounter(const Dune::CpGrid& grid, int localCellId, ID globalID, int& neighborCounter, ID& nborGID) {
    for ( int local_face = 0 ; local_face < grid.numCellFaces(localCellId); ++local_face )
    {
        const int face  = grid.cellFace(localCellId, local_face);
        int otherCell   = grid.faceCell(face, 0);
        if ( otherCell == localCellId || otherCell == -1 )
        {
            otherCell = grid.faceCell(face, 1);
            if ( otherCell == localCellId || otherCell == -1 )
                continue;
        }
        nborGID[neighborCounter++] = globalID[otherCell];
    }
}

void getCpGridEdgeList(void *cpGridPointer, int sizeGID, int sizeLID,
                       int numCells, ZOLTAN_ID_PTR globalID, ZOLTAN_ID_PTR localID,
                       int *numEdges,
                       ZOLTAN_ID_PTR nborGID, int *nborProc,
                       int wgtDim, float *ewgts, int *err)
{
    (void) wgtDim; (void) globalID; (void) numEdges; (void) ewgts;
    const Dune::CpGrid&  grid = *static_cast<const Dune::CpGrid*>(cpGridPointer);
    if ( sizeGID != 1 || sizeLID != 1 || numCells != grid.numCells() )
    {
        *err = ZOLTAN_FATAL;
        return;
    }
#ifndef NDEBUG
    int oldNeighborCounter = 0;
#endif
    int neighborCounter = 0;

    for( int cell = 0; cell < numCells;  cell++ )
    {
        fillNBORGIDForSpecificCellAndIncrementNeighborCounter(grid, localID[cell], globalID, neighborCounter, nborGID);
#ifndef NDEBUG
        assert(numEdges[cell] == neighborCounter - oldNeighborCounter);
        oldNeighborCounter = neighborCounter;
#endif
    }

    const int myrank = grid.comm().rank();

    for ( int i = 0; i < neighborCounter; ++i )
    {
        nborProc[i] = myrank;
    }
#if defined(DEBUG) && false // The index set will not be initialized here!
    // The above relies heavily on the grid not being distributed already.
    // Therefore we check here that all cells are owned by us.
    GlobalLookupIndexSet<Dune::CpGrid::ParallelIndexSet>
        globalIdxSet(grid.getCellIndexSet(),
                     grid.numCells());
    for ( int cell = 0; cell < numCells;  cell++ )
    {
        if ( globalIdxSet.pair(cell)->local().attribute() !=
             Dune::CpGrid::ParallelIndexSet::LocalIndex::Attribute::owner )
        {
            *err = ZOLTAN_FATAL;
        }
    }
#endif
}
template<typename ID, typename weightType>
void fillNBORGIDAndWeightsForSpecificCellAndIncrementNeighborCounterForGridWithWells(const CombinedGridWellGraph& graph, const int localCellId, ID globalID, int& neighborCounter, ID& nborGID, weightType *ewgts, const weightType& weWeight) {
    const Dune::CpGrid&  grid = graph.getGrid();
    // First the strong edges of the well completions.
    auto wellEdges = graph.getWellsGraph()[localCellId];
    for( auto edge : wellEdges)
    {
        nborGID[neighborCounter] = edge;
        ewgts[neighborCounter++] = weWeight;
    }

    // Now the ones of the grid that are not handled by the well completions
    for ( int local_face = 0 ; local_face < grid.numCellFaces(localCellId); ++local_face )
    {
        const int face  = grid.cellFace(localCellId, local_face);
        int otherCell   = grid.faceCell(face, 0);
        if ( otherCell == localCellId || otherCell == -1 )
        {
            otherCell = grid.faceCell(face, 1);
            if ( otherCell == localCellId || otherCell == -1 )
            {
                // no real face or already handled by well
                continue;
            }
            else
            {
                if ( wellEdges.find(otherCell) == wellEdges.end() )
                {
                    nborGID[neighborCounter] = globalID[otherCell];
                    ewgts[neighborCounter++] = graph.edgeWeight(face);
                }
                continue;
            }
        }
        if ( wellEdges.find(otherCell) == wellEdges.end() )
        {
            nborGID[neighborCounter] = globalID[otherCell];
            ewgts[neighborCounter++] = graph.edgeWeight(face);
        }
    }
}

void getCpGridWellsEdgeList(void *graphPointer, int sizeGID, int sizeLID,
                       int numCells, ZOLTAN_ID_PTR globalID, ZOLTAN_ID_PTR localID,
                       int *numEdges,
                       ZOLTAN_ID_PTR nborGID, int *nborProc,
                       int wgtDim, float *ewgts, int *err)
{
    (void) wgtDim; (void) globalID; (void) numEdges; (void) ewgts;
    assert(wgtDim==1);
    const CombinedGridWellGraph& graph =
        *static_cast<const CombinedGridWellGraph*>(graphPointer);
    const Dune::CpGrid&  grid = graph.getGrid();

    if ( sizeGID != 1 || sizeLID != 1 || numCells != grid.numCells() )
    {
        *err = ZOLTAN_FATAL;
        return;
    }
#ifndef NDEBUG
    int oldNeighborCounter = 0;
#endif
    int neighborCounter = 0;

    // well edge weight for partitioning, big enough that wells should not get split
    float weWeight = sumOfGridEdges<float>(grid, graph);

    for( int cell = 0; cell < numCells;  cell++ )
    {
        fillNBORGIDAndWeightsForSpecificCellAndIncrementNeighborCounterForGridWithWells(graph, localID[cell], globalID, neighborCounter, nborGID, ewgts, weWeight);
#ifndef NDEBUG
        assert(neighborCounter-oldNeighborCounter==numEdges[cell]);
        oldNeighborCounter = neighborCounter;
#endif
    }

    const int myrank = grid.comm().rank();

    for ( int i = 0; i < neighborCounter; ++i )
    {
        nborProc[i] = myrank;
    }
#if defined(DEBUG) && false // The index set will not be initialized here!
    // The above relies heavily on the grid not being distributed already.
    // Therefore we check here that all cells are owned by us.
    GlobalLookupIndexSet<Dune::CpGrid::ParallelIndexSet>
        globalIdxSet(grid.getCellIndexSet(),
                     grid.numCells());
    for ( int cell = 0; cell < numCells;  cell++ )
    {
        if ( globalIdxSet.pair(cell)->local().attribute() !=
             Dune::CpGrid::ParallelIndexSet::LocalIndex::Attribute::owner )
        {
            *err = ZOLTAN_FATAL;
        }
    }
#endif
}

CombinedGridWellGraph::CombinedGridWellGraph(const CpGrid& grid,
                                             const std::vector<OpmWellType> * wells,
                                             const std::unordered_map<std::string, std::set<int>>& possibleFutureConnections,
                                             const double* transmissibilities,
                                             bool pretendEmptyGrid,
                                             EdgeWeightMethod edgeWeightsMethod,
                                             int level)
    : grid_(grid), transmissibilities_(transmissibilities), edgeWeightsMethod_(edgeWeightsMethod)
{
    if ( pretendEmptyGrid )
    {
        // wellsGraph not needed
        return;
    }
    // The cells of the level grid, or of the leaf.
    const bool validLevel = (level > -1) && (level <= grid.maxLevel());
    const auto& globalCell = validLevel ? grid.currentData()[level]->globalCell() : grid.globalCell();
    const int numCells = grid.numCells(level);
    wellsGraph_.resize(numCells);
    const auto& cpgdim = grid.logicalCartesianSize();
    // create compressed lookup from cartesian.
    std::vector<int> cartesian_to_compressed(cpgdim[0]*cpgdim[1]*cpgdim[2], -1);

    for( int i=0; i < numCells; ++i )
    {
        cartesian_to_compressed[globalCell[i]] = i;
    }
    if (validLevel && (level == 0)) {
        // Level zero's well cells, with the connections in LGRs on their level-zero cells.
        well_indices_ = WellConnections(*wells, possibleFutureConnections, grid);
    } else {
        well_indices_.init(*wells, possibleFutureConnections, cpgdim, cartesian_to_compressed);
    }
    addCompletionSetToGraph();

    // The matrix cell and the fracture twin of a dual-continuum grid are connected like
    // the cells of a well, so that they are not separated.
    if (const std::size_t offset = grid.currentData().front()->continuumCartOffset(); offset > 0) {
        for (int i = 0; i < numCells; ++i) {
            const std::size_t cartesian = globalCell[i];
            if (cartesian < offset) {
                if (const int twin = cartesian_to_compressed[cartesian + offset]; twin >= 0) {
                    wellsGraph_[i].insert(twin);
                    wellsGraph_[twin].insert(i);
                }
            }
        }
    }
    std::vector<int>().swap(cartesian_to_compressed); // free memory.

    if (edgeWeightsMethod == logTransEdgeWgt)
        findMaxMinTrans();
}

void setCpGridZoltanGraphFunctions(Zoltan_Struct *zz, const Dune::CpGrid& grid,
                                   bool pretendNull)
{
    Dune::CpGrid *gridPointer = const_cast<Dune::CpGrid*>(&grid);
    if ( pretendNull )
    {
        Zoltan_Set_Num_Obj_Fn(zz, getNullNumCells, gridPointer);
        Zoltan_Set_Obj_List_Fn(zz, getNullVertexList, gridPointer);
        Zoltan_Set_Num_Edges_Multi_Fn(zz, getNullNumEdgesList, gridPointer);
        Zoltan_Set_Edge_List_Multi_Fn(zz, getNullEdgeList, gridPointer);
    }
    else
    {
        Zoltan_Set_Num_Obj_Fn(zz, getCpGridNumCells, gridPointer);
        Zoltan_Set_Obj_List_Fn(zz, getCpGridVertexList, gridPointer);
        Zoltan_Set_Num_Edges_Multi_Fn(zz, getCpGridNumEdgesList, gridPointer);
        Zoltan_Set_Edge_List_Multi_Fn(zz, getCpGridEdgeList, gridPointer);
    }
}

void setCpGridZoltanGraphFunctions(Zoltan_Struct *zz,
                                   const CombinedGridWellGraph& graph,
                                   bool pretendNull)
{
    Dune::CpGrid *gridPointer = const_cast<Dune::CpGrid*>(&graph.getGrid());
    if ( pretendNull )
    {
        Zoltan_Set_Num_Obj_Fn(zz, getNullNumCells, gridPointer);
        Zoltan_Set_Obj_List_Fn(zz, getNullVertexList, gridPointer);
        Zoltan_Set_Num_Edges_Multi_Fn(zz, getNullNumEdgesList, gridPointer);
        Zoltan_Set_Edge_List_Multi_Fn(zz, getNullEdgeList, gridPointer);
    }
    else
    {
        CombinedGridWellGraph* graphPointer = const_cast<CombinedGridWellGraph*>(&graph);
        Zoltan_Set_Num_Obj_Fn(zz, getCpGridNumCells, gridPointer);
        Zoltan_Set_Obj_List_Fn(zz, getCpGridVertexList, gridPointer);
        Zoltan_Set_Num_Edges_Multi_Fn(zz, getCpGridWellsNumEdgesList, graphPointer);
        Zoltan_Set_Edge_List_Multi_Fn(zz, getCpGridWellsEdgeList, graphPointer);
    }
}
// Explicit template instantiation for METIS
#if HAVE_METIS
template
void fillNBORGIDForSpecificCellAndIncrementNeighborCounter(const Dune::CpGrid&, int, int*, int&, int*& nborGID);
template
void fillNBORGIDAndWeightsForSpecificCellAndIncrementNeighborCounterForGridWithWells(const CombinedGridWellGraph&, const int, int*, int&, int*&, int*, const int&);
template
int sumOfGridEdges(const Dune::CpGrid& grid, const CombinedGridWellGraph& graph);

template
void fillNBORGIDForSpecificCellAndIncrementNeighborCounter(Dune::CpGrid const&, int, long*, int&, long*&);
template
void fillNBORGIDAndWeightsForSpecificCellAndIncrementNeighborCounterForGridWithWells(Dune::cpgrid::CombinedGridWellGraph const&, int, long*, int&, long*&, long*, const long&);
template
long sumOfGridEdges(const Dune::CpGrid& grid, const CombinedGridWellGraph& graph);

#endif


} // end namespace cpgrid
} // end namespace Dune
#endif // defined(HAVE_ZOLTAN) && defined(HAVE_MPI)
