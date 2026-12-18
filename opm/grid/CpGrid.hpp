//===========================================================================
//
// File: CpGrid.hpp
//
// Created: Fri May 29 20:26:36 2009
//
// Author(s): Atgeirr F Rasmussen <atgeirr@sintef.no>
//            B�rd Skaflestad     <bard.skaflestad@sintef.no>
//            Antonella Ritorto   <antonella.ritorto@opm-op.com>
//
// $Date$
//
// $Revision$
//
//===========================================================================

/*
  Copyright 2009, 2010 SINTEF ICT, Applied Mathematics.
  Copyright 2009, 2010, 2014, 2022-2023 Equinor ASA.
  Copyright 2014, 2015 Dr. Blatt - HPC-Simulartion-Software & Services
  Copyright 2015       NTNU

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

#ifndef OPM_CPGRID_HEADER
#define OPM_CPGRID_HEADER

// Warning suppression for Dune includes.
#include <opm/grid/utility/platform_dependent/disable_warnings.h>

#include <dune/grid/common/grid.hh>

#include <opm/grid/utility/platform_dependent/reenable_warnings.h>

#include <opm/grid/common/GridEnums.hpp>

#include <opm/grid/cpgrid/CpGridDataTraits.hpp>
#include <opm/grid/cpgrid/DefaultGeometryPolicy.hpp>
#include <opm/grid/cpgrid/OrientedEntityTable.hpp>
#include <opm/grid/cpgrid/refinement/RefinementBuilder.hpp>

#include <opm/grid/cpgpreprocess/preprocess.h>

#include <opm/grid/utility/OpmWellType.hpp>

#include <array>
#include <cstdint>
#include <set>
#include <utility>
#include <vector>

namespace Opm
{
struct NNCdata;
class EclipseGrid;
class EclipseState;
}

namespace Dune
{
    class CpGrid;

    namespace cpgrid
    {
    class CpGridData;
    template <int> class Entity;
    template<int,int> class Geometry;
    class HierarchicIterator;
    class IntersectionIterator;
    template<int, PartitionIteratorType> class Iterator;
    class LevelGlobalIdSet;
    class GlobalIdSet;
    class Intersection;
    class IntersectionIterator;
    class IndexSet;
    class IdSet;

    }
}

namespace Dune
{

    ////////////////////////////////////////////////////////////////////////
    //
    //   CpGridTraits
    //
    ////////////////////////////////////////////////////////////////////////

    struct CpGridTraits
    {
        /// \brief The type that implements the grid.
        typedef CpGrid Grid;

        /// \brief The type of the intersection at the leafs of the grid.
        typedef cpgrid::Intersection LeafIntersection;
        /// \brief The type of the intersection at the levels of the grid.
        typedef cpgrid::Intersection LevelIntersection;
        /// \brief The type of the intersection iterator at the leafs of the grid.
        typedef cpgrid::IntersectionIterator LeafIntersectionIterator;
        /// \brief The type of the intersection iterator at the levels of the grid.
        typedef cpgrid::IntersectionIterator LevelIntersectionIterator;

        /// \brief The type of the  hierarchic iterator.
        typedef cpgrid::HierarchicIterator HierarchicIterator;

        /// \brief Traits associated with a specific codim.
        /// \tparam cd The codimension.
        template <int cd>
        struct Codim
        {
            /// \brief The type of the geometry associated with the entity.
            /// IMPORTANT: Codim<codim>::Geometry == Geometry<dim-codim,dimw>
             typedef cpgrid::Geometry<3-cd, 3> Geometry;
            //typedef Dune::Geometry<3-cd, 3, CpGrid, cpgrid::Geometry> Geometry;
            /// \brief The type of the local geometry associated with the entity.
             typedef cpgrid::Geometry<3-cd, 3> LocalGeometry;
            //typedef Dune::Geometry<3-cd, 3, CpGrid, cpgrid::Geometry> LocalGeometry;
            /// \brief The type of the entity.
            typedef cpgrid::Entity<cd> Entity;

            /// \brief The type of the iterator over all level entities of this codim.
            typedef cpgrid::Iterator<cd, All_Partition> LevelIterator;

            /// \brief The type of the iterator over all leaf entities of this codim.
            typedef cpgrid::Iterator<cd, All_Partition> LeafIterator;

            /// \brief The type of the entity pointer for entities of this codim.
            typedef cpgrid::Entity<cd> EntitySeed;

            /// \brief Traits associated with a specific grid partition type.
            /// \tparam pitype The type of the grid partition.
            template <PartitionIteratorType pitype>
            struct Partition
            {
                /// \brief The type of the iterator over the level entities of this codim on this partition.
                typedef cpgrid::Iterator<cd, pitype> LevelIterator;
                /// \brief The type of the iterator over the leaf entities of this codim on this partition.
                typedef cpgrid::Iterator<cd, pitype> LeafIterator;
            };
        };

        /// \brief Traits associated with a specific grid partition type.
        /// \tparam pitype The type of the grid partition.
        template <PartitionIteratorType pitype>
        struct Partition
        {
            /// \brief The type of the level grid view associated with this partition type.
            typedef Dune::GridView<DefaultLevelGridViewTraits<CpGrid> > LevelGridView;
            /// \brief The type of the leaf grid view associated with this partition type.
            typedef Dune::GridView<DefaultLeafGridViewTraits<CpGrid> > LeafGridView;

        };

        /// \brief The type of the level grid view associated with this partition type.
        typedef Dune::GridView<DefaultLevelGridViewTraits<CpGrid>> LevelGridView;
        /// \brief The type of the leaf grid view associated with this partition type.
        typedef Dune::GridView<DefaultLeafGridViewTraits<CpGrid>> LeafGridView;

        /// \brief The type of the level index set.
        typedef cpgrid::IndexSet LevelIndexSet;
        /// \brief The type of the leaf index set.
        typedef cpgrid::IndexSet LeafIndexSet;
        /// \brief The type of the global id set.
        typedef cpgrid::GlobalIdSet GlobalIdSet;
        /// \brief The type of the local id set.
        typedef GlobalIdSet LocalIdSet;

        /// \brief The type of the collective communication.
        using Communication = cpgrid::CpGridDataTraits::Communication;
        using CollectiveCommunication = cpgrid::CpGridDataTraits::CollectiveCommunication;
    };

    ////////////////////////////////////////////////////////////////////////
    //
    //   CpGridFamily
    //
    ////////////////////////////////////////////////////////////////////////

    struct CpGridFamily
    {
        typedef CpGridTraits Traits;
    };

    ////////////////////////////////////////////////////////////////////////
    //
    //   CpGrid
    //
    ////////////////////////////////////////////////////////////////////////

    /// \brief [<em> provides \ref Dune::Grid </em>]
    class CpGrid
        : public GridDefaultImplementation<3, 3, double, CpGridFamily>
    {
        friend class cpgrid::CpGridData;
        friend class cpgrid::Entity<0>;
        friend class cpgrid::Entity<1>;
        friend class cpgrid::Entity<2>;
        friend class cpgrid::Entity<3>;
        template<int dim>
        friend cpgrid::Entity<dim> createEntity(const CpGrid&,int,bool);

    public:

        // --- Typedefs ---


        /// Family typedef, why is this not defined by Grid<>?
        typedef CpGridFamily GridFamily;


        // --- Methods ---


        /// Default constructor
        CpGrid();

        explicit CpGrid(MPIHelper::MPICommunicator comm);

        /// Read the Eclipse grid format ('grdecl').
        ///
        /// \return Vector of global indices to the cells which have been
        /// removed in the grid processing due to small pore volume.
        /// Function only returns indices on rank 0, the vector is empty on
        /// other ranks.
        ///
        /// \param[in] ecl_grid the high-level object from opm-common which
        /// represents the simulation's grid.  In a parallel run this may be
        /// a nullptr on all ranks but rank zero.
        ///
        /// \param[in,out] ecl_state Object from opm-common that provides
        /// information regarding to pore volume, NNC, aquifer information.
        /// NNC and aquifer connection information will also be updated
        /// during the function call when available and necessary.
        ///
        /// \param[in] periodic_extension Whether or not to process the
        /// resulting grid in order to have intersections/faces along i and
        /// j boundaries match those on the other side. That is, i- faces
        /// will match i+ faces etc.
        ///
        /// \param[in] turn_normals Whether or not to turn all normals.
        /// This is intended for handling inputs with wrong orientations.
        ///
        /// \param[in] clip_z Whether or not to clip the result grid in
        /// order to have planar top and bottom surfaces.
        ///
        /// \param[in] pinchActive Whether or not to force specific pinch
        /// behaviour.  If set, a face will connect two vertical cells, that
        /// are topological connected, even if there are cells with zero
        /// volume between them. If false these cells will not be connected
        /// despite their faces coinciding.
        ///
        /// \param[in] edge_conformal Whether or not to construct an
        /// edge-conformal grid.  Typically useful in geo-mechanical
        /// applications.
        ///
        /// If \p ecl_grid is a dual-continuum grid (DUALPORO/DUALPERM) the
        /// result is one grid per continuum, joined with appendDisjointGrid(): the
        /// matrix cells first, then the fracture cells, which have the
        /// geometry of their matrix twins, and the explicit NNCs of \p ecl_state
        /// are added to the grid, including the matrix-fracture couplings.
        /// \param[in] merge_tolerance Edge-conformal only: cells thinner than
        /// this on average are merged away like pinched cells, and pillar
        /// points closer than this become one node. The PINCH threshold is
        /// used when it is larger.
        std::vector<std::size_t>
        processEclipseFormat(const Opm::EclipseGrid* ecl_grid,
                             Opm::EclipseState* ecl_state,
                             bool periodic_extension,
                             bool turn_normals,
                             bool clip_z,
                             bool pinchActive,
                             bool edge_conformal,
                             double merge_tolerance = 0.0);

        /// Read the Eclipse grid format ('grdecl').
        ///
        /// Pinch behaviour is determind from the parameter ecl_grid. If
        /// ecl_grid is a nullptr or PINCH was specified for the grid, then
        /// a face will connect two vertical cells, that are topological
        /// connected, even if there are cells with zero volume between
        /// them, Otherwise these cells will not be connected despite their
        /// faces coinciding.
        ///
        /// \return Vector of global indices to the cells which have been
        /// removed in the grid processing due to small pore volume.
        /// Function only returns indices on rank 0, the vector is empty on
        /// other ranks.
        ///
        /// \param[in] ecl_grid Object from opm-common which represents the
        /// simulation's grid.  In a parallel run this may be a nullptr on
        /// all ranks other than rank zero.
        ///
        /// \param[in,out] ecl_state Object from opm-common which provides
        /// information regarding to pore volume, NNC, and aquifers.  NNC
        /// and aquifer connection information will be updated during the
        /// function call when necessary provided \p ecl_state is available.
        ///
        /// \param[in] periodic_extension Whether or not to process the
        /// resulting grid in order to have intersections/faces along i and
        /// j boundaries match those on the other side. That is, i- faces
        /// will match i+ faces etc.
        ///
        /// \param[in] turn_normals Whether or not to turn all normals.
        /// This is intended for handling inputs with wrong orientations.
        ///
        /// \param[in] clip_z Whether or not to clip the result grid in
        /// order to have planar top and bottom surfaces.
        ///
        /// \param[in] edge_conformal Whether or not to construct an
        /// edge-conformal grid.  Typically useful in geo-mechanical
        /// applications.
        ///
        /// \param[in] merge_tolerance Edge-conformal only: cells thinner than
        /// this on average are merged away like pinched cells, and pillar
        /// points closer than this become one node. The PINCH threshold is
        /// used when it is larger.
        std::vector<std::size_t>
        processEclipseFormat(const Opm::EclipseGrid* ecl_grid,
                             Opm::EclipseState* ecl_state,
                             bool periodic_extension,
                             bool turn_normals = false,
                             bool clip_z = false,
                             bool edge_conformal = false,
                             double merge_tolerance = 0.0);

        /// Read the Eclipse grid format ('grdecl').
        ///
        /// \param[in] input_data the data in grdecl format, declared in
        /// preprocess.h.
        ///
        /// \param[in] remove_ij_boundary if true, will remove (i, j)
        /// boundaries. Used internally.
        ///
        /// \param[in] turn_normals if true, all normals will be turned. This is
        /// intended for handling inputs with wrong orientations.
        ///
        /// \param[in] edge_conformal Whether or not to construct an
        /// edge-conformal grid.  Typically useful in geo-mechanical
        /// applications.
        void processEclipseFormat(const grdecl& input_data,
                                  bool remove_ij_boundary,
                                  bool turn_normals = false,
                                  bool edge_conformal = false);

        /// Process grdecl input with the given pinch-out connections, as a deck run makes them.
        /// As in a deck run, an edge-conformal grid is processed with pinch handling on, and the
        /// numerical aquifer cells (Cartesian indices) are kept even with zero thickness.
        void processEclipseFormat(const grdecl& input_data,
                                  const std::set<std::pair<int,int>>& pinchNnc,
                                  bool pinchActive,
                                  bool edge_conformal,
                                  const std::vector<int>& numericalAquiferCells = {});

        //@}

        /// \name Combining grids.
        //@{
        /// Stack another grid on top of this one in the k direction, as a
        /// disjoint union. NX and NY of the two grids must be equal.
        ///
        /// Intended for continuum models where a second set of cells
        /// is needed on top of the first one, for instance the fracture
        /// continuum of a dual-porosity model. Each of the two grids is an
        /// ordinary corner-point grid, built from its own corners (pillars)
        /// and its own set of active cells.
        ///
        /// The cells of \p other are numbered after those of this grid, and
        /// its faces and vertices likewise. No face connects the two parts,
        /// so any coupling between them must be added by the caller, for
        /// instance as non-neighbour connections. The topology is a plain
        /// disjoint union, but the logical Cartesian grid is not general: it is
        /// stacked in the k direction, and another kind of extension would need
        /// its own Cartesian mapping. Cell (i,j,k) of \p other has the
        /// Cartesian index of cell (i,j,k+NZ) of the combined grid, where NZ
        /// is the logical NZ of this grid before the call, independent of
        /// which cells are active. Consequently, with two grids of equal
        /// logical size N, cell g of the first and cell g+N of the second
        /// grid are the same logical cell of the two continua.
        ///
        /// Both grids must be the global grids, hence call this before load
        /// balancing, and must not have local grid refinement. In a parallel
        /// run only the process that holds the global grid calls this. They must have the same
        /// logical NX and NY. On failure the grid is unchanged and an
        /// exception is thrown.
        ///
        /// \param[in] other Grid to append. It is not modified.
        void appendDisjointGrid(const CpGrid& other);

        /// Add non-neighbouring connections (NNCs) between cells.
        ///
        /// A face is added for each connection, as for the explicit NNCs
        /// of a grid processed from the Eclipse format, so that the
        /// connection is part of the grid topology: it is an intersection
        /// between the cells with intersection index -1, and it counts in
        /// numFaces(). Use it for connections that cannot be known when the
        /// grids are processed, such as between the two parts of an extended
        /// grid.
        ///
        /// Connections between cells that are not both active are skipped,
        /// as are duplicates and connections between cells that already share
        /// a face.
        ///
        /// The grid must be the global grid, before load balancing, without
        /// local grid refinement. The face
        /// numbers of the existing faces increase by the number of added faces.
        ///
        /// \param[in] nnc Pairs of Cartesian indices of the logical grid, as
        /// globalCell() returns them. An index outside the logical grid is an
        /// error, an inactive cell is skipped.
        void addNnc(const std::vector<std::pair<int, int>>& nnc);
        //@}

        /// \name Cartesian grid extensions.
        ///
        /// A cornerpoint grid can be seen as a degenerated and distorted cartesian
        /// grid. Therefore it provides mappings from cells to the underlying cartesian
        /// index.
        //@{
        /// Create a cartesian grid.
        /// \param dims the number of cells in each cartesian direction.
        /// \param cellsize the size of each cell in each dimension.
        /// \param shift The origin of the grid, i.e. the corner of the cell with index (0,0,0) where
        ///              the left, bottom, and top face of that cell intersect, is at the coordinate
        ///              origin per default. This parameter shifts that corner to lie at
        ///              (shift[0]*cellsize[0], ..., shift[2]*cellsize[2]).
        void createCartesian(const std::array<int, 3>& dims,
                             const std::array<double, 3>& cellsize,
                             const std::array<int, 3>& shift = {0,0,0});

        /// The logical cartesian size of the global grid.
        /// This function is not part of the Dune grid interface,
        /// and should be used with caution.
        const std::array<int, 3>& logicalCartesianSize() const;

        /// Retrieve mapping from internal ("compressed") active grid
        /// cells to external ("uncompressed") cells.  Specifically,
        /// @code globalCell()[i] @endcode is the linearized Cartesian
        /// index of grid cell @code i @endcode.  This method should
        /// only be used by classes which really need it, such as
        /// those dealing with permeability fields from the input deck
        /// from whence the current CpGrid was constructed.
        const std::vector<int>& globalCell() const;

        /// @brief Returns either data_ or distributed_data_(if non empty).
        const std::vector<std::shared_ptr<Dune::cpgrid::CpGridData>>& currentData() const;

        /// @brief Returns either data_ or distributed_data_(if non empty).
        std::vector<std::shared_ptr<Dune::cpgrid::CpGridData>>& currentData();

        /// @brief Returns current view data (the leaf grid)
        const Dune::cpgrid::CpGridData& currentLeafData() const;

        /// @brief Returns current view data (the leaf grid)
        Dune::cpgrid::CpGridData& currentLeafData();

        /// @brief
        ///    Extract Cartesian index triplet (i,j,k) of an active cell.
        ///
        /// @param [in] c
        ///    Active cell index.
        ///
        /// @param [out] ijk  Cartesian index triplet
        void getIJK(const int c, std::array<int,3>& ijk) const;
        //@}

        /// Is the grid currently using unique boundary ids?
        /// \return true if each boundary intersection has a unique id
        ///         false if we use the (default) 1-6 ids for i- i+ j- j+ k- k+ boundaries.
        bool uniqueBoundaryIds() const;

        /// Set whether we want to have unique boundary ids.
        /// \param uids if true, each boundary intersection will have a unique boundary id.
        void setUniqueBoundaryIds(bool uids);


        // --- Dune interface below ---

        /// \name The DUNE grid interface implementation
        // \@{
        /// \brief Get the grid name.
        ///
        /// It's the same as the class name.
        /// What did you expect, something funny?
        std::string name() const;

        /// Return maximum level defined in this grid. Levels are 0 and 1,  maxlevel = 1 (not counting leafview), 0 = the coarsest level.
        int maxLevel() const;

        /// Iterator to first entity of given codim on level
        template<int codim>
        typename Traits::template Codim<codim>::LevelIterator lbegin (int level) const;
        /// one past the end on this level
        template<int codim>
        typename Traits::template Codim<codim>::LevelIterator lend (int level) const;

        /// Iterator to first entity of given codim on level and PartitionIteratorType
        template<int codim, PartitionIteratorType PiType>
        typename Traits::template Codim<codim>::template Partition<PiType>::LevelIterator lbegin (int level) const;
        /// one past the end on this level
        template<int codim, PartitionIteratorType PiType>
        typename Traits::template Codim<codim>::template Partition<PiType>::LevelIterator lend (int level) const;

        /// Iterator to first leaf entity of given codim
        template<int codim>
        typename Traits::template Codim<codim>::LeafIterator leafbegin() const;
        /// one past the end of the sequence of leaf entities
        template<int codim>
        typename Traits::template Codim<codim>::LeafIterator leafend() const;

        /// Iterator to first leaf entity of given codim and PartitionIteratorType
        template<int codim, PartitionIteratorType PiType>
        typename Traits::template Codim<codim>::template Partition<PiType>::LeafIterator leafbegin() const;
        /// one past the end of the sequence of leaf entities
        template<int codim, PartitionIteratorType PiType>
        typename Traits::template Codim<codim>::template Partition<PiType>::LeafIterator leafend() const;

        /// \brief Number of grid entities per level and codim
        int size (int level, int codim) const;

        /// number of leaf entities per codim in this process
        int size (int codim) const;

        /// number of entities per level and geometry type in this process
        int size (int level, GeometryType type) const;

        /// number of leaf entities per geometry type in this process
        int size (GeometryType type) const;

        /// \brief Access to the GlobalIdSet
        const Traits::GlobalIdSet& globalIdSet() const;

        /// \brief Access to the LocalIdSet
        const Traits::LocalIdSet& localIdSet() const;

        /// \brief Access to the LevelIndexSets
        const Traits::LevelIndexSet& levelIndexSet(int level) const;

        /// \brief Access to the LeafIndexSet
        const Traits::LeafIndexSet& leafIndexSet() const;

        /// \brief  Refine the grid refCount times using the default refinement rule.
        ///         This behaves like marking all elements for refinement and then calling preAdapt, adapt and postAdapt.
        ///         The state after globalRefine is comparable to the state after postAdapt.
        /// @param [in] refCount Refinement level
        /// @param [in] throwOnFailure If true, the function will throw an exception if the marking of any entity is invalid.
        void globalRefine (int refCount, bool throwOnFailure = false);

        const std::vector<Dune::GeometryType>& geomTypes(const int) const;

        /// given an EntitySeed (or EntityPointer) return an entity object
        template <int codim>
        cpgrid::Entity<codim> entity(const cpgrid::Entity<codim>& seed) const;

        /// @brief Create a grid out of a coarse one and (at most) 2 refinements(LGRs) of selected block-shaped disjoint patches
        ///        of cells from that coarse grid.
        ///
        /// Level0 refers to the coarse grid, assumed to be this-> data_[0]. Level1 and level2 refer to the LGRs (stored in this->data_[1]
        /// data_[2]). LeafView (stored in this-> data_[3]) is built with the level0-entities which weren't involded in the
        /// refinenment, together with the new born entities created in level1 and level2.
        /// Old-corners and old-faces (from coarse grid) lying on the boundary of the patches, get replaced by new-born-equivalent corners
        /// and new-born-faces.
        ///
        /// @param [in] cells_per_dim_vec         Vector of Number of (refined) cells in each direction that each
        ///                                       parent cell should be refined to.
        /// @param [in] startIJK_vec              Vector of Cartesian triplet indices where each patch starts.
        /// @param [in] endIJK_vec                Vector of Cartesian triplet indices where each patch ends.
        ///                                       Last cell part of each patch(lgr) will be
        ///                                       {endIJK_vec[<patch-number>][0]-1, ..., endIJK_vec[<patch-number>][2]-1}.
        /// @param [in] lgr_name_vec              Names (std::string) for the LGRs/levels.
        /// @param [in] lgr_parent_grid_name_vec  Names (std::string) for the LGRs/levels parent grids.
        ///                                       A parent grid may have more than one child LGR.
        void addLgrsUpdateLeafView(const std::vector<std::array<int,3>>& cells_per_dim_vec,
                                   const std::vector<std::array<int,3>>& startIJK_vec,
                                   const std::vector<std::array<int,3>>& endIJK_vec,
                                   const std::vector<std::string>& lgr_name_vec,
                                   const std::vector<std::string>& lgr_parent_grid_name_vec = std::vector<std::string>{});

        /// @brief The same refinement given as block requests. Under the Conforming backend a
        ///        request may also be graded or carry a block MINPV.
        void addLgrsUpdateLeafView(const std::vector<Opm::Refinement::BlockRefinement>& requests);

        /// @brief Choose the refinement algorithm; only before the grid is refined.
        void setLgrBackend(Opm::Refinement::Backend backend);

        Opm::Refinement::Backend lgrBackend() const
        {
            return lgr_backend_;
        }

        /// True once the grid has been scattered by loadBalance().
        bool isDistributed() const
        {
            return !distributed_data_.empty();
        }

        /// True when the current view is the distributed one: the grid has been scattered
        /// by loadBalance() and not switched to its global view.
        bool currentViewIsDistributed() const
        {
            return current_data_ == &distributed_data_;
        }

        /// True if the current leaf knows each cell's place in its parent cell: on a refined
        /// grid, on either backend, and on the leaf a Conforming grid refined before load
        /// balancing is distributed as, where maxLevel() is 0. On a distributed grid it is
        /// true on every rank, also on one whose cells are all coarse. It is false on a grid
        /// without refinement, and, on a grid that is not distributed, on the ranks that hold
        /// none of its cells. With maxLevel() == 0 it tells that distributed leaf apart.
        bool leafHasParentCellIndices() const;

        /// @brief The builder the Conforming backend refines with.
        void setRefinementBuilder(std::shared_ptr<Opm::Refinement::Builder> builder);

        /// @brief Global refine the grid with different refinement factors in each direction.
        ///
        ///        Related to AUTOREF keyword. Each refinement factor must be odd and positive.
        ///        The restriction on odd factors might be related to placing the wells in the central
        ///        refined cell, or row of cells, depending on the well direction.
        /// @param [in] nxnynz      Refinement factors in x-, y-, and z-direction.
        void autoRefine(const std::array<int,3>& nxnynz);

        // @brief TO BE DONE
        const std::map<std::string,int>& getLgrNameToLevel() const;

        // @breif Compute center of an entity/element/cell in the Eclipse way:
        //        - Average of the 4 corners of the bottom face.
        //        - Average of the 4 corners of the top face.
        //        Return average of the previous computations.
        // @param [in]   int   Index of a cell.
        // @return            'eclipse centroid'
        std::array<double,3> getEclCentroid(const int& idx) const;

        // @breif Compute center of an entity/element/cell in the Eclipse way:
        //        - Average of the 4 corners of the bottom face.
        //        - Average of the 4 corners of the top face.
        //        Return average of the previous computations.
        // @param [in]   Entity<0>   Entity
        // @return                   'eclipse centroid'
        std::array<double,3> getEclCentroid(const cpgrid::Entity<0>& elem) const;

        /// @brief Returns the coarse-level-zero ("parent/origin") intersection of a
        ///        refined intersection (face) in the leaf grid view.
        ///
        ///        The refined intersection in the leaf represents the interface between:
        ///        - a coarse cell (equivalent to its level-0 origin), and
        ///        - a refined cell from a local grid refinement (LGR).
        ///        It may belong to either the coarse or refined cell.
        ///
        ///        Used in Transmissibility_impl.hpp.
        Dune::cpgrid::Intersection getParentIntersectionFromLgrBoundaryFace(const Dune::cpgrid::Intersection& intersection) const;

        /// --------------- Adaptivity (begin) ---------------
        /// @brief Mark entity for refinement (or coarsening).
        ///
        /// Refinement on CpGrid is partially supported for Cartesian grids, with the keyword CARFIN.
        /// Nested refinement is not supported yet, so the so-called "host grid" is defined by default
        /// equal to the GLOBAL Grid (level zero). Therefore, we mark elements (from the GLOBAL grid)
        /// for refinement.
        /// This only works for entities of codim 0.
        /// In distributed grids, element markings are synchronized across processes.
        /// If an element is marked by one process, all other processes that share that element
        /// will also receive and apply the same mark.
        ///
        /// @param [in] refCount   To mark the element for
        ///                        - refinement, refCount == 1
        ///                        - doing nothing, refCount == 0
        ///                        - coarsening, refCount == -1 (not applicable yet)
        /// @param [in] element    Entity<0>. Currently, an element from the GLOBAL grid (level zero).
        /// @param [in] throwOnFailure If true, the function will throw an exception if the marking is invalid.
        /// @return true, if marking was succesfull.
        ///         false, if marking was not possible.
        bool mark(int refCount, const cpgrid::Entity<0>& element, bool throwOnFailure = false);

        /// @brief Return refinement mark for entity.
        ///
        /// @return refinement mark (1,0,-1)  Currently, only 1 (refinement), or 0 (doing nothing).
        int getMark(const cpgrid::Entity<0>& element) const;

        /// @brief Set mightVanish flags for elements that will be refined in the next adapt() call
        ///        Need to be called after elements have been marked for refinement.
        bool preAdapt();

        /// @brief Triggers the grid refinement process.
        ///        Returns true if the grid has changed, false otherwise.
        bool adapt();

        /// @brief Triggers the grid refinement process, allowing to select diffrent refined level grids.
        ///
        /// @param [in] throwOnFailure       If true, throws an error when elements are marked for refinement but not
        ///                                  actually refined during addLgrsUpdateLeafView() or autoRefine().
        ///                                  This can occur, for example, for aquifer cells and connections, which
        ///                                  may be marked ("1"). For globalRefine() and adapt(), this
        ///                                  should be false, and such elements are ignored.
        /// @param [in] cells_per_dim_vec    For each set of marked elements for refinement, that will belong to a same
        ///                                  refined level grid, number of (refined) cells in each direction that each
        ///                                  parent cell should be refined to.
        /// @param [in] assignRefinedLevel   Vector with size equal to total amount of cells of the starting grid where
        ///                                  the marked elements belong. In each entry, the refined level grid where the
        ///                                  refined entities of the (parent) marked element should belong is stored.
        /// @param [in] lgr_name_vec         Each refined level grid name, e.g. {"LGR1", "LGR2"}.
        /// @param [in] startIJK_vec         Default empty vector. When isCARFIN, the starting ijk Cartesian index of each
        ///                                  block of cells to be refined.
        /// @param [in] endIJK_vec           Default empty vector. When isCARFIN, the final ijk Cartesian index of each
        ///                                  block of cells to be refined.
        bool refineAndUpdateGrid(bool throwOnFailure,
                                 const std::vector<std::array<int,3>>& cells_per_dim_vec,
                                 const std::vector<int>& assignRefinedLevel,
                                 const std::vector<std::string>& lgr_name_vec,
                                 const std::vector<std::array<int,3>>& startIJK_vec = std::vector<std::array<int,3>>{},
                                 const std::vector<std::array<int,3>>& endIJK_vec = std::vector<std::array<int,3>>{});

        /// @brief Clean up refinement markers - set every element to the mark 0 which represents 'doing nothing'
        void postAdapt();
        /// --------------- Adaptivity (end) ---------------

    private:
        /// Process a dual-continuum EclipseGrid into one grid per continuum,
        /// joined with appendDisjointGrid().
        std::vector<std::size_t>
        processDualContinuumEclipseFormat(const Opm::EclipseGrid& ecl_grid,
                                          Opm::EclipseState* ecl_state,
                                          bool periodic_extension,
                                          bool turn_normals,
                                          bool clip_z,
                                          bool pinchActive,
                                          bool edge_conformal);

        void updateCornerHistoryLevels(const std::vector<std::vector<std::array<int,2>>>& cornerInMarkedElemWithEquivRefinedCorner,
                                       const std::map<std::array<int,2>,std::array<int,2>>& elemLgrAndElemLgrCorner_to_refinedLevelAndRefinedCorner,
                                       const std::unordered_map<int,std::array<int,2>>& adaptedCorner_to_elemLgrAndElemLgrCorner,
                                       const int& corner_count,
                                       const std::vector<std::array<int,2>>& preAdaptGrid_corner_history,
                                       const int& preAdaptMaxLevel,
                                       const int& newLevels);

        void globalIdsPartitionTypesLgrAndLeafGrids(const std::vector<int>& assignRefinedLevel,
                                                    const std::vector<std::array<int,3>>& cells_per_dim_vec,
                                                    const std::vector<int>& lgr_with_at_least_one_active_cell);

        /// @brief Retrieves the global ids of the first child for each parent cell in the grid.
        ///
        /// If a cell has no children, its entry is set to -1, indicating an invalid id.
        ///
        /// @param[out] parentToFirstChildGlobalIds A vector that will be filled with the first child global IDs.
        ///                                         The vector is resized to match the number of parent cells.
        void getFirstChildGlobalIds([[maybe_unused]] std::vector<int>& parentToFirstChildGlobalIds);
    public:
        /// @brief Synchronizes cell global ids across processes after load balancing.
        ///
        /// LGRs (Local Grid Refinements) can be added either in the undistributed view first and then in the distributed view,
        /// or vice versa. This method ensures consistency by rewriting the global cell ids in the distributed view
        /// using the corresponding ids from the undistributed view.
        void syncDistributedGlobalCellIds();
    private:

        /// @brief For refined level grids created based on startIJK and endIJK values, compute the "local ijk/Cartesian index" within the LGR.
        ///
        /// It's confusing that this "localIJK" is stored in CpGridData member global_cell_. Potential explanation: level zero grid is also called
        /// "GLOBAL" grid.
        /// Example: a level zero grid with dimension 4x3x3, an LGR with startIJK = {1,2,2}, endIJK = {3,3,3}, and cells_per_dim = {2,2,2}.
        /// Then the dimension of the LGR is (3-1)*2 x (3-2)*2 x (3-2)* 2 = 4x2x2 = 16. Therefore the global_cell_lgr minimim value should be 0,
        /// the maximum should be 15.
        /// To invoke this method, each refined level grid must have 1. logical_cartesian_size_, 2. cell_to_idxInParentCell_, and 3. cells_per_dim_
        /// already populated.
        ///
        /// @param [in] level    Grid index where LGR is stored
        /// @param [out] global_cell_lgr
        void computeGlobalCellLgr(const int& level, const std::array<int,3>& startIJK, std::vector<int>& global_cell_lgr);

        /// @brief For a leaf grid with with LGRs, we assign the global_cell_ values of either the parent cell or the equivalent cell from
        ///        level zero.
        ///        For nested refinement, we lookup the oldest ancestor, from level zero.
        void computeGlobalCellLeafGridViewWithLgrs(std::vector<int>& global_cell_leaf);

    private:
        /// @brief Mark selected elements, assign them their corresponding level, and detect active LGRs.
        ///
        /// Given blocks of cells selected for refinement, mark selected elements and assign them their corresponding
        /// (refined) level (grid). When level zero grid is distributed before refinement, detect which LGRs are active
        /// in each process.
        ///
        /// @param [in] startIJK_vec    Vector of ijk values denoting the start of each block of cells selected for refinement.
        /// @param [in] endIJK_vec      Vector of ijk values denoting the end of each block of cells selected for refinement.
        /// @param [out] assignRefinedLevel   Assign level for the refinement of each marked cell. Example: refined element from
        ///                                   LGR1 have level 1, refined element rfom LGR2 have level 2, etc.
        /// @param [out] lgr_with_at_least_one_active_cell Determine if an LGR is not empty in a given process, we set
        ///                                                lgr_with_at_least_one_active_cell[in that level] to 1 if it contains
        ///                                                at least one active cell, and to 0 otherwise.
        void markElemAssignLevelDetectActiveLgrs(const std::vector<std::array<int,3>>& startIJK_vec,
                                                 const std::vector<std::array<int,3>>& endIJK_vec,
                                                 std::vector<int>& assignRefinedLevel,
                                                 std::vector<int>& lgr_with_at_least_one_active_cell);

        /// @brief For a grid whose level zero has been distributed and then locally refined, populate the cell_index_set_ of each refined level grid.
        void populateCellIndexSetRefinedGrid(int level);

        /// @brief For a grid whose level zero has been distributed and then locally refined, populate the cell_index_set_ of the leaf grid view.
        void populateCellIndexSetLeafGridView();

        /// @brief For a grid whose level zero has been distributed and then locally refined, populate the global_id_set_ of the leaf grid view.
        void populateLeafGlobalIdSet();

    public:

        /// @brief Compute for each level grid, a map from the global_cell_[ cell index in level grid ] to the leaf index of the equivalent cell
        ///        on the leaf grid view.
        ///        Notice that cells that vanished and do not appear on the leaf grid view will not be considered.
        ///        global_cell_[ cell index in level grid ] coincide with (local) Cartesian Index.
        std::vector<std::unordered_map<std::size_t, std::size_t>> mapLocalCartesianIndexSetsToLeafIndexSet() const;

        /// @brief Reverse map: from leaf index cell to { level, local/level Cartesian index of the cell }
        std::vector<std::array<int,2>> mapLeafIndexSetToLocalCartesianIndexSets() const;

        /// \brief Size of the overlap on the leaf level
        unsigned int overlapSize(int) const;


        /// \brief Size of the ghost cell layer on the leaf level
        unsigned int ghostSize(int) const;

        /// \brief Size of the overlap on a given level
        unsigned int overlapSize(int, int) const;

        /// \brief Size of the ghost cell layer on a given level
        unsigned int ghostSize(int, int) const;

        /// \brief returns the number of boundary segments within the macro grid
        unsigned int numBoundarySegments() const;

        void setPartitioningParams(const std::map<std::string,std::string>& params);

        /// \brief Groups of Cartesian cells the graph partitioner keeps on one rank, each grown
        /// by haloLayers of face or corner neighbours. Set before loadBalance().
        void setPartitionCartesianIdxGroups(std::vector<std::set<int>> cellGroups, int haloLayers = 0)
        {
            partition_cartesian_idx_groups_ = std::move(cellGroups);
            partition_cartesian_idx_group_halo_ = haloLayers;
        }

        int partitionCartesianIdxGroupHalo() const
        {
            return partition_cartesian_idx_group_halo_;
        }

        const std::vector<std::set<int>>& partitionCartesianIdxGroups() const
        {
            return partition_cartesian_idx_groups_;
        }

        /// \brief With corner cells requested from loadBalance(), add every cell sharing a vertex
        /// with an overlap cell, hanging nodes and fault crossings included, rather than corner
        /// neighbours two faces away. Vertex-based discretisations need it.
        void setCornerCellsByVertex(bool byVertex)
        {
            corner_cells_by_vertex_ = byVertex;
        }

        bool cornerCellsByVertex() const
        {
            return corner_cells_by_vertex_;
        }

        // loadbalance is not part of the grid interface therefore we skip it.

        /// \brief Distributes this grid over the available nodes in a distributed machine
        ///
        /// \param overlapLayers The number of layers of cells of the overlap region (default: 1).
        /// \param partitionMethod The method used to partition the grid, one of Dune::PartitionMethod
        /// \param imbalanceTol
        /// \param level Level grid to be distributed. Integer between 0,..., maxLevel().
        ///              Defualt value set to -1, representing the leaf grid view.
        /// \warning Throw if level>0. Currently, for CpGrid with LGRs, only distributing level zero grid is supported.
        /// \warning May only be called once.
        bool loadBalance(int overlapLayers=1,
                         int partitionMethod = Dune::PartitionMethod::zoltan,
                         double imbalanceTol = 1.1,
                         int level =-1)
        {
            using std::get;
            return get<0>(scatterGrid(/* edgeWeightMethod = */ defaultTransEdgeWgt,
                                      /* ownersFirst = */ false,
                                      /* wells = */ nullptr,
                                      /* possibleFutureConnections = */ {},
                                      /* serialPartitioning = */ false,
                                      /* transmissibilities = */ nullptr,
                                      /* addCornerCells = */ true,
                                      overlapLayers,
                                      partitionMethod,
                                      imbalanceTol,
                                      /* allowDistributedWells = */ false,
                                      /* input_cell_part = */ {},
                                      level));
        }

        // loadbalance is not part of the grid interface therefore we skip it.

        /// \brief Distributes this grid over the available nodes in a distributed machine
        ///
        /// \param overlapLayers The number of layers of cells of the overlap region (default: 1).
        /// \param partitionMethod The method used to partition the grid, one of Dune::PartitionMethod
        /// \param edgeWeightMethod The edge-weighting method to be used on the graph partitioner.
        /// \param imbalanceTol
        /// \param level Level grid to be distributed. Integer between 0,..., maxLevel().
        ///              Defualt value set to -1, representing the leaf grid view.
        /// \warning Throw if level>0. Currently, for CpGrid with LGRs, only distributing level zero grid is supported.
        /// \warning May only be called once.
        bool loadBalanceSerial(int overlapLayers=1,
                               int partitionMethod = Dune::PartitionMethod::zoltan,
                               int edgeWeightMethod = Dune::EdgeWeightMethod::defaultTransEdgeWgt,
                               double imbalanceTol = 1.1,
                               int level = -1)
        {
            using std::get;
            return get<0>(scatterGrid(EdgeWeightMethod(edgeWeightMethod),
                                      /* ownersFirst = */ false,
                                      /* wells = */ nullptr,
                                      /* possibleFutureConnections = */ {},
                                      /* serialPartitioning = */ true,
                                      /* transmissibilities = */ nullptr,
                                      /* addCornerCells = */ true,
                                      overlapLayers,
                                      partitionMethod,
                                      imbalanceTol,
                                      /* allowDistributedWells = */ false,
                                      /* input_cell_part = */ {},
                                      level));
        }

        // loadbalance is not part of the grid interface therefore we skip it.

        /// \brief Distributes this grid over the available nodes in a distributed machine
        ///
        /// This will construct the corresponding graph to the grid and use the transmissibilities
        /// specified as weights associated with its edges. The graph will be passed to the load balancer.
        /// \param wells The wells of the eclipse If null wells will be neglected.
        ///            If this is not null then complete well information of
        ///            of the last scheduler step of the eclipse state will be
        ///            used to make sure that all the possible completion cells
        ///            of each well are stored on one process. This done by
        ///            adding an edge with a very high edge weight for all
        ///            possible pairs of cells in the completion set of a well.
        /// \param possibleFutureConnections An optional unordered_map<string, set<array<int,3>>>
        ///            containing possible future connections that might be opened during an ACTIONX.
        ///            The fist entry is the name of the well and the second entry is a set containing
        ///            the cartesian coordinates of the grid cells that get perforated of a possible
        ///            future connection. The possible future connections are handed over to the grid
        ///            partitioner to make sure these will be no the same partition when partitioning
        ///            the grid.
        /// \param transmissibilities The transmissibilities used as the edge weights.
        /// \param overlapLayers The number of layers of cells of the overlap region (default: 1).
        /// \param partitionMethod The method used to partition the grid, one of Dune::PartitionMethod
        /// \param level Level grid to be distributed. Integer between 0,..., maxLevel().
        ///              Defualt value set to -1, representing the leaf grid view.
        /// \warning Throw if level>0. Currently, for CpGrid with LGRs, only distributing level zero grid is supported.
        /// \warning May only be called once.
        /// \return A pair consisting of a boolean indicating whether loadbalancing actually happened and
        ///         a vector containing a pair of name and a boolean, indicating whether this well has
        ///         perforated cells local to the process, for all wells (sorted by name)
        std::pair<bool,std::vector<std::pair<std::string,bool>>>
        loadBalance(const std::vector<cpgrid::OpmWellType> * wells,
                    const std::unordered_map<std::string, std::set<int>>& possibleFutureConnections = {},
                    const double* transmissibilities = nullptr,
                    int overlapLayers=1, int partitionMethod=Dune::PartitionMethod::zoltanGoG,
                    int level = -1)
        {
            return scatterGrid(defaultTransEdgeWgt, /* ownersFirst = */ false, wells, possibleFutureConnections,
                               /* serialPartitioning = */ false, transmissibilities, /* addCornerCells = */ false,
                               overlapLayers, partitionMethod, /* imbalanceTol = */ 1.1, /* allowDistributeWells = */ false,
                               /* input_cell_part = */ {}, level);
        }

        // loadbalance is not part of the grid interface therefore we skip it.

        /// \brief Distributes this grid over the available nodes in a distributed machine
        ///
        /// This will construct the corresponding graph to the grid and use the transmissibilities
        /// specified to calculate the  weights associated with its edges. The graph will be passed
        ///  to the load balancer.
        /// \param method The edge-weighting method to be used on the graph partitioner.
        /// \param wells The wells of the eclipse If null wells will be neglected.
        ///            If this is not null then complete well information of
        ///            of the last scheduler step of the eclipse state will be
        ///            used to make sure that all the possible completion cells
        ///            of each well are stored on one process. This done by
        ///            adding an edge with a very high edge weight for all
        ///            possible pairs of cells in the completion set of a well.
        /// \param possibleFutureConnections An optional unordered_map<string, set<array<int,3>>>
        ///            containing possible future connections that might be opened during an ACTIONX.
        ///            The fist entry is the name of the well and the second entry is a set containing
        ///            the cartesian coordinates of the grid cells that get perforated of a possible
        ///            future connection. The possible future connections are handed over to the grid
        ///            partitioner to make sure these will be no the same partition when partitioning
        ///            the grid.
        /// \param transmissibilities The transmissibilities used to calculate the edge weights.
        /// \param ownersFirst Order owner cells before copy/overlap cells.
        /// \param addCornerCells Add corner cells to the overlap layer.
        /// \param overlapLayers The number of layers of cells of the overlap region (default: 1).
        /// \param partitionMethod The method used to partition the grid, one of Dune::PartitionMethod
        /// \param imbalanceTol
        /// \param level Level grid to be distributed. Integer between 0,..., maxLevel().
        ///              Defualt value set to -1, representing the leaf grid view.
        /// \warning Throw if level>0. Currently, for CpGrid with LGRs, only distributing level zero grid is supported.
        /// \warning May only be called once.
        /// \return A pair consisting of a boolean indicating whether loadbalancing actually happened and
        ///         a vector containing a pair of name and a boolean, indicating whether this well has
        ///         perforated cells local to the process, for all wells (sorted by name)
        std::pair<bool,std::vector<std::pair<std::string,bool>>>
        loadBalance(EdgeWeightMethod method, const std::vector<cpgrid::OpmWellType> * wells,
                    const std::unordered_map<std::string, std::set<int>>& possibleFutureConnections = {},
                    const double* transmissibilities = nullptr, bool ownersFirst=false,
                    bool addCornerCells=false, int overlapLayers=1,
                    int partitionMethod = Dune::PartitionMethod::zoltanGoG,
                    double imbalanceTol = 1.1,
                    int level = -1)
        {
            return scatterGrid(method, ownersFirst, wells, possibleFutureConnections,  /* serialPartitioning = */ false,
                               transmissibilities, addCornerCells, overlapLayers, partitionMethod, imbalanceTol,
                               /* allowDistributeWells = */ false, /* input_cell_part = */ {}, level);
        }

        /// \brief Distributes this grid and data over the available nodes in a distributed machine.
        /// \param data A data handle describing how to distribute attached data.
        /// \param wells The wells of the eclipse  Default: null
        ///            If this is not null then complete well information of
        ///            of the last scheduler step of the eclipse state will be
        ///            used to make sure that all the possible completion cells
        ///            of each well are stored on one process. This done by
        ///            adding an edge with a very high edge weight for all
        ///            possible pairs of cells in the completion set of a well.
        /// \param possibleFutureConnections An optional unordered_map<string, set<array<int,3>>>
        ///            containing possible future connections that might be opened during an ACTIONX.
        ///            The fist entry is the name of the well and the second entry is a set containing
        ///            the cartesian coordinates of the grid cells that get perforated of a possible
        ///            future connection. The possible future connections are handed over to the grid
        ///            partitioner to make sure these will be no the same partition when partitioning
        ///            the grid.
        /// \param transmissibilities The transmissibilities used to calculate the edge weights.
        /// \param overlapLayers The number of layers of overlap cells to be added
        ///        (default: 1)
        /// \param partitionMethod The method used to partition the grid, one of Dune::PartitionMethod
        /// \param level Level grid to be distributed. Integer between 0,..., maxLevel().
        ///              Defualt value set to -1, representing the leaf grid view.
        /// \warning Throw if level>0. Currently, for CpGrid with LGRs, only distributing level zero grid is supported.
        /// \tparam DataHandle The type implementing DUNE's DataHandle interface.
        /// \warning May only be called once.
        /// \return A pair consisting of a boolean indicating whether loadbalancing actually happened and
        ///         a vector containing a pair of name and a boolean, indicating whether this well has
        ///         perforated cells local to the process, for all wells (sorted by name)
        template<class DataHandle>
        std::pair<bool, std::vector<std::pair<std::string,bool> > >
        loadBalance(DataHandle& data,
                    const std::vector<cpgrid::OpmWellType> * wells,
                    const std::unordered_map<std::string, std::set<int>>& possibleFutureConnections = {},
                    const double* transmissibilities = nullptr,
                    int overlapLayers=1, int partitionMethod = 1, int level =-1)
        {
            auto ret = loadBalance(wells, possibleFutureConnections, transmissibilities, overlapLayers, partitionMethod, level);
            using std::get;
            if (get<0>(ret))
            {
                scatterData(data);
            }
            return ret;
        }

        /// \brief Distributes this grid over the available nodes in a distributed machine
        ///
        /// This will construct the corresponding graph to the grid and use the transmissibilities
        /// specified to calculate the  weights associated with its edges. The graph will be passed
        ///  to the load balancer.
        /// \param data A data handle describing how to distribute attached data.
        /// \param method The edge-weighting method to be used on the graph partitioner.
        /// \param wells The information about all possible wells. If null then
        ///            the wells will be neglected. Otherwise the wells will be
        ///            used to make sure that all the possible completion cells
        ///            of each well are stored on one process. This is done by
        ///            adding an edge with a very high edge weight for all
        ///            possible pairs of cells in the completion set of a well.
        /// \param possibleFutureConnections An optional unordered_map<string, set<array<int,3>>>
        ///            containing possible future connections that might be opened during an ACTIONX.
        ///            The fist entry is the name of the well and the second entry is a set containing
        ///            the cartesian coordinates of the grid cells that get perforated of a possible
        ///            future connection. The possible future connections are handed over to the grid
        ///            partitioner to make sure these will be no the same partition when partitioning
        ///            the grid.
        /// \param serialPartitioning If true, the partitioning will be done on a single process.
        /// \param transmissibilities The transmissibilities used to calculate the edge weights.
        /// \param ownersFirst Order owner cells before copy/overlap cells.
        /// \param addCornerCells Add corner cells to the overlap layer.
        /// \param overlapLayers The number of layers of cells of the overlap region (default: 1).
        /// \param partitionMethod The method used to partition the grid, one of Dune::PartitionMethod
        /// \param imbalanceTol Set the imbalance tolerance used by the partitioner
        /// \param allowDistributedWells Allow the perforation of a well to be distributed to the
        ///        interior region of multiple processes.
        /// \param useTransToFilterOverlap True to use transmissibilities to filter overlap
        /// \tparam DataHandle The type implementing DUNE's DataHandle interface.
        /// \warning May only be called once.
        /// \return A pair consisting of a boolean indicating whether loadbalancing actually happened and
        ///         a vector containing a pair of name and a boolean, indicating whether this well has
        ///         perforated cells local to the process, for all wells (sorted by name)
        template<class DataHandle>
        std::pair<bool, std::vector<std::pair<std::string,bool> > >
        loadBalance(DataHandle& data, EdgeWeightMethod method,
                    const std::vector<cpgrid::OpmWellType> * wells,
                    const std::unordered_map<std::string, std::set<int>>& possibleFutureConnections,
                    bool serialPartitioning,
                    const double* transmissibilities = nullptr, bool ownersFirst=false,
                    bool addCornerCells=false, int overlapLayers=1, int partitionMethod = Dune::PartitionMethod::zoltanGoG,
                    double imbalanceTol = 1.1,
                    bool allowDistributedWells = false,
                    bool useTransToFilterOverlap = true)
        {
            // A Conforming grid refined before load balancing distributes its leaf.
            const bool refinedLeaf = (lgr_backend_ == Opm::Refinement::Backend::Conforming) && (maxLevel() > 0);
            auto ret = scatterGrid(method, ownersFirst, wells, possibleFutureConnections, serialPartitioning, transmissibilities,
                                   addCornerCells, overlapLayers, partitionMethod, imbalanceTol, allowDistributedWells,
                                   /* input_cell_parts = */ std::vector<int>{}, /* level = */ refinedLeaf ? -1 : 0,
                                   useTransToFilterOverlap);
            using std::get;
            if (get<0>(ret))
            {
                scatterData(data);
            }
            return ret;
        }

        /// \brief Distributes this grid over the available nodes in a distributed machine
        /// \param data A data handle describing how to distribute attached data.
        /// \param parts The partitioning information. For a cell with local index i the entry
        ///              parts[i] is the destination rank. Supply one entry per leaf cell on rank 0.
        ///              For an already-refined Conforming grid, supply one entry per compressed
        ///              level-zero cell instead. Every descendant follows its level-zero ancestor.
        ///              Partition numbers must be consecutive from zero; there cannot be more
        ///              parts than ranks.
        /// \param wells Vector of wells
        /// \param possibleFutureConnections An optional unordered_map<string, set<array<int,3>>>
        ///            containing possible future connections that might be opened during an ACTIONX.
        ///            The first entry is the name of the well and the second entry is a set containing
        ///            the cartesian coordinates of the grid cells that get perforated of a possible
        ///            future connection. The possible future connections are handed over to the grid
        ///            partitioner to make sure these will be in the same partition when partitioning
        ///            the grid.
        /// \param ownersFirst Order owner cells before copy/overlap cells.
        /// \param addCornerCells Add corner cells to the overlap layer.
        /// \param overlapLayers The number of layers of cells of the overlap region (default: 1).
        /// \tparam DataHandle The type implementing DUNE's DataHandle interface.
        /// \warning May only be called once.
        /// \return A pair consisting of a boolean indicating whether loadbalancing actually happened and
        ///         a vector containing a pair of name and a boolean, indicating whether this well has
        ///         perforated cells local to the process, for all wells (sorted by name)
        template<class DataHandle>
        std::pair<bool, std::vector<std::pair<std::string,bool> > >
        loadBalance(DataHandle& data, const std::vector<int>& parts,
                    const std::vector<cpgrid::OpmWellType> * wells,
                    const std::unordered_map<std::string, std::set<int>>& possibleFutureConnections = {},
                    bool ownersFirst=false,
                    bool addCornerCells=false, int overlapLayers=1)
        {
            using std::get;
            // A Conforming grid refined before load balancing distributes its leaf.
            const bool refinedLeaf = (lgr_backend_ == Opm::Refinement::Backend::Conforming) && (maxLevel() > 0);
            auto ret = scatterGrid(defaultTransEdgeWgt,  ownersFirst, wells,
                                   possibleFutureConnections,
                                   /* serialPartitioning = */ false,
                                   /* transmissibilities = */ {},
                                   addCornerCells, overlapLayers, /* partitionMethod =*/ Dune::PartitionMethod::simple,
                                   /* imbalanceTol (ignored) = */ 0.0,
                                   /* allowDistributedWells = */ true, parts, /* level = */ refinedLeaf ? -1 : 0);
            using std::get;
            if (get<0>(ret))
            {
                scatterData(data);
            }
            return ret;
        }

        /// \brief Distributes this grid and data over the available nodes in a distributed machine.
        /// \param data A data handle describing how to distribute attached data.
        /// \param overlapLayers The number of layers of overlap cells to be added
        ///        (default: 1)
        /// \param partitionMethod The method used to partition the grid, one of Dune::PartitionMethod
        /// \tparam DataHandle The type implementing DUNE's DataHandle interface.
        /// \warning May only be called once.
        template<class DataHandle>
        bool loadBalance(DataHandle& data,
                         decltype(data.fixedSize(0,0)) overlapLayers=1, int partitionMethod = Dune::PartitionMethod::zoltan)
        {
            // decltype usage needed to tell the compiler not to use this function if first
            // argument is std::vector but rather loadbalance by parts
            bool ret = loadBalance(overlapLayers, partitionMethod);
            if (ret)
            {
                scatterData(data);
            }
            return ret;
        }

        /// \brief Distributes this grid over the available nodes in a distributed machine
        /// \param parts The partitioning information. For a cell with local index i the entry
        ///              parts[i] is the destination rank. Supply one entry per leaf cell on rank 0.
        ///              For an already-refined Conforming grid, supply one entry per compressed
        ///              level-zero cell instead. Every descendant follows its level-zero ancestor.
        ///              Partition numbers must be consecutive from zero; there cannot be more
        ///              parts than ranks.
        /// \param ownersFirst Order owner cells before copy/overlap cells.
        /// \param addCornerCells Add corner cells to the overlap layer.
        /// \param overlapLayers The number of layers of cells of the overlap region (default: 1).
        /// \warning May only be called once.
        bool loadBalance(const std::vector<int>& parts, bool ownersFirst=false,
                         bool addCornerCells=false, int overlapLayers=1)
        {
            using std::get;
            return get<0>(scatterGrid(defaultTransEdgeWgt,  ownersFirst, /* wells = */ {},
                                      {},
                                      /* serialPartitioning = */ false,
                                      /* trabsmissibilities = */ {},
                                      addCornerCells, overlapLayers, /* partitionMethod =*/ Dune::PartitionMethod::simple,
                                      /* imbalanceTol (ignored) = */ 0.0,
                                      /* allowDistributedWells = */ true, parts));
        }

        /// \brief Distributes this grid and data over the available nodes in a distributed machine
        /// \param data A data handle describing how to distribute attached data.
        /// \param parts The partitioning information. For a cell with local index i the entry
        ///              parts[i] is the destination rank. Supply one entry per leaf cell on rank 0.
        ///              For an already-refined Conforming grid, supply one entry per compressed
        ///              level-zero cell instead. Every descendant follows its level-zero ancestor.
        ///              Partition numbers must be consecutive from zero; there cannot be more
        ///              parts than ranks.
        /// \param ownersFirst Order owner cells before copy/overlap cells.
        /// \param addCornerCells Add corner cells to the overlap layer.
        /// \param overlapLayers The number of layers of cells of the overlap region (default: 1).
        /// \warning May only be called once.
        template<class DataHandle>
        bool loadBalance(DataHandle& data, const std::vector<int>& parts, bool ownersFirst=false,
                         bool addCornerCells=false, int overlapLayers=1)
        {
            bool ret = loadBalance(parts, ownersFirst, addCornerCells, overlapLayers);
            if (ret)
            {
                scatterData(data);
            }
            return ret;
        }

        /// \brief Partitions the grid using Zoltan without decomposing and distributing it among processes.
        /// \param wells The wells of the eclipse.
        /// \param possibleFutureConnections An optional unordered_map<string, set<array<int,3>>>
        ///            containing possible future connections that might be opened during an ACTIONX.
        ///            The first entry is the name of the well and the second entry is a set containing
        ///            the cartesian coordinates of the grid cells that get perforated of a possible
        ///            future connection. The possible future connections are handed over to the grid
        ///            partitioner to make sure these will be no the same partition when partitioning
        ///            the grid.
         /// \param transmissibilities The transmissibilities used to calculate the edge weights.
         /// \param numParts Number of parts in the partition.
         /// \param imbalanceTol Partitioning imbalance tolerance
         /// \return An array with the domain index for each cell.
         std::vector<int>
         zoltanPartitionWithoutScatter(const std::vector<cpgrid::OpmWellType>* wells,
                                       const std::unordered_map<std::string, std::set<int>>& possibleFutureConnections,
                                       const double* transmissibilities,
                                       const int     numParts,
                                       const double  imbalanceTol) const;

        /// The new communication interface.
        /// \brief communicate objects for all codims on a given level
        /// \param data The data handle describing the data. Has to adhere to the
        /// Dune::DataHandleIF interface.
        /// \param iftype The interface to use for the communication.
        /// \param dir The direction of the communication along the interface (forward or backward).
        /// \param level discarded as CpGrid is not adaptive.
        template<class DataHandle>
        void communicate (DataHandle& data, InterfaceType iftype, CommunicationDirection dir, int /*level*/) const
        {
            communicate(data, iftype, dir);
        }

        /// The new communication interface.
        /// \brief communicate objects for all codims on a given level.
        /// \tparam DataHandle The type of the data handle describing the data.
        /// \param data The data handle describing the data. Has to adhere to the Dune::DataHandleIF interface.
        /// \param iftype The interface to use for the communication.
        /// \param dir The direction of the communication along the interface (forward or backward).
        /// \param level discarded as CpGrid is not adaptive.
        template<class DataHandle>
        void communicate (DataHandle& data, InterfaceType iftype, CommunicationDirection dir) const;

        /// \brief Get the collective communication object.
        const typename CpGridTraits::Communication& comm () const;

        /// \brief Get the collective communication object of level zero.
        ///
        /// comm() returns the one of the last grid in currentData(), which is the
        /// leaf grid once the grid is refined, and the newest level grid while
        /// a refinement adds them. Level zero's does not change.
        const typename CpGridTraits::Communication& getLevelZeroComm() const;
        //@}

        // ------------ End of Dune interface, start of simplified interface --------------

        /// \name The simplified grid interface.
        ///
        /// It provides additional methods not in the DUNE interface but needed by OPM.
        /// Vertices, faces, and cells are not represented as entities but identified by
        /// indices.
        //@{
        // enum { dimension = 3 }; // already defined

        typedef Dune::FieldVector<double, 3> Vector;


        const std::vector<double>& zcornData() const;


        // Topology
        /// \brief Get the number of cells.
        ///
        /// \param level Integer representing the level grid to be considered.
        ///        Default leaf grid view set to -1.
        int numCells(int level = -1) const;

        /// \brief Get the number of faces.
        ///
        /// \param level Integer representing the level grid to be considered.
        ///        Default leaf grid view set to -1.
        int numFaces(int level = -1) const;

        /// \brief Get The number of vertices.
        int numVertices() const;


        /// \brief Get the number of faces of a cell.
        ///
        /// Due to faults, and collapsing vertices (along pillars) this
        /// number is quite arbitrary. Its lower bound is 4, but there is
        /// no upper bound.
        /// \param cell the index identifying the cell.
        /// \param level Integer representing the level grid to be considered.
        ///        Default leaf grid view set to -1.
        int numCellFaces(int cell, int level = -1) const;

        /// \brief Get a specific face of a cell.
        /// \param cell The index identifying the cell.
        /// \param local_index The local index (in [0,numFaces(cell))) of the face in this cell.
        /// \param level Integer representing the level grid to be considered.
        ///        Default leaf grid view set to -1.
        /// \return The index identifying the face.
        int cellFace(int cell, int local_index, int level = -1) const;

        /// \brief Get a list of indices identifying all faces of a cell.
        /// \param cell The index identifying the cell.
        const cpgrid::OrientedEntityTable<0,1>::row_type cellFaceRow(int cell) const;

        /// \brief Get the index identifying a cell attached to a face.
        ///
        /// Note that a face here is always oriented. If there are two
        /// neighboring cells then the orientation will be from local_index 0
        /// to local_index 1.
        /// If there is only one neighbouring cell, meaning that the face is on
        /// the grid boundary, or a process boundary, then that cell's index will
        /// be returned for local_index == 0 if the face normal is pointing outwards
        /// from the cell and for local_index == 1 if the face normal is pointing in.
        /// The other index will in that case yield -1. Effectively, we return
        /// element local_index of (c, -1) or (-1, c) depending on face orientation
        /// with respect to c.
        /// \param face The index identifying the face.
        /// \param local_index The local_index of the cell.
        /// \param level Integer representing the level grid to be considered.
        ///        Default leaf grid view set to -1.
        /// \return The index identifying a cell or -1 if there is no such
        /// cell due the face being part of the grid boundary or the
        /// cell being stored on another process.
        int faceCell(int face, int local_index, int level = -1) const;

        /// \brief Get the sum of all faces attached to all cells.
        ///
        /// Each face identified by a unique index is counted as often
        /// as there are neigboring cells attached to it.
        /// \f$ numCellFaces()=\sum_{c} numCellFaces(c) \f$
        /// \see numCellFaces(int)const
        int numCellFaces() const;

        int numFaceVertices(int face) const;

        /// \brief Get the index identifying a vertex of a face.
        /// \param face The index identifying the face.
        /// \param local_index The local_index (in [0,numFaceVertices(vertex) - 1]])
        ///  of the vertex.
        int faceVertex(int face, int local_index) const;


        /// \brief Get maps from vertexToCell out[0] and cellToVertex out[1] of a level, or of the leaf.
        /// Each list is sorted and holds no duplicates.
        std::array< std::vector< std::vector<int> >, 2 > vertexCell(int level = -1) const;
        /// \brief Get vertical position of cell center ("zcorn" average).
        /// \brief cell_index The index of the specific cell.
        double cellCenterDepth(int cell_index) const;


        const Vector faceCenterEcl(int cell_index, int face, const Dune::cpgrid::Intersection& intersection) const;

        const Vector faceAreaNormalEcl(int face) const;
        /// As above, for a face of the given level's grid.
        const Vector faceAreaNormalEcl(int face, int level) const;


        // Geometry
        /// \brief Get the Position of a vertex.
        /// \param vertex The index identifying the vertex.
        /// \return The coordinates of the vertex.
        const Vector& vertexPosition(int vertex) const;

        /// \brief Get the area of a face.
        /// \param face The index identifying the face.
        double faceArea(int face) const;

        /// \brief Get the coordinates of the center of a face.
        /// \param face The index identifying the face.
        const Vector& faceCentroid(int face) const;

        /// \brief Get the unit normal of a face.
        /// \param face The index identifying the face.
        /// \see faceCell
        const Vector& faceNormal(int face) const;

        /// \brief Get the volume of the cell.
        /// \param cell The index identifying the cell.
        double cellVolume(int cell) const;

        /// \brief Get the coordinates of the center of a cell.
        /// \param cell The index identifying the face.
        const Vector& cellCentroid(int cell) const;

        /// \brief An iterator over the centroids of the geometry of the entities.
        /// \tparam codim The co-dimension of the entities.
        template<int codim>
        class CentroidIterator
            : public RandomAccessIteratorFacade<CentroidIterator<codim>,
                                                FieldVector<double, 3>,
                                                const FieldVector<double, 3>&, int>
        {
        public:
            /// \brief The type of the iterator over the codim geometries.
            typedef typename std::vector<cpgrid::Geometry<3-codim, 3> >::const_iterator
            GeometryIterator;
            /// \brief Constructs a new iterator from an iterator over the geometries.
            /// \param iter The iterator of the geometry objects.
            explicit CentroidIterator(GeometryIterator iter)
            : iter_(iter)
            {}

            const FieldVector<double,3>& dereference() const
            {
                return iter_->center();
            }
            void increment()
            {
                ++iter_;
            }
            const FieldVector<double,3>& elementAt(int n)
            {
                return iter_[n]->center();
            }
            void advance(int n){
                iter_+=n;
            }
            void decrement()
            {
                --iter_;
            }
            int distanceTo(const CentroidIterator& o)
            {
                return o-iter_;
            }
            bool equals(const CentroidIterator& o) const{
                return o==iter_;
            }
        private:
            /// \brief The iterator over the underlying geometry objects.
            GeometryIterator iter_;
        };

        /// \brief Get an iterator over the cell centroids positioned at the first one.
        CentroidIterator<0> beginCellCentroids() const;

        /// \brief Get an iterator over the face centroids positioned at the first one.
        CentroidIterator<1> beginFaceCentroids() const;

        // Extra
        int boundaryId(int face) const;

        /// \brief Get the cartesian tag associated with a face tag.
        ///
        /// The tag tells us in which direction the face would point
        /// in the underlying cartesian grid.
        /// \param cell_face An iterator that points to the face and was obtained
        /// by iterating over Opm::UgGridHelpers::cell2Faces(grid).
        template<class Cell2FacesRowIterator>
        int
        faceTag(const Cell2FacesRowIterator& cell_face) const;

        //@}

        // ------------ End of simplified interface --------------

        //------------- methods not in the DUNE grid interface.

        /// \name Parallel grid extensions.
        /// Methods extending the DUNE's parallel grid interface.
        /// These are basically for scattering/gathering data to/from
        /// distributed views.
        //@{
        ///
        /// \brief Moves data from the global (all data on process) view to the distributed view.
        ///
        /// This method does not do communication but assumes that the global grid
        /// is present on every process and simply copies data to the distributed view.
        /// \tparam DataHandle The type of the data handle describing the data and responsible for
        ///         gathering and scattering the data.
        /// \param handle The data handle describing the data and responsible for
        ///         gathering and scattering the data.
        template<class DataHandle>
        void scatterData(DataHandle& handle) const;

        ///
        /// \brief Moves data from the distributed view to the global (all data on process) view.
        /// \tparam DataHandle The type of the data handle describing the data and responsible for
        ///         gathering and scattering the data.
        /// \param handle The data handle describing the data and responsible for
        ///         gathering and scattering the data.
        template<class DataHandle>
        void gatherData(DataHandle& handle) const;

        /// \brief The type of the map describing communication interfaces.
        using InterfaceMap = cpgrid::CpGridDataTraits::InterfaceMap;

        /// \brief Get an interface for gathering/scattering data attached to cells with communication.
        ///
        /// Scattering means sending data from the indices of the global grid on
        /// process 0 to the distributed grid on all ranks independent of the grid.
        /// Gathering is the other way around.
        /// The interface can be used with VariableSizeCommunicator and a custom
        /// index based data handle to scatter (forward direction of the communicator)
        /// and gather data (backward direction of the communicator).
        /// Here is a small example that prints the received values when scattering:
        /// \code
        /// struct Handle{
        ///   typedef int DataType;
        ///   const std::vector<int>& vals;
        ///   bool fixedsize() { return true; }
        ///   size_t size(std::size_t) { return 1; }
        ///   void gather(auto& B buf, size_t i)[ buf.write(vals[i]); }
        ///   void scatter(auto& B buf, size_t i, std::size_t) {
        ///     int val;
        ///     buf.read(val);
        ///     cout<<i<<": "<<val<<" "; }
        /// };
        ///
        /// Handle handle;
        /// handle.vals.resize(grid.size(0), -1);
        /// Dune::VariableSizeCommunicator<> comm(grid.comm(),
        ///                                       grid.cellScatterGatherInterface());
        /// comm.forward(handle);
        /// \endcode
        const InterfaceMap& cellScatterGatherInterface() const;

        /// \brief Get an interface for gathering/scattering data attached to points with communication.
        /// \see cellScatterGatherInterface
        const InterfaceMap& pointScatterGatherInterface() const;

        /// \brief Switch to the global view.
        void switchToGlobalView();

        /// \brief Switch to the distributed view.
        void switchToDistributedView();
        //@}

#if HAVE_MPI
        /// \brief The type of the parallel index set
        using ParallelIndexSet = cpgrid::CpGridDataTraits::ParallelIndexSet;
        /// \brief The type of the remote indices information
        using RemoteIndices = cpgrid::CpGridDataTraits::RemoteIndices;

        /// \brief The type of the owner-overlap-copy communication
        using CommunicationType = cpgrid::CpGridDataTraits::CommunicationType;

        /// \brief Get the owner-overlap-copy communication for cells
        ///
        /// Suitable e.g. for parallel linear algebra used by CCFV
        const CommunicationType& cellCommunication() const;

        ParallelIndexSet& getCellIndexSet();

        RemoteIndices& getCellRemoteIndices();

        const ParallelIndexSet& getCellIndexSet() const;

        const RemoteIndices& getCellRemoteIndices() const;
#endif

        /// \brief Get sorted active cell indices of numerical aquifer
        const std::vector<int>& sortedNumAquiferCells() const;

    private:
        void broadcastRetainedInput_();
        void throwIfConforming_(const std::string& what) const;
        Dune::FieldVector<double,3> faceCenterEclConforming_(int cell_index, int face,
                                                             const Dune::cpgrid::Intersection& intersection) const;
        void globalRefineConforming_(int refCount);

        /// \brief Scatter a global grid to all processors.
        /// \param method The edge-weighting method to be used on the graph partitioner.
        /// \param ownersFirst Order owner cells before copy/overlap cells.
        /// \param wells The wells of the eclipse If null wells will be neglected.
        ///            If this is not null then complete well information of
        ///            of the last scheduler step of the eclipse state will be
        ///            used to make sure that all the possible completion cells
        ///            of each well are stored on one process. This done by
        ///            adding an edge with a very high edge weight for all
        ///            possible pairs of cells in the completion set of a well.
        /// \param possibleFutureConnections An optional unordered_map<string, set<array<int,3>>>
        ///            containing possible future connections that might be opened during an ACTIONX.
        ///            The fist entry is the name of the well and the second entry is a set containing
        ///            the cartesian coordinates of the grid cells that get perforated of a possible
        ///            future connection. The possible future connections are handed over to the grid
        ///            partitioner to make sure these will be no the same partition when partitioning
        ///            the grid.
        /// \param transmissibilities The transmissibilities used to calculate the edge weights in
        ///                           the graph partitioner. This is done to improve the numerical
        ///                           performance of the parallel preconditioner.
        /// \param addCornerCells Add corner cells to the overlap layer.
        /// \param overlapLayers The number of layers of cells of the overlap region.
        /// \param partitionMethod The method used to partition the grid, one of Dune::PartitionMethod
        /// \param imbalanceTol Set the imbalance tolerance used by the partitioner
        /// \param allowDistributedWells Allow the perforation of a well to be distributed to the
        ///        interior region of multiple processes.
        /// \param cell_part When using an external loadbalancer the partition number for each cell.
        ///                  If empty or not specified we use internal load balancing.
        /// \param level The grid to distribute: a level grid, or -1 for the leaf. A Conforming grid
        ///              refined before load balancing distributes its leaf: every partition method
        ///              then partitions level zero, and each leaf cell goes to the rank of its
        ///              level-zero ancestor.
        /// \return A pair consisting of a boolean indicating whether loadbalancing actually happened and
        ///         a vector containing a pair of name and a boolean, indicating whether this well has
        ///         perforated cells local to the process, for all wells (sorted by name)
        std::pair<bool, std::vector<std::pair<std::string,bool> > >
        scatterGrid(EdgeWeightMethod method,
                    bool ownersFirst,
                    const std::vector<cpgrid::OpmWellType> * wells,
                    const std::unordered_map<std::string, std::set<int>>& possibleFutureConnections,
                    bool serialPartitioning,
                    const double* transmissibilities,
                    bool addCornerCells,
                    int overlapLayers,
                    int partitionMethod = Dune::PartitionMethod::zoltanGoG,
                    double imbalanceTol = 1.1,
                    bool allowDistributedWells = true,
                    const std::vector<int>& input_cell_part = {},
                    int level = -1,
                    bool useTransToFilterOverlap = true);

        /** @brief The data stored in the grid.
         *
         * All the data of all grids are stored there and
         * calls are forwarded to relevant grid.*/
        std::vector<std::shared_ptr<cpgrid::CpGridData>> data_;
        /** @brief The data stored for the distributed grid. */
        std::vector<std::shared_ptr<cpgrid::CpGridData>> distributed_data_;
        /** @brief The global grid the distributed grid was scattered from: a level grid, or the leaf. */
        std::shared_ptr<cpgrid::CpGridData> distributed_from_;
        /** @brief A pointer to the current data used. */
        std::vector<std::shared_ptr<cpgrid::CpGridData>>* current_data_;
        /** @brief To get the level given the lgr-name. Default, {"GLOBAL", 0}. */
        std::map<std::string,int> lgr_names_ = {{"GLOBAL", 0}};
        Opm::Refinement::Backend lgr_backend_ = Opm::Refinement::Backend::Trilinear;
        std::shared_ptr<Opm::Refinement::Builder> refinement_builder_;
        /** @brief Groups of level-zero Cartesian indices that the graph partitioner keeps on one
         * rank: one group per box, any number of groups. Inactive indices are skipped. */
        std::vector<std::set<int>> partition_cartesian_idx_groups_;
        /** @brief The number of layers of face or corner neighbours, across faults too, added to
         * each group before it is contracted, like overlap layers with corner cells. */
        int partition_cartesian_idx_group_halo_{0};
        bool corner_cells_by_vertex_{false};
        /**
         * @brief Interface for scattering and gathering cell data.
         *
         * @warning Will only update owner cells.
         */
        std::shared_ptr<InterfaceMap> cell_scatter_gather_interfaces_;
        /*
         * @brief Interface for scattering and gathering point data.
         *
         * @warning Will only update owner cells
         */
        std::shared_ptr<InterfaceMap> point_scatter_gather_interfaces_;
        /**
         * @brief The global id set (also used as local one).
         */
        std::shared_ptr<cpgrid::GlobalIdSet> global_id_set_ptr_;


        /**
         * @brief Partitioning parameters
         */
        std::map<std::string,std::string> partitioningParams;

    }; // end Class CpGrid

} // end namespace Dune

#include <opm/grid/cpgrid/Entity.hpp>
#include <opm/grid/cpgrid/Iterators.hpp>
#include <opm/grid/cpgrid/CpGridData.hpp>


namespace Dune
{

    namespace Capabilities
    {
        /// \todo Please doc me !
        template <>
        struct hasEntity<CpGrid, 0>
        {
            static const bool v = true;
        };

        /// \todo Please doc me !
        template <>
        struct hasEntity<CpGrid, 3>
        {
            static const bool v = true;
        };

        template<>
        struct canCommunicate<CpGrid,0>
        {
            static const bool v = true;
        };

        template<>
        struct canCommunicate<CpGrid,3>
        {
            static const bool v = true;
        };

        /// \todo Please doc me !
        template <>
        struct hasBackupRestoreFacilities<CpGrid>
        {
            static const bool v = false;
        };

    }

    template<class DataHandle>
    void CpGrid::communicate (DataHandle& data, InterfaceType iftype, CommunicationDirection dir) const
    {
        current_data_->back()->communicate(data, iftype, dir);
    }


    template<class DataHandle>
    void CpGrid::scatterData([[maybe_unused]] DataHandle& handle) const
    {
#if HAVE_MPI
        if (distributed_data_.empty()) {
            OPM_THROW(std::runtime_error, "Moving Data only allowed with a load balanced grid!");
        } else {
            // From the global grid the distributed view was scattered from: level zero, or
            // the refined leaf of a Conforming grid refined before load balancing.
            distributed_data_[0]->scatterData(handle, distributed_from_.get(),
                                              distributed_data_[0].get(),
                                              cellScatterGatherInterface(),
                                              pointScatterGatherInterface());
        }
#endif
    }

    template<class DataHandle>
    void CpGrid::gatherData([[maybe_unused]] DataHandle& handle) const
    {
#if HAVE_MPI
        if (distributed_data_.empty()) {
            OPM_THROW(std::runtime_error, "Moving Data only allowed with a load balance grid!");
        } else {
            distributed_data_[0]->gatherData(handle, distributed_from_.get(), distributed_data_[0].get());
        }
#endif
    }


    template<class Cell2FacesRowIterator>
    int
    CpGrid::faceTag(const Cell2FacesRowIterator& cell_face) const
    {
        // Note that this relies on the following implementation detail:
        // The grid is always constructed such that the interior faces constructed
        // with orientation set to true are
        // oriented along the positive IJK direction. Oriented means that
        // the first cell attached to face has the lower index.
        // For faces along the boundary (only one cell, always  attached at index 0)
        // the orientation has to be determined by the orientation of the cell.
        // If it is true then in UnstructuredGrid it would be stored at index 0,
        // otherwise at index 1.
        const int cell = cell_face.getCellIndex();
        const int face = *cell_face;
        assert (0 <= cell);  assert (cell < numCells());
        assert (0 <= face);  assert (face < numFaces());

        typedef cpgrid::OrientedEntityTable<1,0>::row_type F2C;

        const cpgrid::EntityRep<1> f(face, true);
        const F2C&     f2c = current_data_->back()->face_to_cell_[f];
        const face_tag tag = current_data_->back()->face_tag_[f];

        assert ((f2c.size() == 1) || (f2c.size() == 2));

        int inside_cell = 0;

        if ( f2c.size() == 2 ) // Two cells => interior
        {
            if ( f2c[1].index() == cell )
            {
                inside_cell = 1;
            }
        }
        const bool normal_is_in = ! f2c[inside_cell].orientation();

        switch (tag) {
        case I_FACE:
            //                    LEFT : RIGHT
            return normal_is_in ? 0    : 1; // min(I) : max(I)
        case J_FACE:
            //                    BACK : FRONT
            return normal_is_in ? 2    : 3; // min(J) : max(J)
        case K_FACE:
            // Note: TOP at min(K) as 'z' measures *depth*.
            //                    TOP  : BOTTOM
            return normal_is_in ? 4    : 5; // min(K) : max(K)
        case NNC_FACE:
            // For nnc faces we return the otherwise unused value -1.
            return -1;
        default:
            OPM_THROW(std::logic_error, "Unhandled face tag. This should never happen!");
        }
    }

    template<int dim>
    cpgrid::Entity<dim> createEntity(const CpGrid&, int, bool);

} // namespace Dune

#include <opm/grid/cpgrid/PersistentContainer.hpp>
#include <opm/grid/cpgrid/CartesianIndexMapper.hpp>
#include "cpgrid/Intersection.hpp"
#include "cpgrid/Geometry.hpp"
#include "cpgrid/Indexsets.hpp"

#endif // OPM_CPGRID_HEADER
