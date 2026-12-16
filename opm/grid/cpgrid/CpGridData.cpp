#include"config.h"
#include <algorithm>
#include <array>
#include <map>
#include <set>
#include <unordered_map>
#include <vector>
#include <utility>
#include"CpGridData.hpp"
#include"DataHandleWrappers.hpp"
#include"ElementMarkHandle.hpp"
#include"Intersection.hpp"
#include"Entity.hpp"
#include "LgrHelpers.hpp"
#include"OrientedEntityTable.hpp"
#include"Indexsets.hpp"
#include"PartitionTypeIndicator.hpp"

// Warning suppression for Dune includes.
#include <opm/grid/utility/platform_dependent/disable_warnings.h>

#include <opm/grid/common/GridPartitioning.hpp>
#include <dune/common/parallel/remoteindices.hh>
#include <dune/common/enumset.hh>
#include <opm/common/utility/SparseTable.hpp>

#include <opm/grid/utility/platform_dependent/reenable_warnings.h>
#include <opm/grid/CpGrid.hpp>

#include <opm/common/ErrorMacros.hpp>

#include <array>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace Dune
{
namespace cpgrid
{

CpGridData::CpGridData(const CpGridData& g)
    : index_set_(new IndexSet(g.cell_to_face_.size(), g.geomVector<3>().size())),
      local_id_set_(new IdSet(*this)),
      global_id_set_(new LevelGlobalIdSet(local_id_set_, this)), partition_type_indicator_(new PartitionTypeIndicator(*this)),
      ccobj_(g.ccobj_), use_unique_boundary_ids_(g.use_unique_boundary_ids_)
#if HAVE_MPI
    , cell_comm_(g.ccobj_)
#endif
{
#if HAVE_MPI
    cell_interfaces_=std::make_tuple(Interface(ccobj_),Interface(ccobj_),Interface(ccobj_),Interface(ccobj_),Interface(ccobj_));
#endif
}

CpGridData::CpGridData(const std::vector<std::shared_ptr<CpGridData>>& data)
    : index_set_(new IndexSet()), local_id_set_(new IdSet(*this)),
      global_id_set_(new LevelGlobalIdSet(local_id_set_, this)), partition_type_indicator_(new PartitionTypeIndicator(*this)),
      ccobj_(Dune::MPIHelper::getCommunicator()), use_unique_boundary_ids_(false)
#if HAVE_MPI
    , cell_comm_(Dune::MPIHelper::getCommunicator())
#endif
{
#if HAVE_MPI
    cell_interfaces_=std::make_tuple(Interface(ccobj_),Interface(ccobj_),Interface(ccobj_),Interface(ccobj_),Interface(ccobj_));
#endif
    levels_.level_data_ptr = &data;
}

CpGridData::CpGridData(MPIHelper::MPICommunicator comm,  const std::vector<std::shared_ptr<CpGridData>>& data)
    : index_set_(new IndexSet()), local_id_set_(new IdSet(*this)),
      global_id_set_(new LevelGlobalIdSet(local_id_set_, this)), partition_type_indicator_(new PartitionTypeIndicator(*this)),
      ccobj_(comm), use_unique_boundary_ids_(false)
#if HAVE_MPI
    , cell_comm_(comm)
#endif
{
#if HAVE_MPI
    cell_interfaces_=std::make_tuple(Interface(ccobj_),Interface(ccobj_),Interface(ccobj_),Interface(ccobj_),Interface(ccobj_));
#endif
    levels_.level_data_ptr = &data;
}

#if HAVE_MPI
template<class InterfaceMap>
void freeInterfaces(InterfaceMap& map)
{
    typedef typename InterfaceMap::iterator Iter;
    for(Iter i=map.begin(), end=map.end(); i!=end; ++i)
    {
        i->second.first.free();
        i->second.second.free();
    }
}

template<class InterfaceMap>
void freeInterfaces(std::tuple<InterfaceMap,InterfaceMap,InterfaceMap,InterfaceMap,InterfaceMap>&
                    interfaces)
{
    freeInterfaces(std::get<0>(interfaces));
    freeInterfaces(std::get<1>(interfaces));
    freeInterfaces(std::get<2>(interfaces));
    freeInterfaces(std::get<3>(interfaces));
    freeInterfaces(std::get<4>(interfaces));
}
#endif

CpGridData::~CpGridData()
{
#if HAVE_MPI
    // code deactivated, because users cannot access face indices and therefore
    // communication on faces makes no sense!
    //freeInterfaces(face_interfaces_);
    freeInterfaces(point_interfaces_);
#endif
}

void CpGridData::populateGlobalCellIndexSet()
{
#if HAVE_MPI
    auto& cell_indexset = cellIndexSet();
    cell_indexset.beginResize();
    for (int index = 0, end = size(0); index != end ; ++index){
        cell_indexset.add(global_id_set_->id(Entity<0>(*this, EntityRep<0>(index, true))),
                          ParallelIndexSet::LocalIndex(index, AttributeSet::owner, true));
    }
    cell_indexset.endResize();
#endif
}

void CpGridData::computeUniqueBoundaryIds()
{
    // Perhaps we should make available a more comprehensive interface
    // for EntityVariable, so that we don't have to build a separate
    // vector and assign() to unique_boundary_ids_ at the end.
    int num_faces = face_to_cell_.size();
    std::vector<int> ids(num_faces, 0);
    int count = 0;
    for (int i = 0; i < num_faces; ++i) {
        cpgrid::EntityRep<1> face(i, true);
        if (face_to_cell_[face].size() == 1) {
            // It's on the boundary.
            // Important! Since boundary ids run from 1 to n,
            // we use preincrement instead of postincrement below.
            ids[i] = ++count;
        }
    }
    unique_boundary_ids_.assign(ids.begin(), ids.end());
#ifdef VERBOSE
    std::cout << "computeUniqueBoundaryIds() gave all boundary intersections\n"
              << "unique boundaryId()s ranging from 1 to " << count << std::endl;
#endif
}

namespace
{

/// Append the rows of an oriented entity table to another, adding \p offset
/// to the index of every entity referred to. Orientations are kept.
template <int codim_from, int codim_to>
void appendOffsetRows(OrientedEntityTable<codim_from, codim_to>& dst,
                      const OrientedEntityTable<codim_from, codim_to>& src,
                      const int offset)
{
    std::vector<EntityRep<codim_to>> row;
    for (int i = 0; i < src.size(); ++i) {
        const auto src_row = src[EntityRep<codim_from>(i, true)];
        row.clear();
        row.reserve(src_row.size());
        for (int j = 0; j < src_row.size(); ++j) {
            const auto entity = src_row[j];
            row.emplace_back(entity.index() + offset, entity.orientation());
        }
        dst.appendRow(row.begin(), row.end());
    }
}

/// Append the entries of an entity variable to another.
template <class Variable>
void appendEntries(Variable& dst, const Variable& src)
{
    dst.reserve(dst.size() + src.size());
    for (const auto& entry : src) {
        dst.push_back(entry);
    }
}

} // anonymous namespace

void CpGridData::appendDisjointGrid(const CpGridData& other)
{
    // Check everything before modifying anything, so that a failure
    // leaves the grid as it was.
    if ((levels_.level_data_ptr != nullptr && levels_.level_data_ptr->size() > 1) ||
        (other.levels_.level_data_ptr != nullptr && other.levels_.level_data_ptr->size() > 1)) {
        OPM_THROW(std::invalid_argument,
                  "Cannot append grids with local grid refinement.");
    }
    if ((logical_cartesian_size_[0] != other.logical_cartesian_size_[0]) ||
        (logical_cartesian_size_[1] != other.logical_cartesian_size_[1])) {
        OPM_THROW(std::invalid_argument,
                  "Cannot append grids with different logical NX and NY: ("
                  + std::to_string(logical_cartesian_size_[0]) + ", "
                  + std::to_string(logical_cartesian_size_[1]) + ") vs ("
                  + std::to_string(other.logical_cartesian_size_[0]) + ", "
                  + std::to_string(other.logical_cartesian_size_[1]) + ").");
    }
    if (&other == this) {
        OPM_THROW(std::invalid_argument, "Cannot append a grid to itself.");
    }

    const int num_cells = cell_to_face_.size();
    const int num_faces = face_to_cell_.size();
    const int num_points = geomVector<3>().size();

    // The Cartesian index of a cell of the appended grid is shifted by the
    // number of cells in the logical Cartesian grid of this one (not by the
    // number of active cells), such that cell (i,j,k) becomes (i,j,k+NZ).
    const std::size_t cartesian_offset = static_cast<std::size_t>(logical_cartesian_size_[0])
        * logical_cartesian_size_[1] * logical_cartesian_size_[2];
    if (cartesian_offset + static_cast<std::size_t>(other.logical_cartesian_size_[0])
        * other.logical_cartesian_size_[1] * other.logical_cartesian_size_[2]
        > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        OPM_THROW(std::invalid_argument,
                  "The extended logical Cartesian grid is too large to be indexed.");
    }

    // Topology.
    appendOffsetRows(cell_to_face_, other.cell_to_face_, num_faces);
    appendOffsetRows(face_to_cell_, other.face_to_cell_, num_cells);

    std::vector<int> point_row;
    for (const auto& src_row : other.face_to_point_) {
        point_row.assign(src_row.begin(), src_row.end());
        for (auto& p : point_row) {
            p += num_points;
        }
        face_to_point_.appendRow(point_row.begin(), point_row.end());
    }

    cell_to_point_.reserve(cell_to_point_.size() + other.cell_to_point_.size());
    for (auto corners : other.cell_to_point_) {
        for (auto& p : corners) {
            p += num_points;
        }
        cell_to_point_.push_back(corners);
    }

    global_cell_.reserve(global_cell_.size() + other.global_cell_.size());
    for (const int g : other.global_cell_) {
        global_cell_.push_back(g + static_cast<int>(cartesian_offset));
    }

    logical_cartesian_size_[2] += other.logical_cartesian_size_[2];

    face_tag_.reserve(face_tag_.size() + other.face_tag_.size());
    for (const auto tag : other.face_tag_) {
        face_tag_.push_back(tag);
    }

    for (const int cell : other.aquifer_cells_) {
        aquifer_cells_.push_back(cell + num_cells);
    }

    // Retain the internalized zcorn only if both parts have it. The ZCORN
    // layout is such that the values of the second grid directly follow
    // those of the first on the extended Cartesian grid.
    if (!zcorn.empty() && !other.zcorn.empty()) {
        // One allocation and one bulk copy, without vector::insert, for which
        // GCC 14 issues a false -Wstringop-overflow.
        const auto old_size = zcorn.size();
        zcorn.resize(old_size + other.zcorn.size());
        std::ranges::copy(other.zcorn, zcorn.begin() + old_size);
    }
    else {
        zcorn.clear();
    }

    // Geometry. Faces and points hold only values and are copied as they are.
    // Cells refer to their corners by pointer into cell_to_point_, which has
    // just been reallocated, so all the cell geometries are recreated.
    appendEntries(face_normals_, other.face_normals_);
    appendEntries(geometry_.geomVector(std::integral_constant<int, 1>()),
                  other.geometry_.geomVector(std::integral_constant<int, 1>()));
    appendEntries(geometry_.geomVector(std::integral_constant<int, 3>()),
                  other.geometry_.geomVector(std::integral_constant<int, 3>()));

    EntityVariable<Geometry<3, 3>, 0> cell_geometry;
    cell_geometry.reserve(cell_to_point_.size());
    const auto point_geometry = geometry_.pointGeometryPtr();
    const auto add_cell_geometry = [&](const auto& source_cells, const int count, const int first)
    {
        for (int c = 0; c < count; ++c) {
            const auto& geom = source_cells[EntityRep<0>(c, true)];
            cell_geometry.push_back(Geometry<3, 3>(geom.center(), geom.volume(), point_geometry,
                                                   cell_to_point_[first + c].data()));
        }
    };
    add_cell_geometry(geometry_.geomVector(std::integral_constant<int, 0>()), num_cells, 0);
    add_cell_geometry(other.geometry_.geomVector(std::integral_constant<int, 0>()),
                      static_cast<int>(other.cell_to_face_.size()), num_cells);
    geometry_.geomVector(std::integral_constant<int, 0>()) = std::move(cell_geometry);

    computeUniqueBoundaryIds();
    index_set_ = std::make_unique<IndexSet>(cell_to_face_.size(), geomVector<3>().size());

#if HAVE_MPI
    // The index set of the cells of the global grid has to hold all the cells, as
    // the interfaces used to distribute the grid are made from it.
    cellIndexSet() = ParallelIndexSet();
    populateGlobalCellIndexSet();
#endif
}

void CpGridData::appendNncFaces(const std::vector<std::pair<int, int>>& cell_pairs)
{
    if (cell_pairs.empty()) {
        return;
    }

    const int num_cells = cell_to_face_.size();
    // The one-based (I,J,K) of a cell, to name the cell in the messages.
    const auto ijk = [this](const int cell)
    {
        const auto cartesian = static_cast<std::size_t>(global_cell_[cell]);
        const auto nx = static_cast<std::size_t>(logical_cartesian_size_[0]);
        const auto ny = static_cast<std::size_t>(logical_cartesian_size_[1]);
        return "(" + std::to_string(cartesian % nx + 1) + ","
            + std::to_string((cartesian / nx) % ny + 1) + ","
            + std::to_string(cartesian / (nx * ny) + 1) + ")";
    };
    for (const auto& [c1, c2] : cell_pairs) {
        if (c1 < 0 || c2 < 0 || c1 >= num_cells || c2 >= num_cells) {
            OPM_THROW(std::invalid_argument,
                      "Invalid NNC between the cells with compressed indices " + std::to_string(c1)
                      + " and " + std::to_string(c2) + " in a grid with " + std::to_string(num_cells)
                      + " cells.");
        }
        if (c1 == c2) {
            OPM_THROW(std::invalid_argument,
                      "Invalid NNC from the cell " + ijk(c1) + " to itself. Cells are given by "
                      "their one-based (I,J,K).");
        }
    }

    // New face-to-cell table: the NNC faces, then the existing faces. The
    // cell-to-face table is then the inverse relation, as when processing
    // the Eclipse format, and lists the faces of each cell in increasing order.
    OrientedEntityTable<1, 0> face_to_cell;
    EntityRep<0> cells[2];
    for (const auto& [c1, c2] : cell_pairs) {
        cells[0].setValue(c1, true);
        cells[1].setValue(c2, false);
        if (cells[1] < cells[0]) {
            std::swap(cells[0], cells[1]);
        }
        face_to_cell.appendRow(cells, cells + 2);
    }
    appendOffsetRows(face_to_cell, face_to_cell_, 0);

    const auto cell_to_face = face_to_cell.makeInverseRelation();

    // The NNC faces have no points.
    Opm::SparseTable<int> face_to_point;
    const std::vector<int> no_points;
    for (std::size_t i = 0; i < cell_pairs.size(); ++i) {
        face_to_point.appendRow(no_points.begin(), no_points.end());
    }
    for (const auto& row : face_to_point_) {
        face_to_point.appendRow(row.begin(), row.end());
    }

    // As for NNC faces from the Eclipse format: unit area, and the normal
    // and centroid are not defined.
    const PointType undefined(-1e100);
    std::vector<face_tag> tags(cell_pairs.size(), NNC_FACE);
    tags.insert(tags.end(), face_tag_.begin(), face_tag_.end());

    std::vector<PointType> normals(cell_pairs.size(), undefined);
    normals.insert(normals.end(), face_normals_.begin(), face_normals_.end());

    auto& face_geometry = geometry_.geomVector(std::integral_constant<int, 1>());
    std::vector<Geometry<2, 3>> geometries(cell_pairs.size(), Geometry<2, 3>(undefined, 1.0));
    geometries.insert(geometries.end(), face_geometry.begin(), face_geometry.end());

    face_to_cell_ = std::move(face_to_cell);
    cell_to_face_ = std::move(cell_to_face);
    face_to_point_ = std::move(face_to_point);
    face_tag_.assign(tags.begin(), tags.end());
    face_normals_.assign(normals.begin(), normals.end());
    face_geometry.assign(geometries.begin(), geometries.end());

    computeUniqueBoundaryIds();
}

int CpGridData::size(int codim) const
{
    switch (codim) {
    case 0: return cell_to_face_.size();
    case 1: return 0;
    case 2: return 0;
    case 3: return geomVector<3>().size();
    default: return 0;
    }
}

#if HAVE_MPI

// A functor that counts existent entries and renumbers them.
struct CountExistent
{
    CountExistent() : count() {}

    void operator()(const int i)
    {
        if(i < EntityRep<0>::InvalidIndex)
            count++;
    }
    int count;
};

struct AssignAndIncrement
{
    AssignAndIncrement() : i_(){}
    void operator()(int& val){ if(val<EntityRep<0>::InvalidIndex) val=i_++; }
    int i_;
} assigner;

template<class T>
struct GetRowType
{};

template<class T>
struct GetRowType<Opm::SparseTable<T> >
{
    typedef typename Opm::SparseTable<T>::row_type type;
};
template<class E, class A>
struct GetRowType<std::vector<E,A> >
{
    typedef typename std::vector<E,A>::value_type type;
};

PartitionType getPartitionType(const PartitionTypeIndicator& p, const EntityRep<1>& f,
                               const CpGridData&)
{
    return p.getPartitionType(f);
}

PartitionType getPartitionType(const PartitionTypeIndicator& p, int i,
                               const CpGridData& grid)
{
    return p.getPartitionType(Entity<3>(grid, i, true));
}

int getIndex(const EntityRep<1>& f)
{
    return f.index();
}

int getIndex(int i)
{
    return i;
}

template<class C>
struct DefaultContainerHandle
{
    using DataType = typename C::value_type;

    DefaultContainerHandle(const C& gatherCont, C& scatterCont)
        : gatherCont_(gatherCont), scatterCont_(scatterCont)
    {}
    bool fixedSize(std::size_t, std::size_t)
    {
        return true;
    }
    bool contains(std::size_t, std::size_t codim)
    {
        return codim == 0;
    }
    template<class T>
    std::size_t size(const T&)
    {
        return 1;
    }
    template<class B, class T>
    void gather(B& buffer, const T& t)
    {
        buffer.write(gatherCont_[t.index()]);
    }
    template<class B, class T>
    void scatter(B& buffer, const T& t, std::size_t)
    {
        buffer.read(scatterCont_[t.index()]);
    }
private:
    const C& gatherCont_;
    C& scatterCont_;
};

/// \brief Handle for face tag, normal and boundary id
struct FaceTagNormalBIdHandle
{
    using DataType = std::tuple<face_tag,FieldVector<double, 3>,int>;
    using TagContainer = EntityVariable<enum face_tag, 1>;
    using BIdContainer = EntityVariable<int, 1>;
    using NormalContainer = SignedEntityVariable<FieldVector<double, 3>, 1>;

    FaceTagNormalBIdHandle(const TagContainer& gatherTags, const NormalContainer& gatherNormals, const BIdContainer& gatherBIds,
                           TagContainer& scatterTags,  NormalContainer& scatterNormals, BIdContainer& scatterBIds)
        : gatherTags_(gatherTags), gatherNormals_(gatherNormals), gatherBIds_(gatherBIds),
          scatterTags_(scatterTags), scatterNormals_(scatterNormals), scatterBIds_(scatterBIds)
    {}
    bool fixedsize(int, int)
    {
        return true;
    }
    bool contains(std::size_t dim, std::size_t codim)
    {
        return dim==3 && codim == 1;
    }
    template<class T>
    std::size_t size(const T&)
    {
        return 1;
    }
    template<class B, class T>
    void gather(B& buffer, const T& t)
    {
        if ( t.orientation() )
        {
            buffer.write(DataType(gatherTags_[t], gatherNormals_[t],
                                  gatherBIds_[t]));
        }
        else
        {
            auto normal = -gatherNormals_[t];
            buffer.write(DataType(gatherTags_[t], normal,
                                  gatherBIds_[t]));
        }
    }
    template<class B, class T>
    void scatter(B& buffer, T& t, std::size_t )
    {
        DataType tmp;
        buffer.read(tmp);
        scatterTags_[t]=std::get<0>(tmp);
        scatterNormals_.set(t.index(), std::get<1>(tmp));
        scatterBIds_[t] = std::get<2>(tmp);
    }
private:
    const TagContainer& gatherTags_;
    const NormalContainer& gatherNormals_;
    const BIdContainer& gatherBIds_;
    TagContainer& scatterTags_;
    NormalContainer& scatterNormals_;
    BIdContainer& scatterBIds_;
};
/// \brief Handle for face tag, normal and boundary id
struct FaceTagNormalHandle
{
    using DataType = std::tuple<face_tag,FieldVector<double, 3> >;
    using TagContainer = EntityVariable<enum face_tag, 1>;
    using NormalContainer = SignedEntityVariable<FieldVector<double, 3>, 1>;

    FaceTagNormalHandle(const TagContainer& gatherTags, const NormalContainer& gatherNormals,
                        TagContainer& scatterTags,  NormalContainer& scatterNormals)
        : gatherTags_(gatherTags), gatherNormals_(gatherNormals),
          scatterTags_(scatterTags), scatterNormals_(scatterNormals)
    {}
    bool fixedsize(int, int)
    {
        return true;
    }
    bool contains(std::size_t dim, std::size_t codim)
    {
        return dim==3 && codim == 1;
    }
    template<class T>
    std::size_t size(const T&)
    {
        return 1; // one DataType (tag + normal) per face
    }
    template<class B, class T>
    void gather(B& buffer, const T& t)
    {
        if ( t.orientation() )
        {
            buffer.write(std::make_tuple(gatherTags_[t], gatherNormals_[t]));
        }
        else
        {
            auto normal = - gatherNormals_[t];
            buffer.write(std::make_tuple(gatherTags_[t], normal));
        }
    }
    template<class B, class T>
    void scatter(B& buffer, T& t, std::size_t )
    {
        DataType tmp;
        buffer.read(tmp);
        scatterTags_[t]=std::get<0>(tmp);
        scatterNormals_.set(t.index(), std::get<1>(tmp));
    }
private:
    const TagContainer& gatherTags_;
    const NormalContainer& gatherNormals_;
    TagContainer& scatterTags_;
    NormalContainer& scatterNormals_;
};
struct PointGeometryHandle
{
    using DataType = double;
    using Container = EntityVariable<cpgrid::Geometry<0, 3>, 3>;

    PointGeometryHandle(const Container& gatherCont, Container& scatterCont)
        : gatherPoints_(gatherCont), scatterPoints_(scatterCont)
    {}
    bool fixedSize(int, int)
    {
        return true;
    }
    bool contains(std::size_t dim, std::size_t codim)
    {
        return dim==3 && codim == 3;
    }
    template<class T>
    std::size_t size(const T&)
    {
        return 3;
    }
    template<class B, class T>
    typename std::enable_if<T::codimension != 3, void>::type
    gather(B&, const T&)
    {
        OPM_THROW(std::logic_error, "This should never throw!");
    }
    template<class B>
    void gather(B& buffer, const EntityRep<3>& t)
    {
        auto& geom = gatherPoints_[t];
        for (int i = 0; i < 3; i++)
            buffer.write(geom.center()[i]);
    }
    template<class B, class T>
    typename std::enable_if<T::codimension != 3, void>::type
    scatter(B&, const T&, std::size_t )
    {
        OPM_THROW(std::logic_error, "This should never throw!");
    }
    template<class B>
    void scatter(B& buffer, const EntityRep<3>& t, std::size_t )
    {
        using Vector = typename Geometry<0, 3>::GlobalCoordinate;
        Vector pos;

        for (int i = 0; i < 3; i++)
            buffer.read(pos[i]);
        scatterPoints_[t] = Geometry<0, 3>(pos);
    }
private:
    const Container& gatherPoints_;
    Container& scatterPoints_;
};

struct FaceGeometryHandle
{
    using DataType = double;
    using Geom = Geometry<2, 3>;
    using Container = EntityVariable<Geom, 1>;

    FaceGeometryHandle(const Container& gatherCont, Container& scatterCont)
        : gatherPoints_(gatherCont), scatterPoints_(scatterCont)
    {}
    bool fixedsize(int, int)
    {
        return true;
    }
    bool contains(std::size_t dim, std::size_t codim)
    {
        return dim==3 && codim == 1;
    }
    template<class T>
    std::size_t size(const T&)
    {
        return 4; // 3 coordinates + 1 volume
    }
    template<class B, class T>
    void gather(B& buffer, const T& t)
    {
        auto& geom = gatherPoints_[t];
        for (int i = 0; i < 3; i++)
            buffer.write(geom.center()[i]);
        buffer.write(geom.volume());
    }
    template<class B, class T>
    void scatter(B& buffer, const T& t, std::size_t )
    {
        using Vector = typename Geom::GlobalCoordinate;
        Vector pos;
        double vol;

        for (int i = 0; i < 3; i++)
            buffer.read(pos[i]);

        buffer.read(vol);
        scatterPoints_[t] = Geom(pos, vol);
    }
private:
    const Container& gatherPoints_;
    Container& scatterPoints_;
};

struct CellGeometryHandle
{
    using DataType = double;
    using Geom = Geometry<3, 3>;
    using Container = EntityVariable<Geom, 0>;

    CellGeometryHandle(const Container& gatherCont, Container& scatterCont,
                       const std::vector<int>& gatherAquiferCells,
                       std::vector<int>& scatterAquiferCells,
                       std::shared_ptr<const EntityVariable<cpgrid::Geometry<0, 3>, 3>> pointGeom,
                       const std::vector< std::array<int,8> >& cell2Points)
        : gatherCont_(gatherCont), scatterCont_(scatterCont),
          gatherAquiferCells_(gatherAquiferCells),scatterAquiferCells_(scatterAquiferCells),
          pointGeom_(std::move(pointGeom)), cell2Points_(cell2Points)
    {}

    ~CellGeometryHandle()
    {
        std::ranges::sort(scatterAquiferCells_);
    }

    bool fixedSize(int, int)
    {
        return true;
    }
    bool contains(std::size_t dim, std::size_t codim)
    {
        return dim==3 && codim == 0;
    }
    template<class T>
    std::size_t size(const T&)
    {
        return 5; // 3 coordinates + 1 volume + 1for indicating aquifer cells (1/0)
    }
    template<class B, class T>
    typename std::enable_if<T::codimension != 0, void>::type
    gather(B&, const T&)
    {
        OPM_THROW(std::logic_error, "This should never throw!");
    }
    template<class B>
    void gather(B& buffer, const EntityRep<0>& t)
    {
        auto& geom = gatherCont_[t];
        for (int i = 0; i < 3; i++)
            buffer.write(geom.center()[i]);
        buffer.write(geom.volume());
        auto aquiferCell = std::lower_bound(gatherAquiferCells_.begin(),
                                            gatherAquiferCells_.end(), t.index());
        double isAquifer = (aquiferCell != gatherAquiferCells_.end() && *aquiferCell == t.index()) ? 1.0 : 0.0;
        buffer.write(isAquifer);
    }
    template<class B, class T>
    typename std::enable_if<T::codimension != 0, void>::type
    scatter(B&, const T&, std::size_t)
    {
        OPM_THROW(std::logic_error, "This should never throw!");
    }
    template<class B>
    void scatter(B& buffer, const EntityRep<0>& t, std::size_t )
    {
        using Vector = typename Geom::GlobalCoordinate;
        Vector pos;
        double vol;

        for (int i = 0; i < 3; i++)
            buffer.read(pos[i]);

        buffer.read(vol);
        scatterCont_[t] = Geom(pos, vol, pointGeom_, cell2Points_[t.index()].data());
        double isAquifer;
        buffer.read(isAquifer);
        if (isAquifer == 1.0)
        {
            scatterAquiferCells_.push_back(t.index());
        }
    }
private:
    const Container& gatherCont_;
    Container& scatterCont_;
    const std::vector<int>& gatherAquiferCells_;
    std::vector<int>& scatterAquiferCells_;
    std::shared_ptr<const EntityVariable<cpgrid::Geometry<0, 3>, 3>> pointGeom_;
    const std::vector< std::array<int,8> >& cell2Points_;
};

struct Cell2PointsDataHandle
{
    using DataType = int;
    using Vector = std::vector<std::array<int,8> >;
    Cell2PointsDataHandle(const Vector& globalCell2Points,
                          const LevelGlobalIdSet& globalIds,
                          const std::vector<std::set<int> >& globalAdditionalPointIds,
                          Vector& localCell2Points,
                          std::vector<int>& flatGlobalPoints,
                          std::vector<std::set<int> >& additionalPointIds)
        : globalCell2Points_(globalCell2Points), globalIds_(globalIds), globalAdditionalPointIds_(globalAdditionalPointIds),
          localCell2Points_(localCell2Points), flatGlobalPoints_(flatGlobalPoints), additionalPointIds_(additionalPointIds)
    {}
    bool fixedSize(int, int)
    {
        return false;
    }
    bool contains(std::size_t dim, std::size_t codim)
    {
        return dim==3 && codim == 0;
    }
    template<class T>
    std::size_t size(const T& t)
    {
        return 8+globalAdditionalPointIds_[t.index()].size();
    }
    template<class B, class T>
    void gather(B& buffer, const T& t)
    {
        std::size_t i = t.index();
        assert(i < globalCell2Points_.size());
        const auto& points = globalCell2Points_[i];
        std::ranges::for_each(points,
                              [&buffer, this](const int& point)
                              { buffer.write(globalIds_.idLevelZero(EntityRep<3>(point, true))); });
        for (const auto& point: globalAdditionalPointIds_[i])
        {
            buffer.write(point);
        }
    }
    template<class B, class T>
    void scatter(B& buffer, const T& t, std::size_t s)
    {
        auto i = t.index();
        auto& points = localCell2Points_[i];
        std::ranges::for_each(points,
                              [&buffer, this](int& point)
                              {
                                  buffer.read(point);
                                  this->flatGlobalPoints_.push_back(point);
                              });
        for (std::size_t p = 8; p < s; ++p)
        {
            int pi{};
            buffer.read(pi);
            this->flatGlobalPoints_.push_back(pi);
            additionalPointIds_[i].insert(pi);
        }
    }
private:
    const Vector& globalCell2Points_;
    const LevelGlobalIdSet& globalIds_;
    const std::vector<std::set<int> >& globalAdditionalPointIds_;
    Vector& localCell2Points_;
    std::vector<int>& flatGlobalPoints_;
    std::vector<std::set<int> >& additionalPointIds_;
};

template<class Table, int from>
struct RowSizeDataHandle
{
    using DataType = int;
    RowSizeDataHandle(const Table& global,
                      std::vector<int>& noEntries)
        : global_(global), noEntries_(noEntries)
    {}
    bool fixedSize(int, int)
    {
        return true;
    }
    template<class T>
    std::size_t size(const T&)
    {
        return 1;
    }
    bool contains(std::size_t dim, std::size_t codim)
    {
        return dim==3 && codim == from;
    }
    template<class B, class T>
    typename std::enable_if<T::codimension != from, void>::type
    gather(B&, const T&)
    {
        OPM_THROW(std::logic_error, "This should never throw. Only available for other codims.");
    }
    template<class B>
    void gather(B& buffer, const EntityRep<from>& t)
    {
        buffer.write(global_.rowSize(t));
    }
    template<class B, class T>
    void scatter(B& buffer, const T& t, std::size_t)
    {
        buffer.read(noEntries_[t.index()]);
    }
private:
    const Table& global_;
    std::vector<int>& noEntries_;
};

template<int from>
struct SparseTableEntity
{
    explicit SparseTableEntity(const Opm::SparseTable<int>& table)
        : table_(table)
    {}
    int rowSize(const EntityRep<from>& index) const
    {
        return table_.rowSize(index.index());
    }
private:
    const Opm::SparseTable<int>& table_;
};

struct SparseTableDataHandle
{
    using Table = Opm::SparseTable<int>;
    using DataType = int;
    static constexpr int from = 1;
    SparseTableDataHandle(const Table& global,
                          const LevelGlobalIdSet& globalIds,
                          Table& local,
                          const std::map<int,int>& global2Local)
        : global_(global), globalIds_(globalIds), local_(local), global2Local_(global2Local)
    {}
    bool fixedSize(int, int)
    {
        return false;
    }
    bool contains(std::size_t dim, std::size_t codim)
    {
        return dim==3 && codim == from;
    }
    template<class T>
    std::size_t size(const T& t)
    {
        return global_.rowSize(t.index());
    }
    template<class B, class T>
    void gather(B& buffer, const T& t)
    {
        const auto& entries = global_[t.index()];
        std::ranges::for_each(entries,
                              [&buffer, this](const DataType& i)
                              { buffer.write(globalIds_.idLevelZero(EntityRep<3>(i, true))); });
    }
    template<class B, class T>
    void scatter(B& buffer, const T& t, std::size_t )
    {
        const auto& entries = local_[t.index()];
        for (auto&& point : entries)
        {
            int i{};
            buffer.read(i);
            if ( point != EntityRep<3>::InvalidIndex )
            {
                // face already processed
                continue;
            }
            auto candidate = global2Local_.find(i);
            assert(candidate != global2Local_.end());
            point = candidate->second;
        }
    }
private:
    const Table& global_;
    const LevelGlobalIdSet& globalIds_;
    Table& local_;
    const std::map<int,int>& global2Local_;
};

template<class IdSet, int from, int to>
struct OrientedEntityTableDataHandle
{
    using DataType = int;
    using Table = OrientedEntityTable<from, to>;
    using ToEntity = typename Table::ToType;
    using FromEntity = typename Table::FromType;
    OrientedEntityTableDataHandle(const Table& global, Table& local,
                                  const IdSet* globalIds = nullptr)
        : global_(global), local_(local), globalIds_(globalIds)
    {}
    bool fixedSize(int, int)
    {
        return false;
    }
    bool contains(std::size_t dim, std::size_t codim)
    {
        return dim==3 && codim == from;
    }
    template<class T>
    typename std::enable_if<T::codimension != 0, std::size_t>::type
    size(const T&)
    {
        OPM_THROW(std::logic_error, "This should never throw!");
        return 0;
    }
    std::size_t size(const FromEntity& t)
    {
        return global_.rowSize(t);
    }
    template<class B, class T>
    typename std::enable_if<T::codimension != 0, void>::type
    gather(B&, const T&)
    {
        OPM_THROW(std::logic_error, "This should never throw!");
    }
    template<class B>
    void gather(B& buffer, const FromEntity& t)
    {
        const auto& entries = global_[t];
        if (globalIds_)
        {
            std::ranges::for_each(entries,
                                  [&buffer, this](const ToEntity& i)
                                  {
                                      int id = globalIds_->idLevelZero(i);
                                      if (!i.orientation()) {
                                          id = ~id;
                                      }
                                      buffer.write(id);
                                  });
        }
        else
        {
            std::ranges::for_each(entries,
                                  [&buffer](const ToEntity& i)
                                  { buffer.write(i.signedIndex()); });
        }
    }
    template<class B, class T>
    typename std::enable_if<T::codimension != 0, void>::type
    scatter(B&, const T&, std::size_t)
    {
        OPM_THROW(std::logic_error, "This should never throw!");
    }
protected:
    const Table& global_;
    Table& local_;
    const IdSet* globalIds_;
};

class C2FDataHandle
    : public OrientedEntityTableDataHandle<LevelGlobalIdSet,0,1>
{
public:
    C2FDataHandle(const Table& global, const LevelGlobalIdSet& globalIds, Table& local,
                  std::vector<int>& unsignedGlobalFaceIds)
        : OrientedEntityTableDataHandle<LevelGlobalIdSet,0,1>(global, local, &globalIds),
          unsignedGlobalFaceIds_(unsignedGlobalFaceIds)
    {}
    template<class B>
    void scatter(B& buffer, const FromEntity& t, std::size_t)
    {
        auto entries = local_.row(t);
        int i{};
        for (auto&& entry : entries)
        {
            buffer.read(i);
            if ( i < 0 )
            {
                entry = ToEntity(~i, false);
                unsignedGlobalFaceIds_.push_back(~i);
            }
            else
            {
                entry = ToEntity(i, true);
                unsignedGlobalFaceIds_.push_back(i);
            }
        }
    }
    template<class B, class T>
    typename std::enable_if<T::codimension != 0, void>::type
    scatter(B&, const T&, std::size_t)
    {
        OPM_THROW(std::logic_error, "This should never throw!");
    }
private:
    std::vector<int>& unsignedGlobalFaceIds_;
};

template<class IndexSet>
struct IndexSet2IdSet
{
    explicit IndexSet2IdSet(const IndexSet& indexSet)
    {
        map_.resize(indexSet.size());
        for (const auto& entry: indexSet)
            map_[entry.local()] = entry.global();
    }

    template<int dim>
    int idLevelZero(const EntityRep<dim>& t) const
    {
        return map_[t.index()];
    }

    std::vector<int> map_;
};

template<class IndexSet>
class F2CDataHandle
    : public OrientedEntityTableDataHandle<IndexSet2IdSet<IndexSet>,1,0>
{
public:
    using Table = typename OrientedEntityTableDataHandle<IndexSet2IdSet<IndexSet>,1,0>::Table;
    using FromEntity = typename OrientedEntityTableDataHandle<IndexSet2IdSet<IndexSet>,1,0>::FromEntity;
    using ToEntity = typename OrientedEntityTableDataHandle<IndexSet2IdSet<IndexSet>,1,0>::ToEntity;

    F2CDataHandle(const Table& global, Table& local,
                  const IndexSet2IdSet<IndexSet>& gatherLocal2Global,
                  const IndexSet& global2Local)
        : OrientedEntityTableDataHandle<IndexSet2IdSet<IndexSet>,1,0>(global, local, &gatherLocal2Global),
          global2Local_(global2Local)
    {}
    template<class B>
    void scatter(B& buffer, const FromEntity& t, std::size_t )
    {
        auto entries = this->local_.row(t);
        int i{};
        for (auto&& entry : entries)
        {
            buffer.read(i);
            if (entry.isValid())
            {
                // face already processed, continue to save map lookup
                continue;
            }
            bool orientation = true;
            if ( i < 0 )
            {
                i = ~i;
                orientation = false;
            }
            using IndexPair = typename IndexSet::IndexPair;
            auto candidate = std::lower_bound(global2Local_.begin(), global2Local_.end(),
                                              IndexPair(i),
                                              [](const IndexPair& p1,
                                                 const IndexPair& p2){
                                                  return p1.global() < p2.global();});
            if (candidate == global2Local_.end() || i != candidate->global())
            {
                // mark cell as being stored elsewhere
                i = ToEntity::InvalidIndex;
            }
            else
            {
                i = candidate->local();
            }
            entry = ToEntity(i, orientation);
        }
    }
private:
    const IndexSet& global2Local_;
};

template<class T>
struct AttributeDataHandle
{
    typedef std::pair<int,char> DataType;

    AttributeDataHandle(int rank, const PartitionTypeIndicator& indicator,
                        std::vector<std::map<int, char> >& vals,
                        const T& cell_to_entity,
                        const CpGridData& grid)
        : rank_(rank), indicator_(indicator), vals_(vals),
          c2e_(cell_to_entity), grid_(grid)
    {}

    bool fixedSize()
    {
        return true;
    }
    std::size_t size(std::size_t i)
    {
        return c2e_[i].size();
    }
    template<class B>
    void gather(B& buffer, std::size_t i)
    {
        typedef typename GetRowType<T>::type::const_iterator RowIter;
        for(RowIter f=c2e_[i].begin(), fend=c2e_[i].end();
            f!=fend; ++f)
        {
            char t=getPartitionType(indicator_, *f, grid_);
            buffer.write(std::make_pair(rank_, t));
        }
    }

    template<class B>
    void scatter(B& buffer, std::size_t i, std::size_t s)
    {
        typedef typename GetRowType<T>::type::const_iterator RowIter;
        for(RowIter f=c2e_[i].begin(), fend=c2e_[i].end();
            f!=fend; ++f, --s)
        {
            std::pair<int,char> rank_attr;
            buffer.read(rank_attr);
            vals_[getIndex(*f)].insert(rank_attr);
        }
    }
    int rank_;
    const PartitionTypeIndicator& indicator_;
    std::vector<std::map<int, char> >& vals_;
    const T& c2e_;
    const CpGridData& grid_;
};

// Partition types of every point of a cell, walked face by face on the fly, so no
// cell-to-point table is built.  Each entry carries the point's global id, and the
// receiver keeps the entries of the points it holds, found by that id: two ranks can
// hold a shared cell with different points (a refinement done after load balancing
// splits the cell's faces on one rank only), so the entries are not paired by position.
// A point is matched only where the ranks that hold it agree on its id.  Two ranks that
// hold a cell both hold its eight corners, however its neighbours are refined: a corner of
// this rank that the sender does not list has another id there, and is left out.
struct CellPointAttributeDataHandle
{
    using IdType = LevelGlobalIdSet::IdType;

    struct DataType
    {
        IdType id;
        int rank;
        char partitionType;
    };

    CellPointAttributeDataHandle(int rank, const PartitionTypeIndicator& indicator,
                                 std::vector<std::map<int, char> >& vals,
                                 const OrientedEntityTable<0, 1>& cell_to_face,
                                 const Opm::SparseTable<int>& face_to_point,
                                 const std::vector<IdType>& point_ids,
                                 const std::unordered_map<IdType, int>& point_of_id,
                                 std::set<int>& points_left_out,
                                 const CpGridData& grid)
        : rank_(rank), indicator_(indicator), vals_(vals),
          c2f_(cell_to_face), f2p_(face_to_point),
          point_ids_(point_ids), point_of_id_(point_of_id),
          points_left_out_(points_left_out), grid_(grid)
    {}

    bool fixedSize()
    {
        return false;
    }
    std::size_t size(std::size_t i)
    {
        std::size_t n = 0;
        forEachUniquePoint(i, [&n](int) { ++n; });
        return n;
    }
    template<class B>
    void gather(B& buffer, std::size_t i)
    {
        forEachUniquePoint(i, [&](int p)
        { buffer.write(DataType{point_ids_[p], rank_, char(getPartitionType(indicator_, p, grid_))}); });
    }
    // n is the number of entries the sender wrote for the cell. An entry whose id names
    // no point of this rank is skipped: this rank does not hold the point, or holds it
    // under another id.
    template<class B>
    void scatter(B& buffer, std::size_t i, std::size_t n)
    {
        sentIds_.clear();
        for (std::size_t k = 0; k < n; ++k) {
            DataType entry{};
            buffer.read(entry);
            sentIds_.push_back(entry.id);
            const auto point = point_of_id_.find(entry.id);
            if (point != point_of_id_.end()) {
                vals_[point->second].insert(std::make_pair(entry.rank, entry.partitionType));
            }
        }
        for (const int corner : grid_.cellToPoint(i)) {
            if (std::ranges::find(sentIds_, point_ids_[corner]) == sentIds_.end()) {
                points_left_out_.insert(corner);
            }
        }
    }

private:
    // A point of the cell lies on several of its faces (each corner of a hexahedron on
    // three); visit each point once, so that it is sent once per cell.
    template<class F>
    void forEachUniquePoint(std::size_t cell, F&& visit)
    {
        seenPoints_.clear();

        for (const auto& face : c2f_[EntityRep<0>(cell, true)]) {
            for (const int point : f2p_[face.index()]) {
                if (std::ranges::find(seenPoints_, point) == seenPoints_.end()) {
                    seenPoints_.push_back(point);
                    visit(point);
                }
            }
        }
    }

    int rank_;
    const PartitionTypeIndicator& indicator_;
    std::vector<std::map<int, char> >& vals_;
    const OrientedEntityTable<0, 1>& c2f_;
    const Opm::SparseTable<int>& f2p_;
    const std::vector<IdType>& point_ids_;
    const std::unordered_map<IdType, int>& point_of_id_;
    std::set<int>& points_left_out_;
    const CpGridData& grid_;
    std::vector<int> seenPoints_;
    std::vector<IdType> sentIds_;
};

template<class T, class Functor, class FromSet, class ToSet>
struct InterfaceFunctor
{
    explicit InterfaceFunctor(std::map<int,std::pair<T,T> >& m)
        : map_(m)
    {}
    void operator()(int rank, std::size_t index, PartitionType mine, PartitionType other)
    {
        if(from.contains(mine) && to.contains(other))
            func(map_[rank].first, index);
        if(from.contains(other) && to.contains(mine))
            func(map_[rank].second, index);
    }
    std::map<int,std::pair<T,T> >& map_;
    FromSet from;
    ToSet   to;
    Functor func;
};

struct InterfaceIncrementor
{
    template<class T>
    void operator()(T& t, std::size_t)
    {
        ++t;
    }
};

struct InterfaceAdder
{
    void operator()(InterfaceInformation& info, std::size_t index)
    {
        info.add(index);
    }
};

template<class Tuple>
struct InterfaceTupleFunctor
{
    explicit InterfaceTupleFunctor(Tuple& t)
        : t_(t)
    {}

    void operator()(int rank, std::size_t index, PartitionType mine, PartitionType other)
    {
        std::get<0>(t_)(rank, index, mine, other);
        std::get<1>(t_)(rank, index, mine, other);
        std::get<2>(t_)(rank, index, mine, other);
        std::get<3>(t_)(rank, index, mine, other);
        std::get<4>(t_)(rank, index, mine, other);
    }
    Tuple& t_;
};

struct Converter
{
    typedef EnumItem<PartitionType, InteriorEntity> Interior;
    typedef EnumItem<PartitionType, BorderEntity> Border;
    typedef EnumItem<PartitionType, OverlapEntity> Overlap;
    typedef EnumItem<PartitionType, FrontEntity> Front;
    typedef Combine<Interior,Border> InteriorBorder;
    typedef Combine<Overlap,Front> OverlapFront;

    typedef std::tuple<InteriorBorder, InteriorBorder,        Overlap     , Overlap,
                       AllSet<PartitionType> > SourceTuple;
    typedef std::tuple<InteriorBorder, AllSet<PartitionType>, OverlapFront, AllSet<PartitionType>,
                       AllSet<PartitionType> > DestinationTuple;
};

/**
 * \brief Reserves space for an interface.
 * \tparam i The index of the interface.
 * \param sizes A vector with the sizes of the interface for each neighboring rank.
 * \param interface The communication interfaces.
 */
template<std::size_t i, class InterfaceMap>
void reserve(const std::vector<std::map<int,std::pair<std::size_t,std::size_t> > >& sizes,
             std::tuple<InterfaceMap,InterfaceMap,InterfaceMap,InterfaceMap,InterfaceMap>&
             interfaces)
{
    typedef typename std::map<int,std::pair<std::size_t,std::size_t> >::const_iterator Iter;
    const std::map<int,std::pair<std::size_t,std::size_t> >& sizeMap=sizes[i];
    InterfaceMap& interfaceMap=std::get<i>(interfaces);

    for(Iter iter=sizeMap.begin(), end =sizeMap.end(); iter!=end; ++iter)
    {
        std::pair<InterfaceInformation,InterfaceInformation>& interface=interfaceMap[iter->first];
        interface.first.reserve(iter->second.first);
        interface.second.reserve(iter->second.second);
    }
}

/**
 * \brief Reserves space for the interfaces.
 * \param sizes A vector with the sizes of the interface for each neighboring rank.
 * \param interface The communication interfaces.
 */
template<class InterfaceMap>
void reserve(const std::vector<std::map<int,std::pair<std::size_t,std::size_t> > >& sizes,
             std::tuple<InterfaceMap,InterfaceMap,InterfaceMap,InterfaceMap,InterfaceMap>&
             interfaces)
{
    reserve<0>(sizes, interfaces);
    reserve<1>(sizes, interfaces);
    reserve<2>(sizes, interfaces);
    reserve<3>(sizes, interfaces);
    reserve<4>(sizes, interfaces);
}

/**
 * \brief A functor that calculates the size of the interface.
 * \tparam i The indentifier of the interface.
 */
template<std::size_t i>
struct SizeFunctor :
        public InterfaceFunctor<std::size_t, InterfaceIncrementor,
                                typename std::tuple_element<i,typename Converter::SourceTuple>::type,
                                typename std::tuple_element<i,typename Converter::DestinationTuple>::type>
{
    typedef InterfaceFunctor<std::size_t, InterfaceIncrementor,
                             typename std::tuple_element<i,typename Converter::SourceTuple>::type,
                             typename std::tuple_element<i,typename Converter::DestinationTuple>::type>
    Base;
    explicit SizeFunctor(std::map<int,std::pair<std::size_t,std::size_t> >& m)
        : Base(m)
    {}
};

/**
 * \brief A functor that adds indices to the interface.
 * \tparam i The indentifier of the interface.
 */
template<std::size_t i>
struct AddFunctor :
        public InterfaceFunctor<InterfaceInformation, InterfaceAdder,
                                typename std::tuple_element<i,typename Converter::SourceTuple>::type,
                                typename std::tuple_element<i,typename Converter::DestinationTuple>::type>
{
    typedef InterfaceFunctor<InterfaceInformation, InterfaceAdder,
                             typename std::tuple_element<i,typename Converter::SourceTuple>::type,
                             typename std::tuple_element<i,typename Converter::DestinationTuple>::type>
    Base;
    explicit AddFunctor(std::map<int,std::pair<InterfaceInformation,InterfaceInformation> >& m)
        : Base(m)
    {}
};

class FacePartitionTypeIterator
{
public:
    explicit FacePartitionTypeIterator(const PartitionTypeIndicator* part)
        : indicator_(part), index_()
    {}
    void operator++()
    {
        ++index_;
    }
    PartitionType operator*()
    {
        return indicator_->getFacePartitionType(index_);
    }
private:
    const PartitionTypeIndicator* indicator_;
    int index_;
};

/**
 * \brief Applies a functor the each pair of the interface.
 * \tparam Functor The type of the functor to apply.
 * \param attributes[in] A vector that contains for each index a map from other
 * process ranks to the attribute there.
 * \param my_attributes[in] A vector with the attributes of each index on this process.
 * \param func The functor.
 */
template<class Functor, class T>
void iterate_over_attributes(std::vector<std::map<int,char> >& attributes,
                             T my_attribute_iter, Functor& func)
{
    typedef typename std::vector<std::map<int,char> >::const_iterator Iter;
    for(Iter begin=attributes.begin(), i=begin, end=attributes.end(); i!=end;
        ++i, ++my_attribute_iter)
    {
        typedef typename std::map<int,char>::const_iterator MIter;
        for(MIter m=i->begin(), mend=i->end(); m!=mend; ++m)
        {
            func(m->first,i-begin,PartitionType(*my_attribute_iter), PartitionType(m->second));
        }
    }
}

/**
 * @brief Orders every list of the interfaces by the global ids of its entities, so that
 * two ranks list the entities they share in the same order.
 */
template<class InterfaceMap, class Ids>
void sortInterfacesByGlobalId(std::tuple<InterfaceMap,InterfaceMap,InterfaceMap,InterfaceMap,InterfaceMap>&
                              interfaces,
                              const Ids& ids)
{
    std::vector<std::size_t> indices;
    auto sortList = [&ids, &indices](InterfaceInformation& list) {
        indices.resize(list.size());
        for (std::size_t k = 0; k < list.size(); ++k) {
            indices[k] = list[k];
        }
        std::ranges::sort(indices, {}, [&ids](std::size_t index) { return ids[index]; });
        for (std::size_t k = 0; k < list.size(); ++k) {
            list[k] = indices[k];
        }
    };
    std::apply([&sortList](auto&... maps) {
        (..., [&sortList](auto& map) {
            for (auto& [rank, lists] : map) {
                sortList(lists.first);
                sortList(lists.second);
            }
        }(maps));
    }, interfaces);
}

/**
 * \brief Creates the communication interface for either faces or points.
 * \param attributes[in] A vector that contains for each index a map from other
 * process ranks to the attribute there.
 * \param my_attributes[in] A vector with the attributes of each index on this process.
 * \param[out] interfaces The tuple with the interface maps for communication.
 */
template<class InterfaceMap,class T>
void createInterfaces(std::vector<std::map<int,char> >& attributes,
                      T partition_type_iterator,
                      std::tuple<InterfaceMap,InterfaceMap,InterfaceMap,InterfaceMap,InterfaceMap>&
                      interfaces)
{
    // calculate sizes
    std::vector<std::map<int,std::pair<std::size_t,std::size_t> > > sizes(5);
    typedef std::tuple<SizeFunctor<0>,SizeFunctor<1>,SizeFunctor<2>,SizeFunctor<3>,
                       SizeFunctor<4> > SizeTuple;

    SizeTuple
        size_functor_tuple = std::make_tuple(SizeFunctor<0>(sizes[0]),
                                             SizeFunctor<1>(sizes[1]),
                                             SizeFunctor<2>(sizes[2]),
                                             SizeFunctor<3>(sizes[3]),
                                             SizeFunctor<4>(sizes[4]));
    InterfaceTupleFunctor<SizeTuple> size_functor(size_functor_tuple);
    iterate_over_attributes(attributes, partition_type_iterator, size_functor);
    // reserve space
    reserve(sizes, interfaces);
    // add indices to the interface
    typedef std::tuple<AddFunctor<0>,AddFunctor<1>,AddFunctor<2>,AddFunctor<3>,
                       AddFunctor<4> > AddTuple;
    AddTuple
        add_functor_tuple(AddFunctor<0>(std::get<0>(interfaces)),
                          AddFunctor<1>(std::get<1>(interfaces)),
                          AddFunctor<2>(std::get<2>(interfaces)),
                          AddFunctor<3>(std::get<3>(interfaces)),
                          AddFunctor<4>(std::get<4>(interfaces)));
    InterfaceTupleFunctor<AddTuple> add_functor(add_functor_tuple);
    iterate_over_attributes(attributes, partition_type_iterator, add_functor);

}

void CpGridData::computeGeometry(const CpGrid& grid,
                                 const DefaultGeometryPolicy&  globalGeometry,
                                 const std::vector<int>& globalAquiferCells,
                                 const OrientedEntityTable<0, 1>& globalCell2Faces,
                                 DefaultGeometryPolicy& geometry,
                                 std::vector<int>& aquiferCells,
                                 const OrientedEntityTable<0, 1>& cell2Faces,
                                 const std::vector< std::array<int,8> >& cell2Points)
{
    FaceGeometryHandle faceGeomHandle(globalGeometry.geomVector(std::integral_constant<int,1>()),
                                      geometry.geomVector(std::integral_constant<int,1>()));
    FaceViaCellHandleWrapper<FaceGeometryHandle>
        wrappedFaceGeomHandle(faceGeomHandle, globalCell2Faces, cell2Faces);
    grid.scatterData(wrappedFaceGeomHandle);

    PointGeometryHandle pointGeomHandle(globalGeometry.geomVector(std::integral_constant<int,3>()),
                                        geometry.geomVector(std::integral_constant<int,3>()));
    grid.scatterData(pointGeomHandle);

    CellGeometryHandle cellGeomHandle(globalGeometry.geomVector(std::integral_constant<int,0>()),
                                      geometry.geomVector(std::integral_constant<int,0>()),
                                      globalAquiferCells, aquiferCells,
                                      geometry.pointGeometryPtr(),
                                      cell2Points);
    grid.scatterData(cellGeomHandle);
}

void computeFace2Point(const CpGrid& grid,
                       const OrientedEntityTable<0, 1>& globalCell2Faces,
                       const LevelGlobalIdSet& globalIds,
                       const OrientedEntityTable<0, 1>& cell2Faces,
                       const Opm::SparseTable<int>& globalFace2Points,
                       Opm::SparseTable<int>& face2Points,
                       const std::map<int,int>& global2local,
                       std::size_t noFaces)
{
    std::vector<int> rowSizes(noFaces);
    using EntityTable = SparseTableEntity<1>;
    using RowSizeDataHandle = RowSizeDataHandle<EntityTable, 1>;
    EntityTable wrappedGlobal(globalFace2Points);
    RowSizeDataHandle rowSizeHandle(wrappedGlobal, rowSizes);
    FaceViaCellHandleWrapper<RowSizeDataHandle>
        wrappedSizeHandle(rowSizeHandle, globalCell2Faces, cell2Faces);
    grid.scatterData(wrappedSizeHandle);
    face2Points.allocate(rowSizes.begin(), rowSizes.end());
    // Use InvalidIndex to mark unprocessed row entries
    for (int row = 0, size = face2Points.size(); row < size; ++row)
    {
        for (auto&& point : face2Points[row])
        {
            point = EntityRep<3>::InvalidIndex;
        }
    }
    SparseTableDataHandle handle(globalFace2Points, globalIds, face2Points, global2local);
    FaceViaCellHandleWrapper<SparseTableDataHandle>
        wrappedHandle(handle, globalCell2Faces, cell2Faces);
    grid.scatterData(wrappedHandle);
}

template<class IndexSet>
void computeFace2Cell(CpGrid& grid,
                      const OrientedEntityTable<0, 1>& globalCell2Faces,
                      const OrientedEntityTable<0, 1>& cell2Faces,
                      const OrientedEntityTable<1, 0>& globalFace2Cells,
                      OrientedEntityTable<1, 0>& face2Cells,
                      const IndexSet& global2local,
                      const IndexSet& globalIndexSet,
                      std::size_t noFaces)
{
    std::vector<int> rowSizes(noFaces);
    using Table = OrientedEntityTable<1,0>;
    RowSizeDataHandle<Table,1> rowSizeHandle(globalFace2Cells, rowSizes);
    FaceViaCellHandleWrapper<RowSizeDataHandle<Table,1> > wrappedSizeHandle(rowSizeHandle,
                                                                            globalCell2Faces, cell2Faces);
    grid.scatterData(wrappedSizeHandle);
    face2Cells.allocate(rowSizes.begin(), rowSizes.end());
    // Use InvalidIndex to mark unprocessed row entries
    for (int row = 0, size = face2Cells.size(); row < size; ++row)
    {
        for (auto&& face : face2Cells.row(EntityRep<1>(row, true)))
        {
            face = EntityRep<0>(EntityRep<0>::InvalidIndex, true);
        }
    }
    IndexSet2IdSet<IndexSet> local2Global(globalIndexSet);
    F2CDataHandle<IndexSet> entryHandle(globalFace2Cells, face2Cells, local2Global, global2local);
    FaceViaCellHandleWrapper<F2CDataHandle<IndexSet> > wrappedEntryHandle(entryHandle,
                                                                          globalCell2Faces, cell2Faces);
    grid.scatterData(wrappedEntryHandle);
#ifndef NDEBUG
    for (int row = 0, size = face2Cells.size(); row < size; ++row)
    {
        bool oneValid = false;
        for (auto&& face : face2Cells.row(EntityRep<1>(row, true)))
        {
            oneValid = oneValid || face.isValid();
        }
        assert(oneValid);
    }
#endif
}

std::map<int,int> computeCell2Face(const CpGrid& grid,
                                   const OrientedEntityTable<0, 1>& globalCell2Faces,
                                   const LevelGlobalIdSet& globalIds,
                                   OrientedEntityTable<0, 1>& cell2Faces,
                                   std::vector<int>& map2Global,
                                   std::size_t noCells)
{
    std::vector<int> rowSizes(noCells);
    using Table = OrientedEntityTable<0,1>;
    RowSizeDataHandle<Table,0> rowSizeHandle(globalCell2Faces, rowSizes);
    grid.scatterData(rowSizeHandle);
    cell2Faces.allocate(rowSizes.begin(), rowSizes.end());
    map2Global.reserve((noCells*6)*1.1);
    C2FDataHandle handle(globalCell2Faces, globalIds, cell2Faces,
                         map2Global);
    grid.scatterData(handle);
    // make map2Global a map from local index to global id
    std::ranges::sort(map2Global);
    auto newEnd = std::unique(map2Global.begin(),map2Global.end());
    map2Global.resize(newEnd - map2Global.begin());
    // Convert face ids to local ones
    std::map<int, int> map2Local;
    auto current_global = map2Global.begin();
    int localId = 0;
    // \todo improve since we are inserting values by sorted keys.
    std::generate_n(std::inserter(map2Local, map2Local.begin()),
                    map2Global.size(),
                    [&localId, &current_global](){ return std::make_pair(*(current_global++), localId++); });
    // translate global to local ids
    for (int row = 0, size = cell2Faces.size(); row < size; ++row)
    {
        for (auto&& face : cell2Faces.row(EntityRep<0>(row, true)))
        {
            auto index = face.signedIndex();
            if (index < 0 )
            {
                face = EntityRep<1>(map2Local[~index], false);
            }
            else
            {
                face = EntityRep<1>(map2Local[index], true);
            }
        }
    }
    return map2Local;
}

std::vector<std::set<int> > computeAdditionalFacePoints(const std::vector<std::array<int,8> >& globalCell2Points,
                                                        const OrientedEntityTable<0, 1>& globalCell2Faces,
                                                        const Opm::SparseTable<int>& globalFace2Points,
                                                        const LevelGlobalIdSet& globalIds)
{
    std::vector<std::set<int> > additionalFacePoints(globalCell2Points.size());

    for ( std::size_t c = 0; c < globalCell2Points.size(); ++c)
    {
        const auto& points = globalCell2Points[c];
        for(const auto& face: globalCell2Faces[EntityRep<0>(c, true)])
            for(const auto& point: globalFace2Points[face.index()])
            {
                const auto candidate = std::ranges::find(points, point);
                if (candidate == points.end()) {
                    // point is not a corner of the cell
                    additionalFacePoints[c].insert(globalIds.idLevelZero(EntityRep<3>(point,true)));
                }
            }
    }
    return additionalFacePoints;
}

template<bool send, class Map2Global, class Map2Local>
void createInterfaceList(const typename CpGridData::InterfaceMap::value_type& procCellLists,
                         const std::vector<std::array<int,8> >& cell2Points,
                         const std::vector<std::set<int> >& additionalPoints,
                         const Map2Global& local2Global,
                         Map2Local& map2Local,
                         typename CpGridData::InterfaceMap::mapped_type& pointLists
                         )
{
    const auto& cellList = send? procCellLists.second.first : procCellLists.second.second;

    // Create list of global ids from cell lists
    std::vector<int> tmpPoints;
    std::size_t noAdditional{};
    for (auto const& addPoints: additionalPoints)
        noAdditional += addPoints.size();

    tmpPoints.reserve(cell2Points.size()*8+noAdditional);

    for (std::size_t c = 0; c < cellList.size(); ++c)
    {
        for (const auto& point: cell2Points[cellList[c]])
            tmpPoints.push_back(local2Global(point));

        for (const auto& point: additionalPoints[cellList[c]])
            tmpPoints.push_back(point); // is already a global id
    }

    // sort list and make it unique
    std::ranges::sort(tmpPoints);
    auto newEnd = std::unique(tmpPoints.begin(), tmpPoints.end());
    tmpPoints.resize(newEnd - tmpPoints.begin());

    // map entries to local indices
    for ( auto&& point: tmpPoints)
        point = map2Local[point];

    auto& pointList = send ? pointLists.first : pointLists.second;
    pointList.reserve(tmpPoints.size());

    for ( auto && point: tmpPoints)
        pointList.add(point);
}

std::map<int,int> computeCell2Point(const CpGrid& grid,
                                    const std::vector<std::array<int,8> >& globalCell2Points,
                                    const LevelGlobalIdSet& globalIds,
                                    const OrientedEntityTable<0, 1>& globalCell2Faces,
                                    const Opm::SparseTable<int>& globalFace2Points,
                                    std::vector<std::array<int,8> >& cell2Points,
                                    std::vector<int>& map2Global,
                                    std::size_t noCells,
                                    const typename CpGridData::InterfaceMap& cellInterfaces,
                                    typename CpGridData::InterfaceMap& pointInterfaces
                                    )
{
    cell2Points.resize(noCells);
    map2Global.reserve(noCells*8*1.1);
    auto globalAdditionalPoints = computeAdditionalFacePoints(globalCell2Points, globalCell2Faces,
                                                              globalFace2Points,
                                                              globalIds);
    std::vector<std::set<int> > additionalPoints(noCells);
    Cell2PointsDataHandle handle(globalCell2Points, globalIds,
                                 globalAdditionalPoints,
                                 cell2Points,
                                 map2Global,
                                 additionalPoints);
    grid.scatterData(handle);
    // make map2Global a map from local index to global id
    std::ranges::sort(map2Global);
    auto newEnd = std::unique(map2Global.begin(),map2Global.end());
    map2Global.resize(newEnd - map2Global.begin());
    // Convert point ids to local ones
    std::map<int, int> map2Local;
    auto current_global = map2Global.begin();
    int localId = 0;
    // \todo improve since we are inserting values by sorted keys.
    std::generate_n(std::inserter(map2Local, map2Local.begin()),
                    map2Global.size(),
                    [&localId, &current_global](){ return std::make_pair(*(current_global++), localId++); });
    for (auto&& points : cell2Points)
    {
        for (auto&& point : points)
        {
            point = map2Local[point];
        }
    }

    // Create interfaces for point communication

    for ( const auto& procCellLists: cellInterfaces)
    {
        // The send list
        ReversePointGlobalIdSet globalMap2Local(globalIds);
        createInterfaceList<true>(procCellLists, globalCell2Points,
                                  globalAdditionalPoints,
                                  [&globalIds](int i){
                                      return globalIds.idLevelZero(EntityRep<3>(i, true));
                                  },
                                  globalMap2Local,
                                  pointInterfaces[procCellLists.first]);
        globalMap2Local.release();
        // The receive list
        createInterfaceList<false>(procCellLists, cell2Points,
                                   additionalPoints,
                                   [&map2Global](int i)
                                   {
                                       return map2Global[i];
                                   },
                                   map2Local,
                                   pointInterfaces[procCellLists.first]);
    }
    return map2Local;
}

#endif // #if HAVE_MPI

void CpGridData::distributeGlobalGrid(CpGrid& grid,
                                      const CpGridData& view_data,
                                      const std::vector<int>& /* cell_part */)
{
#if HAVE_MPI
    auto& cell_indexset = cellIndexSet();
    auto& cell_remote_indices = cellRemoteIndices();
    // setup the remote indices.
    cell_remote_indices.template rebuild<false>(); // We could probably also compute this on our own, like before?

    // We can identify existing cells with the help of the index set.
    // Now we need to compute the existing faces and points. Either exist
    // if they are reachable from an existing cell.
    // EntityRep::InvalidIndex indicates non-existent local entities.
    std::vector<int> map2GlobalFaceId;
    std::vector<int> map2GlobalPointId;
    std::map<int,int> point_indicator =
        computeCell2Point(grid, view_data.cell_to_point_, *view_data.global_id_set_, view_data.cell_to_face_,
                          view_data.face_to_point_, cell_to_point_,
                          map2GlobalPointId, cell_indexset.size(),
                          *grid.cell_scatter_gather_interfaces_,
                          *grid.point_scatter_gather_interfaces_);

    // create global ids array for cells. The parallel index set uses the global id
    // as the global index.
    std::vector<int> map2GlobalCellId(cell_indexset.size());
    for(const auto& i: cell_indexset)
    {
        map2GlobalCellId[i.local()]=i.global();
    }

    [[maybe_unused]] std::map<int,int> face_indicator =
        computeCell2Face(grid, view_data.cell_to_face_, *view_data.global_id_set_, cell_to_face_,
                         map2GlobalFaceId, cell_indexset.size());

    auto noExistingPoints = map2GlobalPointId.size();
    auto noExistingFaces = map2GlobalFaceId.size();

    global_id_set_->swap(map2GlobalCellId, map2GlobalFaceId, map2GlobalPointId);

    computeFace2Cell(grid, view_data.cell_to_face_, cell_to_face_,
                     view_data.face_to_cell_, face_to_cell_, cell_indexset, view_data.cellIndexSet(), noExistingFaces);
    computeFace2Point(grid,  view_data.cell_to_face_, *view_data.global_id_set_, cell_to_face_,
                      view_data.face_to_point_, face_to_point_, point_indicator,
                      noExistingFaces);

    logical_cartesian_size_=view_data.logical_cartesian_size_;

    // Set up the new topology arrays
    geometry_.geomVector(std::integral_constant<int,1>()).resize(noExistingFaces);
    geometry_.geomVector(std::integral_constant<int,0>()).resize(cell_to_face_.size());
    geometry_.geomVector(std::integral_constant<int,3>()).resize(noExistingPoints);

    computeGeometry(grid, view_data.geometry_, view_data.aquifer_cells_, view_data.cell_to_face_,
                    geometry_, aquifer_cells_, cell_to_face_, cell_to_point_);

    global_cell_.resize(cell_indexset.size());

    // communicate global cell
    DefaultContainerHandle<std::vector<int> > indexHandle(view_data.global_cell_, global_cell_);
    grid.scatterData(indexHandle);

    // A distributed refined leaf is one level grid. Each cell keeps its level-zero Cartesian
    // index, its index in its parent and the level it was born on, the cells of a nested LGR
    // too (their parent is a cell of the enclosing LGR). The parent cells are not on the leaf,
    // so for a cell of a nested LGR the index and the level of its parent are not kept.
    if (grid.lgrBackend() == Opm::Refinement::Backend::Conforming
        && ccobj_.max(view_data.levels_.cell_to_idxInParentCell.empty() ? 0 : 1)) {
        levels_.cell_to_idxInParentCell.assign(cell_indexset.size(), -1);
        DefaultContainerHandle<std::vector<int>>
            idxInParentHandle(view_data.levels_.cell_to_idxInParentCell, levels_.cell_to_idxInParentCell);
        grid.scatterData(idxInParentHandle);

        // One level per cell of the undistributed leaf, which only rank 0 holds.
        assert(view_data.levels_.leaf_to_level_cells.size() == static_cast<std::size_t>(view_data.size(0)));
        std::vector<int> viewLevel(view_data.levels_.leaf_to_level_cells.size());
        std::transform(view_data.levels_.leaf_to_level_cells.begin(), view_data.levels_.leaf_to_level_cells.end(),
                       viewLevel.begin(), [](const auto& levelAndIndex) { return levelAndIndex[0]; });
        levels_.flat_leaf_level.assign(cell_indexset.size(), 0);
        DefaultContainerHandle<std::vector<int>> levelHandle(viewLevel, levels_.flat_leaf_level);
        grid.scatterData(levelHandle);

        // Keep the serial leaf's cell ids, which do not depend on the partition.
        std::vector<int> viewCellIds(view_data.size(0));
        for (int c = 0; c < view_data.size(0); ++c) {
            viewCellIds[c] = view_data.global_id_set_->id(Entity<0>(view_data, c, true));
        }
        std::vector<int> cellIds(cell_indexset.size());
        DefaultContainerHandle<std::vector<int>> cellIdHandle(viewCellIds, cellIds);
        grid.scatterData(cellIdHandle);
        auto faceIds = global_id_set_->getMapping<1>();
        auto pointIds = global_id_set_->getMapping<3>();
        global_id_set_->swap(cellIds, faceIds, pointIds);
    }

    // Scatter face tags, normals, and boundary ids.
    auto noBids = view_data.unique_boundary_ids_.size();
    bool hasBids = ccobj_.max(noBids);
    face_tag_.resize(noExistingFaces);
    face_normals_.resize(noExistingFaces);

    if (hasBids)
    {
        unique_boundary_ids_.resize(noExistingFaces);
        FaceTagNormalBIdHandle faceHandle(view_data.face_tag_, view_data.face_normals_, view_data.unique_boundary_ids_,
                                          face_tag_, face_normals_, unique_boundary_ids_);
        FaceViaCellHandleWrapper<FaceTagNormalBIdHandle>
            wrappedFaceHandle(faceHandle, view_data.cell_to_face_, cell_to_face_);
        grid.scatterData(wrappedFaceHandle);
    }
    else
    {
        FaceTagNormalHandle faceHandle(view_data.face_tag_, view_data.face_normals_,
                                       face_tag_, face_normals_);
        FaceViaCellHandleWrapper<FaceTagNormalHandle>
            wrappedFaceHandle(faceHandle, view_data.cell_to_face_, cell_to_face_);
        grid.scatterData(wrappedFaceHandle);
    }

    // Compute the partition type for cell
    computeCellPartitionType();

    // Compute partition type for points
    computePointPartitionType();

    computeCommunicationInterfaces(noExistingPoints);
#else // #if HAVE_MPI
    static_cast<void>(grid);
    static_cast<void>(view_data);
#endif
}

void CpGridData::computeCellPartitionType()
{
#if HAVE_MPI
    // Compute the partition type for cell
    auto& cell_indexset = cellIndexSet();
    partition_type_indicator_->cell_indicator_.resize(cell_indexset.size());
    for(const auto& i: cell_indexset)
    {
        partition_type_indicator_->cell_indicator_[i.local()]=
            i.local().attribute()==AttributeSet::owner?
            InteriorEntity:OverlapEntity;
    }
#endif
}

void CpGridData::computePointPartitionType()
{
#if HAVE_MPI
    // We initialize all points with interior. Then we loop over the faces. If a face is of
    // type border, then the type of the point is overwritten with border. In the other cases
    // we set the type of the point to the one of the face as long as the type of the point is
    // not border.
    partition_type_indicator_->point_indicator_.resize(geometry_.geomVector<3>().size(),
                                                       InteriorEntity);
    // marking border entities first
    for(int i=0; i<face_to_point_.size(); ++i)
    {
        PartitionType face_type = partition_type_indicator_->getFacePartitionType(i);
        if (face_type ==  BorderEntity)
        {
            // all vertices are border
            for(auto p=face_to_point_[i].begin(),
                    pend=face_to_point_[i].end(); p!=pend; ++p)
            {
                partition_type_indicator_->point_indicator_[*p]=face_type;
            }
        }
    }

    for(int i=0; i<face_to_point_.size(); ++i)
    {
        PartitionType new_type = partition_type_indicator_->getFacePartitionType(i);

        if (new_type != InteriorEntity && new_type != BorderEntity)
        {
            for(auto p=face_to_point_[i].begin(),
                    pend=face_to_point_[i].end(); p!=pend; ++p)
            {
                PartitionType old_type=PartitionType(partition_type_indicator_->point_indicator_[*p]);

                if ( old_type != BorderEntity && new_type == FrontEntity)
                {
                    partition_type_indicator_->point_indicator_[*p] = FrontEntity;
                } else if(new_type == OverlapEntity && old_type != FrontEntity && old_type != BorderEntity) {
                    partition_type_indicator_->point_indicator_[*p] = OverlapEntity;
                }
            }
        }
    }
#endif
}

void CpGridData::computeCommunicationInterfaces([[maybe_unused]] int noExistingPoints)
{
#if HAVE_MPI
    // Compute the interface information for cells
    std::get<InteriorBorder_All_Interface>(cell_interfaces_)
        .build(cellRemoteIndices(), EnumItem<AttributeSet, AttributeSet::owner>(),
               AllSet<AttributeSet>());
    std::get<Overlap_OverlapFront_Interface>(cell_interfaces_)
        .build(cellRemoteIndices(), EnumItem<AttributeSet, AttributeSet::copy>(),
               EnumItem<AttributeSet, AttributeSet::copy>());
    std::get<Overlap_All_Interface>(cell_interfaces_)
        .build(cellRemoteIndices(), EnumItem<AttributeSet, AttributeSet::copy>(),
               AllSet<AttributeSet>());
    std::get<All_All_Interface>(cell_interfaces_)
        .build(cellRemoteIndices(), AllSet<AttributeSet>(), AllSet<AttributeSet>());

    // Now we use the all_all communication of the cells to compute which faces and points
    // are also present on other processes and with what attribute.
    const auto& all_all_cell_interface = std::get<All_All_Interface>(cell_interfaces_);

    Communicator comm(all_all_cell_interface.communicator(),
                      all_all_cell_interface.interfaces());

    /*
    // code deactivated, because users cannot access face indices and therefore
    // communication on faces makes no sense!
    std::vector<std::map<int,char> > face_attributes(noExistingFaces);
    AttributeDataHandle<Opm::SparseTable<EntityRep<1> > >
    face_handle(ccobj_.rank(), *partition_type_indicator_,
    face_attributes, static_cast<Opm::SparseTable<EntityRep<1> >&>(cell_to_face_),
    *this);
    if( std::get<All_All_Interface>(cell_interfaces_).interfaces().size() )
    {
    comm.forward(face_handle);
    }
    createInterfaces(face_attributes, FacePartitionTypeIterator(partition_type_indicator_),
    face_interfaces_);
    std::vector<std::map<int,char> >().swap(face_attributes);
    */
    // All points of each cell, not only its eight corners: with hanging nodes a face
    // can hold points that are no corner of the neighbouring cell.
    std::vector<std::map<int,char> > point_attributes(noExistingPoints);
    std::vector<CellPointAttributeDataHandle::IdType> point_ids(noExistingPoints);
    std::set<int> points_left_out;
    if( static_cast<const Dune::Interface&>(std::get<All_All_Interface>(cell_interfaces_))
        .interfaces().size() )
    {
        // The points travel with their global ids; a rank keeps the entries of its own points.
        std::unordered_map<CellPointAttributeDataHandle::IdType, int> point_of_id;
        point_of_id.reserve(noExistingPoints);
        for (int point = 0; point < noExistingPoints; ++point) {
            point_ids[point] = global_id_set_->id(Entity<3>(*this, point, true));
            point_of_id.emplace(point_ids[point], point); // a repeated id names its first point
        }
        CellPointAttributeDataHandle
            point_handle(ccobj_.rank(), *partition_type_indicator_,
                         point_attributes, cell_to_face_, face_to_point_, point_ids, point_of_id, points_left_out, *this);
        comm.forward(point_handle);
    }
    // The global ids of a point agree between the ranks that hold it, and do not repeat on
    // a rank, on grids distributed whole and on grids the Conforming backend refines.
    // After the Trilinear backend refines a distributed grid they can differ or repeat
    // (see the warning in CpGrid::globalIdsPartitionTypesLgrAndLeafGrids()). Such a point is not paired
    // with another point: it is left out of the interfaces with the ranks that hold it under
    // another id, which point_handle has found, or of all interfaces, if no other rank listed it.
    for (int point = 0; point < noExistingPoints; ++point) {
        if (point_attributes[point].empty()
            && getPartitionType(*partition_type_indicator_, point, *this) != InteriorEntity) {
            points_left_out.insert(point);
        }
    }
    // Summed over the ranks, so that communicate() throws on every rank or on none.
    points_left_out_of_interfaces_ = ccobj_.sum(static_cast<int>(points_left_out.size()));
    createInterfaces(point_attributes, partition_type_indicator_->point_indicator_.begin(),
                     point_interfaces_);
    // Two ranks pair their lists of shared points by position. After a refinement done in
    // parallel their local orders of those points can differ; the order of the points'
    // global ids is the same on both, wherever they agree on those ids.
    sortInterfacesByGlobalId(point_interfaces_, point_ids);
#endif
}

void CpGridData::getIJK(int c, std::array<int,3>& ijk) const
{
    // For level zero and the leaf grids, use logicalCartesianSize from level zero grid.
    // Note: when the entire grid gets refined, the leaf grid logical Cartesian size does
    //       not coincide with the level zero grid one.

    // By default, level_ is initialized to 0 and isn’t updated during refinement.
    // As a result, after refinement, (the leaf grid) level_data_ptr_->back()->level_ remains 0,
    // even though this no longer makes sense.
    // The else branch is needed to ensure the leaf grid view uses the logical Cartesian size
    // of the original level-zero grid.

    if (levels_.level) { // refined level grids with level > 0
        ijk = Opm::Lgr::getIJK(global_cell_[c], logical_cartesian_size_);
    }
    else { // level zero and leaf grids
        ijk = Opm::Lgr::getIJK(global_cell_[c], levels_.level_data_ptr->front()->logicalCartesianSize());
    }
}

bool CpGridData::hasNNCs(const std::vector<int>& cellIndices) const
{
    bool hasNNC = false;
    for (const auto cellIdx : cellIndices)
    {
        bool cellHasNNC = false;
        Dune::cpgrid::Entity<0> entity(*this, cellIdx, true);
        auto cellFaces = this->cell_to_face_[entity];
        for (const auto face : cellFaces) {
            Dune::cpgrid::Entity<1> f(face.index(), true);
            enum face_tag tag = this->face_tag_[f];
            if (tag == face_tag::NNC_FACE) {
                cellHasNNC = true;
                break;
            }
        }
        hasNNC = hasNNC || cellHasNNC;
        if (hasNNC){
            break;
        }
    }
    return hasNNC;
}

std::tuple< const std::shared_ptr<CpGridData>,
            const std::vector<std::array<int,2>>>               // parent_to_refined_corners(~boundary_old_to_new_corners)
CpGridData::refineSingleCell(const std::array<int,3>& cells_per_dim,
                             const int& parent_idx,
                             std::vector<std::vector<std::pair<int, std::vector<int>>>>& faceInMarkedElemAndRefinedFaces) const
{
    // To store the LGR/refined-grid.
    std::vector<std::shared_ptr<CpGridData>> refined_data;
    std::shared_ptr<CpGridData> refined_grid_ptr = std::make_shared<CpGridData>(refined_data); // ccobj_
    auto& refined_grid = *refined_grid_ptr;
    DefaultGeometryPolicy& refined_geometries = refined_grid.geometry_;
    std::vector<std::array<int,8>>& refined_cell_to_point = refined_grid.cell_to_point_;
    cpgrid::OrientedEntityTable<0,1>& refined_cell_to_face = refined_grid.cell_to_face_;
    Opm::SparseTable<int>& refined_face_to_point = refined_grid.face_to_point_;
    cpgrid::OrientedEntityTable<1,0>& refined_face_to_cell = refined_grid.face_to_cell_;
    cpgrid::EntityVariable<enum face_tag,1>& refined_face_tags = refined_grid.face_tag_;
    cpgrid::SignedEntityVariable<Dune::FieldVector<double,3>,1>& refined_face_normals = refined_grid.face_normals_;
   
    const auto& parent_to_point = this->cell_to_point_[parent_idx];
    Opm::Lgr::containsEightDifferentCorners(parent_to_point); // refinement supported only for hexahedron
    
    // Refine parent cell
    const auto parentCellElem = Entity<0>(*this, parent_idx, true);
    const cpgrid::Geometry<3,3>& parentCellGeom = (geometry_.geomVector(std::integral_constant<int,0>()))[parentCellElem];
    parentCellGeom.refineCellifiedPatch(cells_per_dim, refined_geometries, refined_cell_to_point, refined_cell_to_face,
                                        refined_face_to_point, refined_face_to_cell, refined_face_tags, refined_face_normals,
                                        {1,1,1}, /*widthX, lengthY, heightZ*/ {1.}, {1.}, {1.});
    
    const std::vector<std::array<int,2>>& parent_to_refined_corners{
        // corIdx (J*(cells_per_dim[0]+1)*(cells_per_dim[2]+1)) + (I*(cells_per_dim[2]+1)) +K
        // replacing parent-cell corner '0' {0,0,0}
        {parent_to_point[0], 0},
        // replacing parent-cell corner '1' {cells_per_dim[0], 0, 0}
        {parent_to_point[1], cells_per_dim[0]*(cells_per_dim[2]+1)},
        // replacing parent-cell corner '2' {0, cells_perd_dim[1], 0}
        {parent_to_point[2], cells_per_dim[1]*(cells_per_dim[0]+1)*(cells_per_dim[2]+1)},
        // replacing parent-cell corner '3' {cells_per_dim[0], cells_per_dim[1], 0}
        {parent_to_point[3], (cells_per_dim[1]*(cells_per_dim[0]+1)*(cells_per_dim[2]+1)) + (cells_per_dim[0]*(cells_per_dim[2]+1))},
        // replacing parent-cell corner '4' {0, 0, cells_per_dim[2]}
        {parent_to_point[4], cells_per_dim[2]},
        // replacing parent-cell corner '5' {cells_per_dim[0], 0, cells_per_dim[2]}
        {parent_to_point[5], (cells_per_dim[0]*(cells_per_dim[2]+1)) + cells_per_dim[2]},
        // replacing parent-cell corner '6' {0, cells_per_dim[1], cells_per_dim[2]}
        {parent_to_point[6], (cells_per_dim[1]*(cells_per_dim[0]+1)*(cells_per_dim[2]+1)) + cells_per_dim[2]},
        // replacing parent-cell corner '7' {cells_per_dim[0], cells_per_dim[1], cells_per_dim[2]}
        {parent_to_point[7], (cells_per_dim[1]*(cells_per_dim[0]+1)*(cells_per_dim[2]+1)) + (cells_per_dim[0]*(cells_per_dim[2]+1))
         + cells_per_dim[2]}};
   
    const auto& parent_cell_to_face = (this-> cell_to_face_[parentCellElem]);
    // To store relation old-face to new-born-faces (children faces).
    std::vector<std::tuple<int,std::vector<int>>>  parent_to_children_faces;
    parent_to_children_faces.reserve(6);
    // Auxiliary integers to simplify new-born-face-index notation.
    const int& k_faces = cells_per_dim[0]*cells_per_dim[1]*(cells_per_dim[2]+1);
    const int& i_faces = (cells_per_dim[0]+1)*cells_per_dim[1]*cells_per_dim[2];
    // Populate parent_to_children_faces
    for (const auto& face : parent_cell_to_face) {
        // Check face tag to identify the type of face (bottom, top, left, right, front, or back).
        const auto& parent_face_tag = (this-> face_tag_[Dune::cpgrid::EntityRep<1>(face.index(), true)]);
        // To store the new born faces for each face.
        std::vector<int> children_faces; // Cannot reserve/resize "now", it depends of the type of face.
        // K_FACES
        if (parent_face_tag == face_tag::K_FACE) {
            children_faces.reserve(cells_per_dim[0]*cells_per_dim[1]);
            for (int j = 0; j < cells_per_dim[1]; ++j) {
                for (int i = 0; i < cells_per_dim[0]; ++i) {
                    int child_face;
                    if (!face.orientation()) // false -> BOTTOM FACE -> k=0
                        child_face = (j*cells_per_dim[0]) + i;
                    else // true -> TOP FACE -> k=cells_per_dim[2]
                        child_face = (cells_per_dim[2]*cells_per_dim[0]*cells_per_dim[1]) +(j*cells_per_dim[0]) + i;
                    children_faces.push_back(child_face);
                } // i-for-lopp
            } //j-for-loop
        } // if-K_FACE
        // I_FACES
        if (parent_face_tag == face_tag::I_FACE) {
            children_faces.reserve(cells_per_dim[1]*cells_per_dim[2]);
            for (int k = 0; k < cells_per_dim[2]; ++k) {
                for (int j = 0; j < cells_per_dim[1]; ++j) {
                    int child_face;
                    if (!face.orientation()) // false -> LEFT FACE -> i=0
                        child_face = k_faces + (k*cells_per_dim[1]) + j;
                    else // true -> RIGHT FACE -> i=cells_per_dim[0]
                        child_face = k_faces + (cells_per_dim[0]*cells_per_dim[1]*cells_per_dim[2]) + (k*cells_per_dim[1]) + j;
                    children_faces.push_back(child_face);
                } // j-for-loop
            } // k-for-loop
        } // if-I_FACE
        // J_FACES
        if (parent_face_tag == face_tag::J_FACE) {
            children_faces.reserve(cells_per_dim[0]*cells_per_dim[2]);
            for (int i = 0; i < cells_per_dim[0]; ++i) {
                for (int k = 0; k < cells_per_dim[2]; ++k) {
                    int child_face;
                    if (!face.orientation()) // false -> FRONT FACE -> j=0
                        child_face = k_faces + i_faces + (i*cells_per_dim[2]) + k;
                    else  // true -> BACK FACE -> j=cells_per_dim[1]
                        child_face = k_faces + i_faces  + (cells_per_dim[1]*cells_per_dim[0]*cells_per_dim[2])
                            + (i*cells_per_dim[2]) + k;
                    children_faces.push_back(child_face);
                } // k-for-loop
            } // i-for-loop
        } // if-J_FACE
        faceInMarkedElemAndRefinedFaces[face.index()].push_back(std::make_pair(parentCellElem.index(), children_faces));
    }
    return {refined_grid_ptr, parent_to_refined_corners};
}

std::array<double,3> CpGridData::computeEclCentroid(const int idx) const
{
    // The following computation is the same as the one used in Eclipse Grid.
    const auto& cell_to_point_indices = this -> cell_to_point_[idx];
    std::array<double,8> X;
    std::array<double,8> Y;
    std::array<double,8> Z;
    for (int cornIdx = 0; cornIdx < 8; ++cornIdx) {
        X[cornIdx] = geometry_.geomVector(std::integral_constant<int,3>()).get(cell_to_point_indices[cornIdx]).center()[0];
        Y[cornIdx] = geometry_.geomVector(std::integral_constant<int,3>()).get(cell_to_point_indices[cornIdx]).center()[1];
        Z[cornIdx] = geometry_.geomVector(std::integral_constant<int,3>()).get(cell_to_point_indices[cornIdx]).center()[2];

    }
    return std::array<double,3> { { std::accumulate(X.begin(), X.end(), 0.0) / 8.0,
                                        std::accumulate(Y.begin(), Y.end(), 0.0) / 8.0,
                                        std::accumulate(Z.begin(), Z.end(), 0.0) / 8.0 } };
}

std::array<double,3> CpGridData::computeEclCentroid(const Entity<0>& elem) const
{
    return this->computeEclCentroid(elem.index());
}

} // end namespace cpgrid
} // end namespace Dune
