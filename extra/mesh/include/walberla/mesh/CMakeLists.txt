
target_sources( walberla_mesh
    PUBLIC
    FILE_SET HEADERS
    FILES
    DistanceComputations.h
    DistanceFunction.h
    MatrixVectorOperations.h
    MeshBodyWallDistanceCallback.h
    MeshConversion.h
    MeshIO.h
    MeshOperations.h
    OpenMeshBufferTypeExtensions.h
    PolyMeshes.h
    QHull.h
    TriangleMeshes.h
)

add_subdirectory(blockforest)
add_subdirectory(distance_octree)
add_subdirectory(vtk)
add_subdirectory(boundary)
