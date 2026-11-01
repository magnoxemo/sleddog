file(GLOB dog_source *.cpp)

add_library(libdog SHARED ${dog_source})

# this linking MPI::MPI_CXX is not necessary at all unless
# you are using libMesh through precompiled moose
target_link_libraries(libdog
        PUBLIC MPI::MPI_CXX
        ${LIBMESH_LINK_FLAGS}
        pugixml::pugixml
)