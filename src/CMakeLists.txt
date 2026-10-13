file(GLOB dog_source *.cpp)

add_library(libdog SHARED ${dog_source})

target_link_libraries(libdog
        ${LIBMESH_LINK_FLAGS}
)