add_executable(load_mesh load_mesh.cpp)
target_link_libraries(load_mesh libdog)

add_executable(read_chain_file read_chain_file.cpp)
target_link_libraries(read_chain_file libdog)