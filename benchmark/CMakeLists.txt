function(add_benchmark target_name source_file)
    add_executable(${target_name} ${source_file})
    target_link_libraries(${target_name} libdog)
endfunction()


add_benchmark(one_d_iron 1d_benchmark.cpp)
add_benchmark(transient transient_fe.cpp)
