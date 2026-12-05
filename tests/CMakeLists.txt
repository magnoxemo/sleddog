add_executable(test_functional_expand test_functional_expand.cpp)
target_link_libraries(test_functional_expand libdog)
add_test(NAME functional_expand COMMAND test_functional_expand)


add_executable(test_cram test_cram.cpp)
target_link_libraries(test_cram libdog)
add_test(NAME cram COMMAND test_cram)
