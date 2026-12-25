set(CHAZELLE_TESTS
    c91-s2.0-tests
    c91-s2.1-tests
    c91-s2.2-tests
    c91-s2.3-tests
    c91-s2.4-tests
    c91-s2.5-tests
    c91-s2-e2e-tests
    c91-s3.0-tests
    c91-s3.1-tests
    c91-s3.2-tests
    c91-s3.3-tests
    c91-s3.4-tests
    c91-s3-e2e-tests
    c91-s4.0-tests
    c91-s4.1-tests
    c91-s4.2-tests
    c91-s4-e2e-tests
    c91-s4.2-down-phase-tests
    lt79-separator-tests
    exact-arithmetic-tests
    fm84-trapezoid-tests
    fm84-unimonotone-tests
    fm84-triangulation-tests
    c91-equal-y-tests)

set(CHAZELLE_PRODUCTION_TESTS
    c91-s4.2-down-phase-production-tests
    fm84-trapezoid-production-tests
    fm84-unimonotone-production-tests
    fm84-triangulation-production-tests
    pipeline-e2e-tests)

set(CHAZELLE_SPLIT_TESTS
    c91-s2-e2e-tests
    c91-s3.2-tests
    c91-s3.4-tests
    c91-s3-e2e-tests
    c91-s4.1-tests
    c91-s4.2-tests
    c91-s4-e2e-tests
    c91-s4.2-down-phase-tests
    lt79-separator-tests
    fm84-trapezoid-tests
    fm84-unimonotone-tests
    fm84-triangulation-tests
    c91-equal-y-tests
    c91-s4.2-down-phase-production-tests
    fm84-trapezoid-production-tests
    fm84-unimonotone-production-tests
    fm84-triangulation-production-tests
    pipeline-e2e-tests)

function(chazelle_add_test name library)
    add_executable(${name} ${name}.cpp)
    target_link_libraries(${name} PRIVATE ${library} chazelle-warnings)
    set_target_properties(${name} PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}")
    if(name IN_LIST CHAZELLE_SPLIT_TESTS)
        set(SPLIT_NAME ${name})
        set(SPLIT_EXECUTABLE "${PROJECT_BINARY_DIR}/${name}${CMAKE_EXECUTABLE_SUFFIX}")
        configure_file("${CMAKE_CURRENT_SOURCE_DIR}/split-test-cases.cmake.in"
                       "${CMAKE_CURRENT_BINARY_DIR}/${name}-cases.cmake" @ONLY)
        set_property(DIRECTORY APPEND PROPERTY TEST_INCLUDE_FILES
                                               "${CMAKE_CURRENT_BINARY_DIR}/${name}-cases.cmake")
    else()
        add_test(NAME ${name} COMMAND ${name})
    endif()
endfunction()

foreach(name IN LISTS CHAZELLE_TESTS)
    chazelle_add_test(${name} chazelle-core-checked)
endforeach()

foreach(name IN LISTS CHAZELLE_PRODUCTION_TESTS)
    chazelle_add_test(${name} chazelle-core)
endforeach()

chazelle_add_test(visualizer-tests chazelle-visualizer)

add_test(
    NAME cli-tests
    COMMAND
        "${CMAKE_COMMAND}" "-DCHAZELLE_EXECUTABLE=$<TARGET_FILE:chazelle>"
        "-DCLI_TEST_DIRECTORY=${CMAKE_CURRENT_BINARY_DIR}/cli-tests" -P
        "${CMAKE_CURRENT_SOURCE_DIR}/cli-tests.cmake")

get_property(CHAZELLE_ALL_TESTS DIRECTORY PROPERTY TESTS)
set_tests_properties(${CHAZELLE_ALL_TESTS} PROPERTIES TIMEOUT 0)
