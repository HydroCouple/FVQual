# SPDX-License-Identifier: MIT
# docs/manuals/examples — the manuals' runnable examples
#
# Each directory here holds one example that a manual page shows with @include or @verbinclude.
# It runs as the ctest test docs.example.<directory>: run_example.cmake copies the directory into
# build/docs-examples/<directory>/ and runs the fvqual commands its COMMANDS file lists there
# ("run case.json" by default), so a page cannot show an input the engine rejects. An EXPECT file
# states the outcome of an example meant to fail (the exit code and message text it prints). An
# example that needs an SDK feature this build lacks (NetCDF, yaml-cpp) is reported as skipped.

file(GLOB example_dirs LIST_DIRECTORIES true CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/*")

foreach(dir IN LISTS example_dirs)
    if(NOT IS_DIRECTORY "${dir}")
        continue()
    endif()
    get_filename_component(name "${dir}" NAME)
    add_test(NAME docs.example.${name}
             COMMAND "${CMAKE_COMMAND}"
                     "-DFVQUAL=$<TARGET_FILE:fvqual>"
                     "-DSOURCE=${dir}"
                     "-DWORK=${CMAKE_BINARY_DIR}/docs-examples/${name}"
                     -P "${CMAKE_CURRENT_SOURCE_DIR}/run_example.cmake")
    set_tests_properties(docs.example.${name} PROPERTIES LABELS docs-example TIMEOUT 300
                         SKIP_REGULAR_EXPRESSION "docs example skipped: ")
endforeach()
