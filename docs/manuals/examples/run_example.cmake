# SPDX-License-Identifier: MIT
# docs/manuals/examples/run_example.cmake — runs one manual example (see CMakeLists.txt here).
#
#   cmake -DFVQUAL=<fvqual executable> -DSOURCE=<example directory> -DWORK=<working directory>
#         -P run_example.cmake
#
# Copies SOURCE into WORK (emptied first) and runs, in WORK, each line of SOURCE/COMMANDS as the
# arguments to fvqual ("run case.json" when there is no COMMANDS file; blank lines and lines
# starting with # are skipped). Every command must succeed, except that SOURCE/EXPECT may state the
# outcome of the last one: an "exit <code>" line, and "message <text>" lines that must each appear
# in its output. Each command's output is kept in WORK/command-<n>.log for review. A command that
# reports the SDK lacks an optional feature the example needs (NetCDF mesh packages, yaml-cpp)
# ends the example with "docs example skipped: ...", which ctest reports as a skipped test.

foreach(variable FVQUAL SOURCE WORK)
    if(NOT DEFINED ${variable})
        message(FATAL_ERROR "run_example.cmake needs -D${variable}=...")
    endif()
endforeach()

file(REMOVE_RECURSE "${WORK}")
file(MAKE_DIRECTORY "${WORK}")
file(GLOB items LIST_DIRECTORIES true "${SOURCE}/*")
file(COPY ${items} DESTINATION "${WORK}")

set(commands "run case.json")
if(EXISTS "${SOURCE}/COMMANDS")
    file(STRINGS "${SOURCE}/COMMANDS" lines)
    set(commands "")
    foreach(line IN LISTS lines)
        string(STRIP "${line}" line)
        if(line STREQUAL "" OR line MATCHES "^#")
            continue()
        endif()
        list(APPEND commands "${line}")
    endforeach()
endif()

set(expected_exit 0)
set(expected_messages "")
if(EXISTS "${SOURCE}/EXPECT")
    file(STRINGS "${SOURCE}/EXPECT" lines)
    foreach(line IN LISTS lines)
        if(line MATCHES "^exit[ \t]+(-?[0-9]+)[ \t]*$")
            set(expected_exit "${CMAKE_MATCH_1}")
        elseif(line MATCHES "^message[ \t]+(.+)$")
            list(APPEND expected_messages "${CMAKE_MATCH_1}")
        elseif(NOT line STREQUAL "" AND NOT line MATCHES "^#")
            message(FATAL_ERROR "EXPECT: cannot read line '${line}'")
        endif()
    endforeach()
endif()

list(LENGTH commands count)
if(count EQUAL 0)
    message(FATAL_ERROR "${SOURCE}/COMMANDS lists no command")
endif()
set(index 0)
foreach(command IN LISTS commands)
    math(EXPR index "${index} + 1")
    separate_arguments(arguments UNIX_COMMAND "${command}")
    execute_process(COMMAND "${FVQUAL}" ${arguments}
                    WORKING_DIRECTORY "${WORK}"
                    RESULT_VARIABLE status OUTPUT_VARIABLE out ERROR_VARIABLE err)
    file(WRITE "${WORK}/command-${index}.log" "fvqual ${command}\nexit ${status}\n${out}${err}")
    foreach(gap "mesh packages require an SDK built with NetCDF" "has no yaml-cpp support")
        string(FIND "${out}${err}" "${gap}" at)
        if(NOT at EQUAL -1)
            message(STATUS "docs example skipped: fvqual ${command} reports '${gap}'")
            return()
        endif()
    endforeach()
    if(index LESS count)
        if(NOT status EQUAL 0)
            message(FATAL_ERROR "fvqual ${command} failed (exit ${status}):\n${out}${err}")
        endif()
        continue()
    endif()
    if(NOT status EQUAL expected_exit)
        message(FATAL_ERROR
            "fvqual ${command}: exit ${status}, expected ${expected_exit}:\n${out}${err}")
    endif()
    foreach(text IN LISTS expected_messages)
        string(FIND "${out}${err}" "${text}" at)
        if(at EQUAL -1)
            message(FATAL_ERROR "fvqual ${command}: output lacks '${text}':\n${out}${err}")
        endif()
    endforeach()
endforeach()
message(STATUS "example ${SOURCE}: ${count} command(s) as expected")
