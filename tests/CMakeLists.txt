# The tests. Each file test_x.cpp is the program tests_x, and only test_expression.cpp has a shorter name in Windows, tests.
# They do not open a window, and they are only built when they are asked for: "cmake --build build --target checks".
#
#   ctest --test-dir build -j 4             runs all of them, several at the same time. It can take more than one hour
#   ctest --test-dir build -j 4 -L quick    without the long ones, about 10 minutes
#   ctest --test-dir build -R motor         only the ones with this word in their name
#
# A suite with several parts runs each one as another test, so they can be at the same time. LONG is for the ones that need more
# than one or two minutes. Run a program without its part to run all of it, such as "build/tests_gas"

add_custom_target(checks)

function(suite subject)                     # suite(gas LONG tube whirl): tests_gas with the parts tube and whirl
    cmake_parse_arguments(S "LONG" "" "" ${ARGN})
    set(name tests_${subject})
    if(subject STREQUAL expression AND WIN32)      # in Linux, the folder build/tests already has this name
        set(name tests)
    endif()
    if(NOT TARGET ${name})
        add_executable(${name} EXCLUDE_FROM_ALL test_${subject}.cpp)
        set_target_properties(${name} PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
        target_link_libraries(${name} PRIVATE document)
        target_precompile_headers(${name} REUSE_FROM calculator)
        add_dependencies(checks ${name})
    endif()
    set(label quick)
    if(S_LONG)
        set(label long)
    endif()
    if(NOT S_UNPARSED_ARGUMENTS)
        set(S_UNPARSED_ARGUMENTS all)
    endif()
    foreach(part ${S_UNPARSED_ARGUMENTS})
        if(part STREQUAL all)
            set(test ${subject})
            add_test(NAME ${test} COMMAND ${name} WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
        else()
            set(test ${subject}.${part})
            add_test(NAME ${test} COMMAND ${name} ${part} WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
        endif()
        set_tests_properties(${test} PROPERTIES LABELS ${label} TIMEOUT 3000)
    endforeach()
endfunction()

# The formulas
suite(expression)
suite(limits)
suite(solve)
suite(formulas)
suite(steps)
suite(ode)
suite(digits LONG)
suite(units)
suite(fit)
suite(region3d)
suite(vectors)
suite(mathfield)
suite(explain)
suite(figure)

# Movement
suite(simulation)
suite(mechanics simple pendulums orbits others fields mistakes)
suite(motor tooth table complete network fits still energy curve limits shapes choppers words)

# Fields and waves
suite(magnetic)
suite(antenna)
suite(line)
suite(quantum)
suite(mesh)
suite(waves)
suite(fem still time)
suite(bend still large vibrates time field)
suite(build shapes circuits field iron)
suite(solid LONG team50 plate switch saturates team200 induction round circuit iron heat turns discharge cools heats)
suite(yee sources metal glass parts)
suite(design cores wires alternating transformer square contact layers foil saturation air)

# Air
suite(flow channel lid cube plate layers warm fin moves radiates curve age sunny)
suite(flow LONG step)
suite(air house dart fan cools)
suite(air LONG heater still black fins glass)
suite(gas tube whirl slow wedge bow slope closed conducts layer balance bounded convects cools shines fan street)
suite(smoke codec film rooms slices)
suite(smoke LONG run)

# The files of the examples, one test for each topic, and then what is not of a topic
set(LONG_TOPICS "Electromagnetic waves" "Heat" "Induced currents" "Magnetic materials" "Smoke" "Solids")
file(GLOB TOPICS RELATIVE ${CMAKE_SOURCE_DIR}/examples CONFIGURE_DEPENDS ${CMAKE_SOURCE_DIR}/examples/*)
suite(examples others)
foreach(topic ${TOPICS})
    string(REPLACE " " "_" name "${topic}")
    add_test(NAME examples.${name} COMMAND tests_examples "examples/${topic}" WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
    set(label quick)
    if(topic IN_LIST LONG_TOPICS)
        set(label long)
    endif()
    set_tests_properties(examples.${name} PROPERTIES LABELS ${label} TIMEOUT 3000)
endforeach()

target_compile_definitions(tests_simulation PRIVATE TEST_DATA="${CMAKE_CURRENT_SOURCE_DIR}/data")
