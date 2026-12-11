# The unit tests use doctest (https://github.com/doctest/doctest, MIT licence). It is a single header distributed
# with CAPD in capdExt/doctest, so the tests do not need any external test library.
# In every test program exactly one source file defines DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN before it includes
# "doctest.h"; that file provides main().
get_filename_component(CAPD_DOCTEST_DIR "${CMAKE_CURRENT_LIST_DIR}/../../capdExt/doctest" ABSOLUTE)

function(build_example_executable_monofile EXAMPLE_EXECUTABLE_NAME)

  add_executable(${EXAMPLE_EXECUTABLE_NAME})
  target_link_libraries(${EXAMPLE_EXECUTABLE_NAME} capd)
  target_sources(${EXAMPLE_EXECUTABLE_NAME} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/${EXAMPLE_EXECUTABLE_NAME}.cpp)

endfunction()

function(build_test_executable_monofile TEST_PROJECT_NAME)

  add_executable(${TEST_PROJECT_NAME})
  target_link_libraries (${TEST_PROJECT_NAME} capd)
  target_link_libraries (${TEST_PROJECT_NAME} -lstdc++)
  target_link_libraries (${TEST_PROJECT_NAME} -lm)
  target_sources(${TEST_PROJECT_NAME} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/${TEST_PROJECT_NAME}.cpp)

  add_test(NAME ${TEST_PROJECT_NAME} COMMAND ${TEST_PROJECT_NAME})

endfunction()

function(build_doctest_executable_monofile TEST_PROJECT_NAME)

  add_executable(${TEST_PROJECT_NAME})
  target_link_libraries(${TEST_PROJECT_NAME} capd)
  target_include_directories(${TEST_PROJECT_NAME} PRIVATE ${CAPD_DOCTEST_DIR})
  target_link_libraries (${TEST_PROJECT_NAME} -lstdc++)
  target_link_libraries (${TEST_PROJECT_NAME} -lm)
  target_sources(${TEST_PROJECT_NAME} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/${TEST_PROJECT_NAME}.cpp)

  add_test(NAME ${TEST_PROJECT_NAME} COMMAND ${TEST_PROJECT_NAME})

endfunction()

function(build_test_executable TEST_PROJECT_NAME)

  add_executable(${TEST_PROJECT_NAME})
  target_link_libraries (${TEST_PROJECT_NAME} capd)
  target_link_libraries (${TEST_PROJECT_NAME} -lstdc++)
  target_link_libraries (${TEST_PROJECT_NAME} -lm)

  foreach(SOURCE_FILE IN LISTS ARGN)
    target_sources(${TEST_PROJECT_NAME} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/${SOURCE_FILE})
  endforeach()

  add_test(NAME ${TEST_PROJECT_NAME} COMMAND ${TEST_PROJECT_NAME})

endfunction()

function(build_doctest_executable TEST_PROJECT_NAME)

  add_executable(${TEST_PROJECT_NAME})
  target_link_libraries(${TEST_PROJECT_NAME} capd)
  target_include_directories(${TEST_PROJECT_NAME} PRIVATE ${CAPD_DOCTEST_DIR})
  target_link_libraries (${TEST_PROJECT_NAME} -lstdc++)
  target_link_libraries (${TEST_PROJECT_NAME} -lm)

  foreach(SOURCE_FILE IN LISTS ARGN)
    target_sources(${TEST_PROJECT_NAME} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/${SOURCE_FILE})
  endforeach()

  add_test(NAME ${TEST_PROJECT_NAME} COMMAND ${TEST_PROJECT_NAME})

endfunction()

function(install_headers)

  foreach(HEADER_FILE IN LISTS ARGN)
    string(REGEX MATCH "(.*\/)" DIR ${HEADER_FILE})
    install(FILES ${HEADER_FILE} DESTINATION "${CMAKE_INSTALL_PREFIX}/include/${DIR}")
  endforeach()

endfunction()
