cmake_minimum_required(VERSION 3.20)
project(Graphium LANGUAGES CXX)

if(NOT WIN32)
    message(FATAL_ERROR "Graphium requires Windows.")
endif()

add_library(graphium_core STATIC
    src/project.cpp
    src/prism_xml.cpp
    src/prism_binary.cpp
    src/analysis.cpp
    src/analysis_extra.cpp
    src/equation.cpp
    src/example.cpp
    src/plot.cpp
    src/transform.cpp
    src/script.cpp
    src/frequency.cpp
    src/tutorial.cpp
    src/presets.cpp
    src/animation.cpp
)
target_compile_features(graphium_core PUBLIC cxx_std_20)
target_include_directories(graphium_core PUBLIC src)
target_compile_definitions(graphium_core PUBLIC UNICODE _UNICODE)
target_link_libraries(graphium_core PUBLIC ole32 xmllite shlwapi gdiplus gdi32 uuid)

add_executable(Graphium WIN32 src/app.cpp assets/graphium.rc)
target_link_libraries(Graphium PRIVATE graphium_core comctl32 comdlg32 shell32)

if(MSVC)
    target_compile_options(graphium_core PUBLIC /utf-8)
elseif(MINGW)
    target_link_options(Graphium PRIVATE -municode -Wl,--subsystem,windows)
endif()

include(CTest)
if(BUILD_TESTING)
    add_executable(graphium_tests tests/core.cpp)
    target_link_libraries(graphium_tests PRIVATE graphium_core)
    if(MINGW)
        target_link_options(graphium_tests PRIVATE -municode)
    endif()
    add_test(NAME graphium_core COMMAND graphium_tests)
endif()
