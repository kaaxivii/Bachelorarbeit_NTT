cmake_minimum_required(VERSION 3.25)
project(BA)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)


# Falls kein Build-Typ gewählt wurde: Release als Default
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    set(CMAKE_CXX_FLAGS_RELEASE "-O3 -fno-split-paths")
else()
    set(CMAKE_CXX_FLAGS_RELEASE "-O3")
endif()

include_directories(include)

# Eine Library für alle Multiplikations-Implementierungen
add_library(poly_multi
        src/multiply_naive.cpp
        src/multiply_NTT.cpp
        include/multiply_NTT.h
)

# Eine Library für alle Hilfsfunktions-Implementierungen
add_library(help_functions
        src/getter_functions.cpp
        src/INTT_psi_naive.cpp
        src/INTT_psi_montgomery_naive.cpp
        include/INTT_psi_montgomery_naive.h
        src/INTT_psi_butterfly_naive.cpp
        include/INTT_psi_butterfly_naive.h
        src/INTT_psi_butterfly_montgomery.cpp
        include/INTT_psi_butterfly_montgomery.h
        src/INTT_psi_butterfly_montgomery_inplace.cpp
        include/INTT_psi_butterfly_montgomery_inplace.h
        src/INTT_psi_butterfly_naive_pretwiddle.cpp
        include/INTT_psi_butterfly_naive_pretwiddle.h
        src/INTT_psi_butterfly_montgomery_inplace_pretwiddle_BONO.cpp
        include/INTT_psi_butterfly_montgomery_inplace_pretwiddle_BONO.h
        src/INTT_psi_butterfly_montgomery_pretwiddle.cpp
        include/INTT_psi_butterfly_montgomery_pretwiddle.h
        src/INTT_psi_butterfly_montgomery_inplace_pretwiddle.cpp
        include/INTT_psi_butterfly_montgomery_inplace_pretwiddle.h
)

# Ausfuehrbares Programm
add_executable(ntt_exe src/Spielwiese.cpp)
target_link_libraries(ntt_exe PRIVATE poly_multi)
target_link_libraries(ntt_exe PRIVATE help_functions)

# Separates Test-Executable. Nutzt dieselbe Library wie main
add_executable(ntt_tests tests/test_all.cpp)
target_link_libraries(ntt_tests PRIVATE poly_multi)
target_link_libraries(ntt_tests PRIVATE help_functions)

#Für weitere Zeitmessungen:
add_executable(benchmark_overview_all src/benchmark_overview_all.cpp)
target_link_libraries(benchmark_overview_all PRIVATE help_functions)
target_link_libraries(benchmark_overview_all PRIVATE poly_multi)

add_executable(benchmark_mod_arith src/benchmark_mod_arith.cpp)

add_executable(benchmark_pretwiddle_amortized src/benchmark_pretwiddle_amortized.cpp
        src/benchmark_pretwiddle_amortized.cpp)
target_link_libraries(benchmark_pretwiddle_amortized PRIVATE help_functions)