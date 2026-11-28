# Resolve GMP in the current build or in the installed package's consumer.
if(TARGET prs::gmp)
    return()
endif()

find_path(GMP_INCLUDE_DIR NAMES gmpxx.h)
find_library(GMP_LIBRARY NAMES gmp)
find_library(GMPXX_LIBRARY NAMES gmpxx)
mark_as_advanced(GMP_INCLUDE_DIR GMP_LIBRARY GMPXX_LIBRARY)
if(GMP_INCLUDE_DIR AND GMP_LIBRARY AND GMPXX_LIBRARY)
    add_library(prs::gmp INTERFACE IMPORTED GLOBAL)
    target_include_directories(prs::gmp SYSTEM INTERFACE "${GMP_INCLUDE_DIR}")
    target_link_libraries(prs::gmp INTERFACE "${GMPXX_LIBRARY}" "${GMP_LIBRARY}")
endif()
