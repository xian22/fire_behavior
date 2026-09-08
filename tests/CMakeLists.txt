cmake_minimum_required(VERSION 3.20)
enable_testing()

add_test(NAME test7
         COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test7.s $<TARGET_FILE:fire_behavior.exe>
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
)

add_test(NAME test8
         COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test8.s $<TARGET_FILE:fire_behavior.exe>
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
)

add_test(NAME test_lfn_hist_init
         COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_lfn_hist_init.s $<TARGET_FILE:fire_behavior.exe>
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
)

add_test(NAME test9
         COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test9.s $<TARGET_FILE:fire_behavior.exe> 7
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
)

add_test(NAME test10
         COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test9.s $<TARGET_FILE:fire_behavior.exe> 8
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
)

# Restart tests that need MPI. Serial builds get test9/test10 above; these
# additionally cover the gather/scatter I/O paths, uneven patch splits, and
# that a rejected restart aborts rather than deadlocking at a collective.
if(DM_PARALLEL)
  foreach(nranks 1 2 3 4)
    add_test(NAME test_restart_mpi_${nranks}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_restart_mpi.s $<TARGET_FILE:fire_behavior.exe> ${nranks} 7
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    )
    add_test(NAME test_restart_mpi_fmc_${nranks}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_restart_mpi.s $<TARGET_FILE:fire_behavior.exe> ${nranks} 8
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    )
  endforeach()

  # Written on one decomposition, read back on another
  foreach(pair "2 4" "4 2" "3 4" "4 1")
    string(REPLACE " " ";" pair_list ${pair})
    list(GET pair_list 0 nw)
    list(GET pair_list 1 nr)
    add_test(NAME test_restart_xdecomp_${nw}_${nr}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_restart_mpi_xdecomp.s $<TARGET_FILE:fire_behavior.exe> ${nw} ${nr} 8
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    )
  endforeach()

  add_test(NAME test_lfn_hist_init_mpi
           COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_lfn_hist_init.s $<TARGET_FILE:fire_behavior.exe> 4
           WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  )

  add_test(NAME test_restart_reject
           COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_restart_reject.s $<TARGET_FILE:fire_behavior.exe> 4
           WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  )
endif()

if(NUOPC)
  add_test(NAME test7esmf
           COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test7esmf.s
           WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  )
  add_test(NAME test8esmf
           COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test8esmf.s
           WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  )
endif()

if(ESMX)
  add_test(NAME test7esmx
           COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test7esmx.s
           WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  )
  add_test(NAME test8esmx
           COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test8esmx.s
           WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  )
  add_test(NAME testx
           COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/testx.s
           WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  )
endif()
