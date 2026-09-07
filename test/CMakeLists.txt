
add_executable(test_CKKS test_CKKS.cc)
add_executable(test_BGV test_BGV.cc)

find_package(SEAL 4.1.2 EXACT REQUIRED)

if(TARGET SEAL::seal)
  target_link_libraries(test_CKKS PRIVATE SEAL::seal)
elseif(TARGET SEAL::seal_shared)
  target_link_libraries(test_CKKS PRIVATE SEAL::seal_shared)
else()
  message(FATAL_ERROR "Cannot find target SEAL::seal or SEAL::seal_shared")
endif()

target_link_libraries(test_CKKS
PUBLIC
  online
PRIVATE
  /usr/local/lib/libntl.a
  /usr/local/lib/libgmp.a
)

if(TARGET SEAL::seal)
  target_link_libraries(test_BGV PRIVATE SEAL::seal)
elseif(TARGET SEAL::seal_shared)
  target_link_libraries(test_BGV PRIVATE SEAL::seal_shared)
else()
  message(FATAL_ERROR "Cannot find target SEAL::seal or SEAL::seal_shared")
endif()


target_link_libraries(test_BGV
PUBLIC
  online
PRIVATE
  /usr/local/lib/libntl.a
  /usr/local/lib/libgmp.a
)
